"""Command handler for k-mer counting."""

import logging
from pathlib import Path
import src.beglib as bl
import sys

logger = logging.getLogger(__name__)

def run_count(args) -> None:
    """Execute the count command.

    Args:
        args: Parsed command line arguments containing input and output file paths.
    """
    logger.info("Executing 'count' subparser command...")
    try:
        input_path = Path(args.input)
        library_name = input_path.name
        if not input_path.is_file():
            raise FileNotFoundError(f"Input file does not exist or is not a file: {args.input}")
        records = bl.read_genome(args.input, args.input_format)
        kmers = bl.set_mers(args.kmer_size)
        logger.info("Generated %d k-mers for k-mer size %d", len(kmers), args.kmer_size)

        task_generator = bl.window_task_generator(
            records,
            window_size=args.window_size,
            window_interval=args.window_interval,
            kmer_list=kmers,
            )

        threads = getattr(args, "threads", 1)
        logger.info("Processing window tasks using %d worker process(es)", max(1, threads))
        results = bl.process_windows(task_generator, threads=threads)

        output_format = getattr(args, "output_format", "beg")
        output_file = args.output
        if not output_file:
            ext = ".db" if output_format == "db" else ".beg"
            output_file = str(input_path.with_suffix(ext))

        logger.info("Writing output to '%s' (format: %s)", output_file, output_format)
        if output_format == "db":
            conn = bl.init_db(output_file, kmers, kmer_size=args.kmer_size)
            try:
                window_count = bl.write_counts_db(conn, library_name, results, kmers, kmer_size=args.kmer_size)
            finally:
                conn.close()
        else:
            window_count = bl.write_counts_beg(output_file, args.input, library_name, kmers, results)

        logger.info("Successfully completed k-mer counting for %d window(s)", window_count)

    except FileNotFoundError as err:
        logger.error("%s", err)
        sys.exit(1)
    except Exception as err:
        logger.error("Failed to parse genome file '%s': %s", args.input, err)
        sys.exit(1)
