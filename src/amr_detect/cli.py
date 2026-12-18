import argparse
import csv
import sys
from time import perf_counter

from .pipeline import detect_amr_genes
from . import __version__


def parse_arguments():
    """Parses command-line arguments."""

    parser = argparse.ArgumentParser(
        prog="amr-detect",
        description=(
            "Detect antimicrobial resistance genes in sequencing "
            "reads using reference-based k-mer matching."
        )
    )

    # Required input arguments
    parser.add_argument(
        "-r", "--reference",
        required=True,
        help="Path to the reference FASTA file."
    )

    parser.add_argument(
        "-i", "--reads",
        nargs="+",
        required=True,
        help="One or more FASTQ files, optionally gzip-compressed."
    )

    # Output arguments
    parser.add_argument(
        "-o", "--output",
        default=None,
        help="Path to the output TSV file. Defaults to standard output."
    )

    # Matching parameters
    parser.add_argument(
        "-k", "--kmer-size",
        type=int,
        default=19,
        help="K-mer length (default: 19)."
    )

    parser.add_argument(
        "--min-match-fraction",
        type=float,
        default=0.5,
        help="Minimum fraction of matching read k-mers (default: 0.5)."
    )

    # Detection thresholds
    parser.add_argument(
        "--min-coverage",
        type=float,
        default=95.0,
        help="Minimum gene coverage percentage (default: 95)."
    )

    parser.add_argument(
        "--min-depth",
        type=float,
        default=10.0,
        help="Minimum mean sequencing depth (default: 10)."
    )

    # Optional variant selection
    parser.add_argument(
        "--winner-takes-all",
        action="store_true",
        help="Enable heuristic selection of better-supported homologous variants."
    )

    parser.add_argument(
        "--similarity-threshold",
        type=float,
        default=0.8,
        help=(
            "Minimum Jaccard similarity for variant selection "
            "(default: 0.8). Only used with winner-takes-all."
        )
    )

    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}"
    )

    return parser.parse_args()


def write_results(results, outfile):
    """Writes detection results in TSV format."""

    fieldnames = ["gene_id", "coverage", "mean_depth"]

    writer = csv.DictWriter(
        outfile,
        fieldnames=fieldnames,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writeheader()

    for result in results:
        writer.writerow({
            "gene_id": result["gene_id"],
            "coverage": f"{result['coverage']:.2f}",
            "mean_depth": f"{result['mean_depth']:.2f}"
        })


def main():
    """Runs the AMR detection command-line interface."""

    args = parse_arguments()

    start = perf_counter()

    try:
        results = detect_amr_genes(
            reference_file=args.reference,
            fastq_files=args.reads,
            k=args.kmer_size,
            min_match_fraction=args.min_match_fraction,
            min_coverage=args.min_coverage,
            min_depth=args.min_depth,
            winner_takes_all=args.winner_takes_all,
            similarity_threshold=args.similarity_threshold
        )

        if args.output is None:
            write_results(results, sys.stdout)

        else:
            with open(args.output, "w", newline="") as outfile:
                write_results(results, outfile)

            print(
                f"Results saved to: {args.output}",
                file=sys.stderr
            )

    except (OSError, ValueError, TypeError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1

    except KeyboardInterrupt:
        print("\nAnalysis interrupted by user.", file=sys.stderr)
        return 130

    end = perf_counter()

    print(
        f"Detected genes: {len(results)}",
        file=sys.stderr
    )

    print(
        f"Execution time: {end - start:.2f} seconds",
        file=sys.stderr
    )

    return 0


if __name__ == "__main__":
    sys.exit(main())