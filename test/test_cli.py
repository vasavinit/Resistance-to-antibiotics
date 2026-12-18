import csv
import gzip
import sys

import pytest

from amr_detect.cli import main, parse_arguments, write_results


# Helper functions

def write_fasta(path, genes):
    """Creates a temporary reference FASTA file."""

    with open(path, "w") as outfile:
        for gene_id, sequence in genes.items():
            outfile.write(f">{gene_id}\n{sequence}\n")

    return path


def write_fastq(path, sequences):
    """Creates a temporary FASTQ or compressed FASTQ file."""

    opener = gzip.open if str(path).endswith(".gz") else open

    with opener(path, "wt") as outfile:
        for i, sequence in enumerate(sequences):
            outfile.write(
                f"@read{i}\n"
                f"{sequence}\n"
                f"+\n"
                f"{'I' * len(sequence)}\n"
            )

    return path


@pytest.fixture
def input_files(tmp_path):
    """Creates reference and sequencing files for CLI tests."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq.gz",
        ["ATGCTGAC"] * 10
    )

    return reference_file, fastq_file


# Argument parsing tests

def test_help(monkeypatch, capsys):

    monkeypatch.setattr(sys, "argv", ["amr-detect", "--help"])

    with pytest.raises(SystemExit) as error:
        parse_arguments()

    assert error.value.code == 0

    captured = capsys.readouterr()

    assert "usage:" in captured.out
    assert "--reference" in captured.out
    assert "--reads" in captured.out
    assert "--winner-takes-all" in captured.out


def test_version(monkeypatch, capsys):

    monkeypatch.setattr(sys, "argv", ["amr-detect", "--version"])

    with pytest.raises(SystemExit) as error:
        parse_arguments()

    assert error.value.code == 0

    captured = capsys.readouterr()

    assert "0.1.0" in captured.out


@pytest.mark.parametrize("arguments", [
    [],
    ["--reference", "reference.fasta"],
    ["--reads", "reads.fastq"]
])
def test_missing_required_arguments(monkeypatch, arguments):

    monkeypatch.setattr(
        sys, "argv", ["amr-detect"] + arguments
    )

    with pytest.raises(SystemExit) as error:
        parse_arguments()

    assert error.value.code == 2


def test_default_arguments(monkeypatch):

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "--reference", "reference.fasta",
        "--reads", "reads.fastq.gz"
    ])

    args = parse_arguments()

    assert args.reference == "reference.fasta"
    assert args.reads == ["reads.fastq.gz"]
    assert args.output is None
    assert args.kmer_size == 19
    assert args.min_match_fraction == 0.5
    assert args.min_coverage == 95.0
    assert args.min_depth == 10.0
    assert args.winner_takes_all is False
    assert args.similarity_threshold == 0.8


def test_custom_arguments(monkeypatch):

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "--reference", "reference.fasta",
        "--reads", "reads1.fastq.gz", "reads2.fastq.gz",
        "--output", "results.tsv",
        "--kmer-size", "21",
        "--min-match-fraction", "0.7",
        "--min-coverage", "98",
        "--min-depth", "20",
        "--winner-takes-all",
        "--similarity-threshold", "0.6"
    ])

    args = parse_arguments()

    assert args.reference == "reference.fasta"
    assert args.reads == [
        "reads1.fastq.gz", "reads2.fastq.gz"
    ]
    assert args.output == "results.tsv"
    assert args.kmer_size == 21
    assert args.min_match_fraction == 0.7
    assert args.min_coverage == 98.0
    assert args.min_depth == 20.0
    assert args.winner_takes_all is True
    assert args.similarity_threshold == 0.6


def test_short_arguments(monkeypatch):

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", "reference.fasta",
        "-i", "reads.fastq.gz",
        "-o", "results.tsv",
        "-k", "21"
    ])

    args = parse_arguments()

    assert args.reference == "reference.fasta"
    assert args.reads == ["reads.fastq.gz"]
    assert args.output == "results.tsv"
    assert args.kmer_size == 21


@pytest.mark.parametrize("argument, value", [
    ("--kmer-size", "abc"),
    ("--kmer-size", "3.5"),
    ("--min-match-fraction", "abc"),
    ("--min-coverage", "abc"),
    ("--min-depth", "abc"),
    ("--similarity-threshold", "abc")
])
def test_invalid_argument_types(monkeypatch, argument, value):

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", "reference.fasta",
        "-i", "reads.fastq.gz",
        argument, value
    ])

    with pytest.raises(SystemExit) as error:
        parse_arguments()

    assert error.value.code == 2


# TSV output tests

def test_write_results(tmp_path):

    output_file = tmp_path / "results.tsv"

    results = [
        {
            "gene_id": "gene1",
            "coverage": 98.639455,
            "mean_depth": 107.428571
        },
        {
            "gene_id": "gene2",
            "coverage": 96.289248,
            "mean_depth": 94.736124
        }
    ]

    with open(output_file, "w", newline="") as outfile:
        write_results(results, outfile)

    with open(output_file) as infile:
        reader = csv.DictReader(infile, delimiter="\t")
        rows = list(reader)

    assert rows == [
        {
            "gene_id": "gene1",
            "coverage": "98.64",
            "mean_depth": "107.43"
        },
        {
            "gene_id": "gene2",
            "coverage": "96.29",
            "mean_depth": "94.74"
        }
    ]


def test_write_empty_results(tmp_path):

    output_file = tmp_path / "results.tsv"

    with open(output_file, "w", newline="") as outfile:
        write_results([], outfile)

    assert output_file.read_text() == (
        "gene_id\tcoverage\tmean_depth\n"
    )


# CLI integration tests

def test_stdout_output(monkeypatch, capsys, input_files):

    reference_file, fastq_file = input_files

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", str(reference_file),
        "-i", str(fastq_file),
        "-k", "3"
    ])

    exit_code = main()

    captured = capsys.readouterr()

    assert exit_code == 0

    assert captured.out == (
        "gene_id\tcoverage\tmean_depth\n"
        "gene1\t100.00\t10.00\n"
    )

    assert "Detected genes: 1" in captured.err
    assert "Execution time:" in captured.err


def test_file_output(
    monkeypatch, capsys, input_files, tmp_path
):

    reference_file, fastq_file = input_files
    output_file = tmp_path / "results.tsv"

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", str(reference_file),
        "-i", str(fastq_file),
        "-k", "3",
        "-o", str(output_file)
    ])

    exit_code = main()

    captured = capsys.readouterr()

    assert exit_code == 0
    assert output_file.exists()

    assert output_file.read_text() == (
        "gene_id\tcoverage\tmean_depth\n"
        "gene1\t100.00\t10.00\n"
    )

    assert captured.out == ""
    assert "Results saved to:" in captured.err
    assert "Detected genes: 1" in captured.err


def test_no_detected_genes(
    monkeypatch, capsys, input_files
):

    reference_file, fastq_file = input_files

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", str(reference_file),
        "-i", str(fastq_file),
        "-k", "3",
        "--min-depth", "20"
    ])

    exit_code = main()

    captured = capsys.readouterr()

    assert exit_code == 0

    assert captured.out == (
        "gene_id\tcoverage\tmean_depth\n"
    )

    assert "Detected genes: 0" in captured.err


def test_winner_takes_all(monkeypatch, capsys, tmp_path):

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {
            "gene1": "ATGCTGAC",
            "gene2": "ATGCTGAA"
        }
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq.gz",
        ["ATGCTGAC"] * 20
    )

    arguments = [
        "amr-detect",
        "-r", str(reference_file),
        "-i", str(fastq_file),
        "-k", "3",
        "--min-coverage", "80",
        "--min-depth", "10"
    ]

    # Run without variant selection
    monkeypatch.setattr(sys, "argv", arguments)

    assert main() == 0

    captured = capsys.readouterr()

    assert "Detected genes: 2" in captured.err

    # Run with variant selection
    monkeypatch.setattr(sys, "argv", arguments + [
        "--winner-takes-all",
        "--similarity-threshold", "0.7"
    ])

    assert main() == 0

    captured = capsys.readouterr()

    assert captured.out == (
        "gene_id\tcoverage\tmean_depth\n"
        "gene1\t100.00\t20.00\n"
    )

    assert "Detected genes: 1" in captured.err


def test_multiple_fastq_files(
    monkeypatch, capsys, tmp_path
):

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file1 = write_fastq(
        tmp_path / "reads1.fastq.gz",
        ["ATGCTGAC"] * 5
    )

    fastq_file2 = write_fastq(
        tmp_path / "reads2.fastq.gz",
        ["GTCAGCAT"] * 5
    )

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", str(reference_file),
        "-i", str(fastq_file1), str(fastq_file2),
        "-k", "3"
    ])

    assert main() == 0

    captured = capsys.readouterr()

    assert captured.out == (
        "gene_id\tcoverage\tmean_depth\n"
        "gene1\t100.00\t10.00\n"
    )


# Error handling tests

def test_missing_reference_file(
    monkeypatch, capsys, tmp_path
):

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", str(tmp_path / "missing.fasta"),
        "-i", str(tmp_path / "reads.fastq.gz")
    ])

    assert main() == 1

    captured = capsys.readouterr()

    assert "Error:" in captured.err
    assert captured.out == ""


def test_missing_fastq_file(
    monkeypatch, capsys, input_files, tmp_path
):

    reference_file, _ = input_files

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", str(reference_file),
        "-i", str(tmp_path / "missing.fastq.gz"),
        "-k", "3"
    ])

    assert main() == 1

    captured = capsys.readouterr()

    assert "Error:" in captured.err
    assert captured.out == ""


@pytest.mark.parametrize("argument, value", [
    ("--kmer-size", "0"),
    ("--kmer-size", "-1"),
    ("--min-match-fraction", "1.5"),
    ("--min-match-fraction", "-0.5"),
    ("--min-coverage", "101"),
    ("--min-coverage", "-1"),
    ("--min-depth", "-10"),
    ("--min-depth", "nan")
])
def test_invalid_parameter_values(
    monkeypatch, capsys, input_files, argument, value
):

    reference_file, fastq_file = input_files

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", str(reference_file),
        "-i", str(fastq_file),
        argument, value
    ])

    assert main() == 1

    captured = capsys.readouterr()

    assert "Error:" in captured.err
    assert captured.out == ""


def test_invalid_similarity_threshold(
    monkeypatch, capsys, input_files
):

    reference_file, fastq_file = input_files

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", str(reference_file),
        "-i", str(fastq_file),
        "-k", "3",
        "--winner-takes-all",
        "--similarity-threshold", "1.5"
    ])

    assert main() == 1

    captured = capsys.readouterr()

    assert "Error:" in captured.err


def test_keyboard_interrupt(
    monkeypatch, capsys, input_files
):

    reference_file, fastq_file = input_files

    def interrupt_pipeline(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(
        "amr_detect.cli.detect_amr_genes",
        interrupt_pipeline
    )

    monkeypatch.setattr(sys, "argv", [
        "amr-detect",
        "-r", str(reference_file),
        "-i", str(fastq_file)
    ])

    assert main() == 130

    captured = capsys.readouterr()

    assert "Analysis interrupted by user." in captured.err