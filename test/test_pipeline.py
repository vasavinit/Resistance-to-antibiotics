import gzip
import pytest
from amr_detect.pipeline import detect_amr_genes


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
            quality = "I" * len(sequence)

            outfile.write(
                f"@read{i}\n"
                f"{sequence}\n"
                f"+\n"
                f"{quality}\n"
            )

    return path


# Integration tests

def test_complete_gene_detection(tmp_path):
    """Testing detection of a fully covered reference gene."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["ATGCTGAC"] * 10
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3
    )

    assert results == [
        {
            "gene_id": "gene1",
            "coverage": 100.0,
            "mean_depth": 10.0
        }
    ]


def test_insufficient_coverage(tmp_path):
    """Testing rejection of genes below the coverage threshold."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["GCTGA"] * 20
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3
    )

    assert results == []


def test_insufficient_depth(tmp_path):
    """Testing rejection of genes below the mean depth threshold."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["ATGCTGAC"] * 9
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3
    )

    assert results == []


def test_reverse_complement_reads(tmp_path):
    """Testing gene detection using reverse-complement reads."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["GTCAGCAT"] * 10
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3
    )

    assert results == [
        {
            "gene_id": "gene1",
            "coverage": 100.0,
            "mean_depth": 10.0
        }
    ]


def test_multiple_fastq_files(tmp_path):
    """Testing cumulative depth across multiple FASTQ files."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file1 = write_fastq(
        tmp_path / "reads_R1.fastq",
        ["ATGCTGAC"] * 5
    )

    fastq_file2 = write_fastq(
        tmp_path / "reads_R2.fastq",
        ["GTCAGCAT"] * 5
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file1, fastq_file2],
        k=3
    )

    assert results == [
        {
            "gene_id": "gene1",
            "coverage": 100.0,
            "mean_depth": 10.0
        }
    ]


def test_compressed_fastq(tmp_path):
    """Testing support for gzip-compressed sequencing files."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq.gz",
        ["ATGCTGAC"] * 10
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3
    )

    assert results == [
        {
            "gene_id": "gene1",
            "coverage": 100.0,
            "mean_depth": 10.0
        }
    ]


def test_unmatched_reads(tmp_path):
    """Testing that unmatched reads do not produce detections."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["AAAAAAAA"] * 20
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3
    )

    assert results == []


def test_shared_read_placements(tmp_path):
    """Shared reads contribute evidence to both reference genes."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {
            "gene1": "ATGCTGAC",
            "gene2": "ATGCTGAC"
        }
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["ATGCTGAC"] * 20
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3
    )

    assert results == [
        {
            "gene_id": "gene1",
            "coverage": 100.0,
            "mean_depth": 20.0
        },
        {
            "gene_id": "gene2",
            "coverage": 100.0,
            "mean_depth": 20.0
        }
    ]

def test_multiple_reference_genes(tmp_path):
    """Testing independent detection of multiple reference genes."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {
            "gene1": "ATGCTGAC",
            "gene2": "AAGGCCAA",
            "gene3": "TTAACCGT"
        }
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["ATGCTGAC"] * 10
        + ["AAGGCCAA"] * 12
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=5
    )

    assert results == [
        {
            "gene_id": "gene2",
            "coverage": 100.0,
            "mean_depth": 12.0
        },
        {
            "gene_id": "gene1",
            "coverage": 100.0,
            "mean_depth": 10.0
        }
    ]


def test_results_ranking(tmp_path):
    """Testing sorting by coverage first and mean depth second."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {
            "gene1": "ATGCTGAC",
            "gene2": "AAGGCCAA",
            "gene3": "TTAACCGT"
        }
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["ATGCTGAC"] * 10
        + ["AAGGCCAA"] * 12
        + ["TTAACCG"] * 20
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=5,
        min_coverage=80,
        min_depth=10
    )

    assert results == [
        {
            "gene_id": "gene2",
            "coverage": 100.0,
            "mean_depth": 12.0
        },
        {
            "gene_id": "gene1",
            "coverage": 100.0,
            "mean_depth": 10.0
        },
        {
            "gene_id": "gene3",
            "coverage": 87.5,
            "mean_depth": 17.5
        }
    ]


def test_exact_threshold_values(tmp_path):
    """Testing inclusion of genes meeting thresholds exactly."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["GCTGA"] * 16
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3,
        min_coverage=62.5,
        min_depth=10
    )

    assert results == [
        {
            "gene_id": "gene1",
            "coverage": 62.5,
            "mean_depth": 10.0
        }
    ]


def test_empty_fastq(tmp_path):
    """Testing a valid FASTQ file containing no reads."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {"gene1": "ATGCTGAC"}
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        []
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3
    )

    assert results == []


# Parameter validation tests

@pytest.mark.parametrize("k, expected_error", [
    (0, ValueError),
    (-3, ValueError),
    (3.5, TypeError),
    ("3", TypeError),
    (None, TypeError)
])
def test_invalid_k(tmp_path, k, expected_error):

    with pytest.raises(expected_error):
        detect_amr_genes(
            tmp_path / "reference.fasta",
            [tmp_path / "reads.fastq"],
            k=k
        )


@pytest.mark.parametrize("fraction, expected_error", [
    (-0.1, ValueError),
    (1.1, ValueError),
    ("0.5", TypeError),
    (None, TypeError),
    (float("nan"), ValueError),
    (float("inf"), ValueError)
])
def test_invalid_match_fraction(tmp_path, fraction, expected_error):

    with pytest.raises(expected_error):
        detect_amr_genes(
            tmp_path / "reference.fasta",
            [tmp_path / "reads.fastq"],
            min_match_fraction=fraction
        )


@pytest.mark.parametrize("coverage, expected_error", [
    (-1, ValueError),
    (101, ValueError),
    ("95", TypeError),
    (None, TypeError),
    (float("nan"), ValueError),
    (float("inf"), ValueError)
])
def test_invalid_coverage(tmp_path, coverage, expected_error):

    with pytest.raises(expected_error):
        detect_amr_genes(
            tmp_path / "reference.fasta",
            [tmp_path / "reads.fastq"],
            min_coverage=coverage
        )


@pytest.mark.parametrize("depth, expected_error", [
    (-1, ValueError),
    ("10", TypeError),
    (None, TypeError),
    (float("nan"), ValueError),
    (float("inf"), ValueError),
    (float("-inf"), ValueError)
])
def test_invalid_depth(tmp_path, depth, expected_error):

    with pytest.raises(expected_error):
        detect_amr_genes(
            tmp_path / "reference.fasta",
            [tmp_path / "reads.fastq"],
            min_depth=depth
        )


@pytest.mark.parametrize("fastq_files, expected_error", [
    ([], ValueError),
    ((), ValueError),
    ("reads.fastq", TypeError),
    (None, TypeError),
    (123, TypeError)
])
def test_invalid_fastq_files(tmp_path, fastq_files, expected_error):

    with pytest.raises(expected_error):
        detect_amr_genes(
            tmp_path / "reference.fasta",
            fastq_files
        )

def test_pipeline_variant_selection(tmp_path):
    """Testing optional suppression of a weaker variant."""

    reference_file = write_fasta(
        tmp_path / "reference.fasta",
        {
            "gene1": "ATGCTGAC",
            "gene2": "ATGCTGAA"
        }
    )

    fastq_file = write_fastq(
        tmp_path / "reads.fastq",
        ["ATGCTGAC"] * 20
    )

    results = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3,
        min_coverage=80,
        min_depth=10,
        winner_takes_all=False
    )

    assert len(results) == 2

    selected = detect_amr_genes(
        reference_file,
        [fastq_file],
        k=3,
        min_coverage=80,
        min_depth=10,
        winner_takes_all=True,
        similarity_threshold=0.7
    )

    assert selected == [
        {
            "gene_id": "gene1",
            "coverage": 100.0,
            "mean_depth": 20.0
        }
    ]