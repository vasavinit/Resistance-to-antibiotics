import pytest
from amr_detect.reference import ReferenceGene
from amr_detect.reads import SequencingRead
from amr_detect.kmer_index import KmerIndex
from amr_detect.matching import match_reads


def test_forward_match():
    """Testing matching in the forward orientation."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GCTGA", "IIIII")

    assert match_reads(read, kmer_index) == {
        "gene1": {2, 3, 4, 5, 6}
    }


def test_reverse_match():
    """Testing matching in the reverse orientation."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "TCAGC", "IIIII")

    assert match_reads(read, kmer_index) == {
        "gene1": {2, 3, 4, 5, 6}
    }


def test_no_matches():
    """Testing a read with no matching k-mers."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "AAAAA", "IIIII")

    assert match_reads(read, kmer_index) == {}


def test_overlapping_kmers():
    """Testing that overlapping k-mers do not duplicate positions."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "ATGCTGAC", "IIIIIIII")

    matches = match_reads(read, kmer_index)

    assert matches == {"gene1": set(range(8))}
    assert len(matches["gene1"]) == 8


def test_repeated_kmers():
    """Testing selection of the best placement when k-mers repeat."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGACGCT")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GCTGA", "IIIII")

    assert match_reads(read, kmer_index) == {
        "gene1": {2, 3, 4, 5, 6}
    }


def test_tied_placements_same_gene():
    """Testing rejection of equally supported placements in one gene."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "GCTGAACCGCTGA")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GCTGA", "IIIII")

    assert match_reads(read, kmer_index) == {}


def test_tied_placements_different_genes():
    """Equally good placements across genes are retained."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC"),
        "gene2": ReferenceGene("gene2", "", "CCGCTGATT")
    }

    index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GCTGA", "IIIII")

    assert match_reads(read, index) == {
        "gene1": {2, 3, 4, 5, 6},
        "gene2": {2, 3, 4, 5, 6}
    }


def test_best_placement_different_genes():
    """Testing selection of a better-supported gene over another gene."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC"),
        "gene2": ReferenceGene("gene2", "", "AAAGCTCCC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GCTGA", "IIIII")

    assert match_reads(read, kmer_index) == {
        "gene1": {2, 3, 4, 5, 6}
    }


@pytest.mark.parametrize("min_match_fraction, expected", [
    (0.0, {"gene1": {2, 3, 4}}),
    (0.3, {"gene1": {2, 3, 4}}),
    (0.5, {}),
    (1.0, {})
])
def test_match_fraction(min_match_fraction, expected):
    """Testing acceptance and rejection based on the match fraction."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GCTCC", "IIIII")

    assert match_reads(
        read, kmer_index, min_match_fraction
    ) == expected


def test_ambiguous_kmers():
    """Testing that k-mers containing N are excluded."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATNGC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "ATNGC", "IIIII")

    assert match_reads(
        read, kmer_index, min_match_fraction=0
    ) == {}


def test_ambiguous_kmers_preserve_offset():
    """Testing that skipping N-containing k-mers preserves offsets."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "ATGNTGAC", "IIIIIIII")

    assert match_reads(
        read, kmer_index, min_match_fraction=0.5
    ) == {"gene1": {0, 1, 2, 4, 5, 6, 7}}


def test_short_read():
    """Testing a read shorter than the k-mer size."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    kmer_index = KmerIndex(reference_genes, k=5)
    read = SequencingRead("read1", "ATG", "III")

    assert match_reads(read, kmer_index) == {}


def test_read_length_equal_to_k():
    """Testing a read with exactly one possible k-mer."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "TGA", "III")

    assert match_reads(read, kmer_index) == {
        "gene1": {4, 5, 6}
    }


def test_empty_index():
    """Testing matching against an empty reference index."""

    kmer_index = KmerIndex({}, k=3)
    read = SequencingRead("read1", "GCTGA", "IIIII")

    assert match_reads(read, kmer_index) == {}


def test_palindromic_read():
    """Testing rejection of tied forward and reverse placements."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "CCGAATTCCC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GAATTC", "IIIIII")

    assert match_reads(read, kmer_index) == {}


@pytest.mark.parametrize("fraction, expected", [
    (-0.5, ValueError),
    (1.5, ValueError),
    ("0.5", TypeError),
    (None, TypeError),
    (float("nan"), ValueError),
    (float("inf"), ValueError)
])
def test_invalid_match_fraction(fraction, expected):
    """Testing invalid minimum match fraction values."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    kmer_index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GCTGA", "IIIII")

    with pytest.raises(expected):
        match_reads(read, kmer_index, fraction)

def test_independent_per_gene_matching():
    """Genes exceeding the threshold are independently retained."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC"),
        "gene2": ReferenceGene("gene2", "", "AAAGCTCCC")
    }

    index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GCTGA", "IIIII")

    assert match_reads(
        read, index, min_match_fraction=0.3
    ) == {
        "gene1": {2, 3, 4, 5, 6},
        "gene2": {3, 4, 5}
    }


def test_independent_per_gene_matching():
    """Genes exceeding the threshold are independently retained."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC"),
        "gene2": ReferenceGene("gene2", "", "AA TGCTCCC".replace(" ", ""))
    }

    index = KmerIndex(reference_genes, k=3)
    read = SequencingRead("read1", "GCTGA", "IIIII")

    assert match_reads(
        read, index, min_match_fraction=0.3
    ) == {
        "gene1": {2, 3, 4, 5, 6},
        "gene2": {3, 4, 5}
    }