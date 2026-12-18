import pytest

from amr_detect.reference import ReferenceGene
from amr_detect.variant_selection import (
    jaccard_similarity,
    select_variants
)


# Jaccard similarity tests

def test_identical_kmer_sets():

    kmers_a = {"ATG", "TGC", "GCT"}
    kmers_b = {"ATG", "TGC", "GCT"}

    assert jaccard_similarity(kmers_a, kmers_b) == 1.0


def test_disjoint_kmer_sets():

    kmers_a = {"ATG", "TGC"}
    kmers_b = {"AAA", "CCC"}

    assert jaccard_similarity(kmers_a, kmers_b) == 0.0


def test_partial_kmer_overlap():

    kmers_a = {"ATG", "TGC", "GCT"}
    kmers_b = {"GCT", "CTG", "TGA"}

    assert jaccard_similarity(
        kmers_a, kmers_b
    ) == pytest.approx(0.2)


def test_empty_kmer_sets():

    assert jaccard_similarity(set(), set()) == 0.0


def test_one_empty_kmer_set():

    assert jaccard_similarity(
        {"ATG", "TGC"}, set()
    ) == 0.0


def test_jaccard_symmetry():

    kmers_a = {"ATG", "TGC", "GCT"}
    kmers_b = {"GCT", "CTG"}

    assert jaccard_similarity(
        kmers_a, kmers_b
    ) == jaccard_similarity(kmers_b, kmers_a)


# Variant selection fixtures

@pytest.fixture
def reference_genes():

    return {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC"),
        "gene2": ReferenceGene("gene2", "", "ATGCTGAA"),
        "gene3": ReferenceGene("gene3", "", "AAAAAAAA")
    }


def make_result(gene_id, coverage, depth):

    return {
        "gene_id": gene_id,
        "coverage": coverage,
        "mean_depth": depth
    }


# Variant selection tests

def test_empty_results(reference_genes):

    assert select_variants(
        [], reference_genes, k=3
    ) == []


def test_single_candidate(reference_genes):

    results = [
        make_result("gene1", 100, 50)
    ]

    assert select_variants(
        results, reference_genes, k=3
    ) == results


def test_suppress_weaker_variant(reference_genes):

    results = [
        make_result("gene1", 100, 50),
        make_result("gene2", 98, 45)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.7
    )

    assert selected == [results[0]]


def test_retain_unrelated_genes(reference_genes):

    results = [
        make_result("gene1", 100, 50),
        make_result("gene3", 98, 45)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.7
    )

    assert selected == results


def test_equal_evidence(reference_genes):

    results = [
        make_result("gene1", 100, 50),
        make_result("gene2", 100, 50)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.7
    )

    assert selected == results


def test_better_coverage(reference_genes):

    results = [
        make_result("gene1", 100, 50),
        make_result("gene2", 98, 50)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.7
    )

    assert selected == [results[0]]


def test_better_depth(reference_genes):

    results = [
        make_result("gene1", 100, 50),
        make_result("gene2", 100, 40)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.7
    )

    assert selected == [results[0]]


def test_conflicting_evidence(reference_genes):
    """Retain both if neither dominates the other."""

    results = [
        make_result("gene1", 100, 40),
        make_result("gene2", 98, 50)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.7
    )

    assert selected == results


def test_similarity_threshold(reference_genes):

    results = [
        make_result("gene1", 100, 50),
        make_result("gene2", 98, 45)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.9
    )

    assert selected == results


def test_exact_similarity_threshold(reference_genes):

    results = [
        make_result("gene1", 100, 50),
        make_result("gene2", 98, 45)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=5 / 7
    )

    assert selected == [results[0]]


def test_unsorted_input(reference_genes):

    results = [
        make_result("gene2", 98, 45),
        make_result("gene1", 100, 50)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.7
    )

    assert selected == [results[1]]


def test_multiple_candidates(reference_genes):

    results = [
        make_result("gene1", 100, 50),
        make_result("gene2", 98, 45),
        make_result("gene3", 95, 20)
    ]

    selected = select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.7
    )

    assert selected == [results[0], results[2]]


def test_input_not_modified(reference_genes):

    results = [
        make_result("gene2", 98, 45),
        make_result("gene1", 100, 50)
    ]

    original = [result.copy() for result in results]

    select_variants(
        results,
        reference_genes,
        k=3,
        similarity_threshold=0.7
    )

    assert results == original


# Parameter validation tests

@pytest.mark.parametrize("k, expected_error", [
    (0, ValueError),
    (-1, ValueError),
    (3.5, TypeError),
    ("3", TypeError),
    (None, TypeError)
])
def test_invalid_k(reference_genes, k, expected_error):

    with pytest.raises(expected_error):
        select_variants(
            [],
            reference_genes,
            k=k
        )


@pytest.mark.parametrize("threshold, expected_error", [
    (-0.1, ValueError),
    (1.1, ValueError),
    ("0.8", TypeError),
    (None, TypeError),
    (float("nan"), ValueError),
    (float("inf"), ValueError)
])
def test_invalid_similarity_threshold(
    reference_genes, threshold, expected_error
):

    with pytest.raises(expected_error):
        select_variants(
            [],
            reference_genes,
            k=3,
            similarity_threshold=threshold
        )