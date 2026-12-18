import pytest
from amr_detect.reference import ReferenceGene
from amr_detect.coverage import CoverageTracker


def test_depth_initialisation():
    """Testing that all depth values are initialised to zero."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC"),
        "gene2": ReferenceGene("gene2", "", "CTGATG")
    }

    tracker = CoverageTracker(reference_genes)

    assert tracker.gene_depth == {
        "gene1": [0, 0, 0, 0, 0, 0, 0, 0],
        "gene2": [0, 0, 0, 0, 0, 0]
    }


def test_single_read_update():
    """Testing depth updates from a single sequencing read."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    tracker = CoverageTracker(reference_genes)
    tracker.update_depth({"gene1": {2, 3, 4, 5, 6}})

    assert tracker.gene_depth["gene1"] == [0, 0, 1, 1, 1, 1, 1, 0]


def test_overlapping_reads():
    """Testing cumulative depth from overlapping sequencing reads."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    tracker = CoverageTracker(reference_genes)

    tracker.update_depth({"gene1": {2, 3, 4, 5, 6}})
    tracker.update_depth({"gene1": {3, 4, 5, 6, 7}})

    assert tracker.gene_depth["gene1"] == [0, 0, 1, 2, 2, 2, 2, 1]


def test_multiple_reference_genes():
    """Testing that depth is tracked independently for each gene."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC"),
        "gene2": ReferenceGene("gene2", "", "CTGATG")
    }

    tracker = CoverageTracker(reference_genes)

    tracker.update_depth({"gene1": {0, 1, 2}})

    assert tracker.gene_depth["gene2"] == [0, 0, 0, 0, 0, 0]

    tracker.update_depth({"gene2": {3, 4, 5}})

    assert tracker.gene_depth == {
        "gene1": [1, 1, 1, 0, 0, 0, 0, 0],
        "gene2": [0, 0, 0, 1, 1, 1]
    }


def test_empty_read_matches():
    """Testing that unmatched reads do not affect depth."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    tracker = CoverageTracker(reference_genes)

    tracker.update_depth({"gene1": {0, 1, 2}})
    tracker.update_depth({})

    assert tracker.gene_depth["gene1"] == [1, 1, 1, 0, 0, 0, 0, 0]


def test_repeated_read_updates():
    """Testing that separate reads covering identical positions
    contribute independently to sequencing depth."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    tracker = CoverageTracker(reference_genes)

    for _ in range(10):
        tracker.update_depth({"gene1": {2, 3, 4}})

    assert tracker.gene_depth["gene1"] == [0, 0, 10, 10, 10, 0, 0, 0]


@pytest.mark.parametrize("depth, expected", [
    ([0, 0, 0, 0], 0.0),
    ([1, 0, 0, 0], 25.0),
    ([0, 1, 3, 0], 50.0),
    ([1, 2, 3, 0], 75.0),
    ([1, 5, 2, 3], 100.0),
    ([10, 10, 10, 10], 100.0)
])
def test_gene_coverage(depth, expected):
    """Testing coverage calculations for different depth profiles."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGC")
    }

    tracker = CoverageTracker(reference_genes)
    tracker.gene_depth["gene1"] = depth

    assert tracker.get_coverage("gene1") == pytest.approx(expected)


@pytest.mark.parametrize("depth, expected", [
    ([0, 0, 0, 0], 0.0),
    ([1, 1, 1, 1], 1.0),
    ([0, 1, 3, 0], 1.0),
    ([0, 0, 4, 0], 1.0),
    ([1, 5, 2, 3], 2.75),
    ([10, 10, 10, 10], 10.0)
])
def test_mean_depth(depth, expected):
    """Testing mean depth, including uncovered nucleotide positions."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGC")
    }

    tracker = CoverageTracker(reference_genes)
    tracker.gene_depth["gene1"] = depth

    assert tracker.get_mean_depth("gene1") == pytest.approx(expected)


def test_unknown_gene_coverage():
    """Testing coverage calculation for a nonexistent gene."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGC")
    }

    tracker = CoverageTracker(reference_genes)

    with pytest.raises(KeyError):
        tracker.get_coverage("gene2")


def test_unknown_gene_mean_depth():
    """Testing mean depth calculation for a nonexistent gene."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGC")
    }

    tracker = CoverageTracker(reference_genes)

    with pytest.raises(KeyError):
        tracker.get_mean_depth("gene2")


def test_empty_reference_genes():
    """Testing initialisation with no reference genes."""

    tracker = CoverageTracker({})

    assert tracker.gene_depth == {}


def test_coverage_and_depth_after_updates():
    """Testing coverage and mean depth after processing multiple reads."""

    reference_genes = {
        "gene1": ReferenceGene("gene1", "", "ATGCTGAC")
    }

    tracker = CoverageTracker(reference_genes)

    tracker.update_depth({"gene1": {2, 3, 4, 5, 6}})
    tracker.update_depth({"gene1": {3, 4, 5, 6, 7}})

    assert tracker.get_coverage("gene1") == pytest.approx(75.0)
    assert tracker.get_mean_depth("gene1") == pytest.approx(1.25)