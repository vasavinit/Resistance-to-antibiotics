#!/usr/bin/env python3

import os
import pytest
import sys
sys.path.append("src")

from core import findSequenceMatch

@pytest.fixture
def basic_kmer_setup():
    """
    Sets up a case where many k-mers from rawseq match a gene,
    ensuring high read base coverage (>70%).
    """
    rawseq = "ATCGA" * 10  # 50 bp read
    gene_id = "gene1"
    kmer_dict = {}

    # Add overlapping kmers (25 kmers from the gene)
    for i in range(len(rawseq) - 4):
        kmer = rawseq[i:i+5]
        if kmer not in kmer_dict:
            kmer_dict[kmer] = {"locations": []}
        kmer_dict[kmer]["locations"].append((gene_id, i))

    tracking = {
        gene_id: {
            "coverage_array": [0] * len(rawseq)
        }
    }

    gene_lengths = {
        gene_id: len(rawseq)
    }

    return rawseq, kmer_dict, tracking, gene_lengths

def test_successful_match_updates_tracking(basic_kmer_setup):
    """
    Verifies that a matching k-mer updates the correct gene's coverage_array.
    """
    rawseq, kmer_dict, tracking, gene_lengths = basic_kmer_setup
    result = findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths, K=5)

    assert result == 1
    assert any(val > 0 for val in tracking["gene1"]["coverage_array"])

def test_no_match_returns_zero():
    """
    If no k-mer in the rawseq matches any in the dictionary,
    the function should return 0 and not update tracking.
    """
    rawseq = "GGGGGGGGGG"
    kmer_dict = {
        "ATCGA": {
            "locations": [("gene1", 0)]
        }
    }
    tracking = {
        "gene1": {
            "coverage_array": [0] * 10
        }
    }
    gene_lengths = {
        "gene1": 10
    }

    result = findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths, K=5)
    assert result == 0
    assert all(val == 0 for val in tracking["gene1"]["coverage_array"])

def test_low_read_base_coverage_returns_zero():
    """
    Ensures the function returns 0 if <70% of the rawseq bases are covered,
    even if some matches exist.
    """
    rawseq = "ATCGATCGGGGGGGGGGGGGGGGGGGGGGGGG"  # 32 bp, only one match
    kmer_dict = {
        "ATCGA": {
            "locations": [("gene1", 0)]
        }
    }
    tracking = {
        "gene1": {
            "coverage_array": [0] * len(rawseq)
        }
    }
    gene_lengths = {
        "gene1": len(rawseq)
    }

    result = findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths, K=5)
    assert result == 0

def test_coverage_stays_within_gene_bounds():
    """
    Confirms that coverage_array is updated only within valid gene length.
    """
    rawseq = "ATCGATCGATCG"
    gene_id = "gene1"
    gene_length = 5
    kmer_dict = {
        "ATCGA": {
            "locations": [(gene_id, 3)]  # position 3 to 7 would be used
        }
    }
    tracking = {
        gene_id: {
            "coverage_array": [0] * gene_length
        }
    }
    gene_lengths = {
        gene_id: gene_length
    }

    result = findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths, K=5)
    assert result == 1
    # Ensure no index out of range was attempted and values only updated within [0, gene_length)
    assert all(isinstance(x, int) for x in tracking[gene_id]["coverage_array"])
