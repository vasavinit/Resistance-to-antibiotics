#!/usr/bin/env python3

import os
import pytest
import sys
sys.path.append("src")

from amr import load_amr_kmers

# Fixture to create a temporary FASTA file for testing
@pytest.fixture
def sample_fasta(tmp_path):
    content = """>gene1
ATGCGTACGTAGCTAG
>gene2
TTAGGCCTAGGCTTAA
"""
    # Create a temporary file with the given content
    file_path = tmp_path / "sample.fasta"
    with open(file_path, "w") as f:
        f.write(content)
    # Return the file path for use in the tests
    return str(file_path)

# Test that load_amr_kmers returns kmer_data as a dictionary
def test_load_amr_kmers_returns_kmer_data(sample_fasta):
    kmer_data, _ = load_amr_kmers(sample_fasta)
    # Assert that kmer_data is of type dictionary
    assert isinstance(kmer_data, dict)

# Test that load_amr_kmers returns gene_lengths as a dictionary
def test_load_amr_kmers_returns_gene_lengths(sample_fasta):
    _, gene_lengths = load_amr_kmers(sample_fasta)
    # Assert that gene_lengths is of type dictionary
    assert isinstance(gene_lengths, dict)

# Test that the length of gene1 is correctly computed (16 in this case)
def test_gene1_length(sample_fasta):
    _, gene_lengths = load_amr_kmers(sample_fasta)
    # Assert that the length of gene1 is 16
    assert gene_lengths["gene1"] == 16

# Test that gene2 appears in the kmer_data locations (this checks that the kmer for gene2 was added to kmer_data)
def test_gene2_in_kmers(sample_fasta):
    kmer_data, _ = load_amr_kmers(sample_fasta)
    # Search through the kmer data to find if gene2 is listed in the locations
    found = any("gene2" in loc for k in kmer_data for loc in kmer_data[k]["locations"])
    # Assert that gene2 was found in the locations of at least one kmer
    assert found
