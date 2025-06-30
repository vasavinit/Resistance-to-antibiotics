#!/usr/bin/env python3

import os
import pytest
import sys

# Add the src directory to the system path so we can import our modules
sys.path.append("src")

from core import load_amr_kmers, add_kmers

# Define a helper to get the path to a test file in test_data
def get_test_data_path(filename):
    return os.path.join(os.path.dirname(__file__), "..", "testdata", filename)

# Test that load_amr_kmers returns kmer_data as a dictionary
def test_load_amr_kmers_returns_kmer_data():
    sample_fasta = get_test_data_path("validsample.fasta")
    kmer_data, _,_,_,_ = load_amr_kmers(sample_fasta)
    # Assert that kmer_data is of type dictionary
    assert isinstance(kmer_data, dict)

# Test that load_amr_kmers returns gene_lengths as a dictionary
def test_load_amr_kmers_returns_gene_lengths():
    sample_fasta = get_test_data_path("validsample.fasta")
    _, gene_lengths,_,_,_ = load_amr_kmers(sample_fasta)
    # Assert that gene_lengths is of type dictionary
    assert isinstance(gene_lengths, dict)

# Test that the length of gene1 is correctly computed (16 in this case)
def test_gene1_length():
    sample_fasta = get_test_data_path("validsample.fasta")
    _, gene_lengths,_,_,_ = load_amr_kmers(sample_fasta)
    # Assert that the length of gene1 is 16
    assert gene_lengths["gene1"] == 16

# Test that gene2 appears in the kmer_data locations (this checks that the kmer for gene2 was added to kmer_data)
def test_gene2_not_in_kmers_with_high_k():
    sample_fasta = get_test_data_path("validsample.fasta")
    kmer_data, _, _, _,_ = load_amr_kmers(sample_fasta)  # default k=19
    found = any(gene_id == "gene2" for k in kmer_data for (gene_id, _) in kmer_data[k]["locations"])
    assert not found

# Test that gene gets cut into kmers of specified size and gets added into kmerdict
def test_add_kmers_produces_expected_kmers():
    sequence = "ATGCAT"
    gene_id = "test_gene"
    kmer_dict = {}
    add_kmers(sequence, gene_id, kmer_dict, k=3)

    expected_kmers = {"ATG", "TGC", "GCA", "CAT"}
    assert set(kmer_dict.keys()) == expected_kmers

    for kmer in expected_kmers:
        assert kmer_dict[kmer]["locations"][0][0] == gene_id


def test_empty_fasta_raises_error():
    empty_fasta = get_test_data_path("empty.fasta")
    with pytest.raises(RuntimeError, match="Input FASTA file .* is empty"):
        load_amr_kmers(empty_fasta)
