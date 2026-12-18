import pytest
from amr_detect.reference import ReferenceGene
from amr_detect.kmer_index import KmerIndex
from copy import deepcopy

def test_index_construction():
    """testing correct index dictionary creation"""
    
    reference_genes = {"gene1": ReferenceGene("gene1","","ATGCTGA"), "gene2": ReferenceGene("gene2","","ATGATGC")}
    kmer_index = KmerIndex(reference_genes, k=3)

    expected_dict = {'ATG': [('gene1', 0), ('gene2', 0), ('gene2', 3)], 'TGC': [('gene1', 1), ('gene2', 4)], 
                     'GCT': [('gene1', 2)], 'CTG': [('gene1', 3)], 'TGA': [('gene1', 4), ('gene2', 1)], 'GAT': [('gene2', 2)]}

    assert kmer_index.index == expected_dict

def test_rebuild_index():
    """testing repeated calling of build_index generates new dictionary"""

    reference_genes = {"gene1": ReferenceGene("gene1","","ATGCTGA"), "gene2": ReferenceGene("gene2","","ATGATGC")}
    kmer_index = KmerIndex(reference_genes, k=3)

    # making a copy of og index
    original_index = deepcopy(kmer_index.index)

    # recalling build_index on kmer_index
    kmer_index.build_index()

    assert original_index == kmer_index.index

@pytest.mark.parametrize("k, expected", [
    (0, ValueError),
    (-1, ValueError),
    (2.5, TypeError),
    ("3", TypeError)
])

def test_invalid_kmers(k, expected):
    """testing invalid kmer sizes"""

    reference_genes = {"gene1": ReferenceGene("gene1","","ATGCTGA"), "gene2": ReferenceGene("gene2","","ATGATGC")}
    
    with pytest.raises(expected):
        KmerIndex(reference_genes, k)

def test_kmer_occurences(k=3):
    """testing that we get correct number of kmers"""
    reference_genes = {"gene1": ReferenceGene("gene1","","ATGCTGA"), "gene2": ReferenceGene("gene2","","ATGATGC")}

    # manually calculating number of kmers from seq length
    calculated_kmers = 0

    for gene in reference_genes.values():
        calculated_kmers+= max(0, gene.sequence_length - k + 1)

    # number of kmers we get from KmerIndex class
    kmer_index = KmerIndex(reference_genes, k)
    total_kmers = 0
    for occurences in kmer_index.index.values():
        total_kmers += len(occurences)

    assert calculated_kmers == total_kmers

def test_short_ref_genes():
    """testing when genes are shorter than kmer length"""
    reference_genes = {"gene1": ReferenceGene("gene1","","ATGCTGA"), "gene2": ReferenceGene("gene2","","AT")}
    expected_dict = {'ATG': [('gene1', 0)], 'TGC': [('gene1', 1)], 'GCT': [('gene1', 2)], 
                     'CTG': [('gene1', 3)], 'TGA': [('gene1', 4)]}

    kmer_index = KmerIndex(reference_genes, k=3)
    assert kmer_index.index == expected_dict

def test_empty_reference_genes():
    """testing empty reference_genes dict"""

    reference_genes = {}
    kmer_index = KmerIndex(reference_genes, k=3)
    assert kmer_index.index == {}


