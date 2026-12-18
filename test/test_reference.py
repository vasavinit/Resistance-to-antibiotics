import pytest
from amr_detect.reference import ReferenceGene, parse_fasta

### testing the class ###
def test_reference_gene_attributes():
    """Testing the ReferenceGene object for correct attributes"""

    gene = ReferenceGene("gene1", "Example gene", "ATGCTGA")
    assert gene.id == "gene1"
    assert gene.description == "Example gene"
    assert gene.sequence == "ATGCTGA"
    assert gene.sequence_length == 7

def test_sequence_normalisation():
    """Testing the sequence attribute for capitalization"""

    gene = ReferenceGene("gene1", "Example gene", "atgctga")
    assert gene.sequence == "ATGCTGA"

def test_empty_geneID():
    """Testing empty gene ID"""

    with pytest.raises(ValueError):
        ReferenceGene("", "Example gene", "ATGCTGA")

def test_empty_seqeuence():
    """Testing for empty sequence"""

    with pytest.raises(ValueError):
        ReferenceGene("gene1", "Example gene", "")

def test_invalid_nucleotides():
    """Testing for invalid nucleotides"""

    with pytest.raises(ValueError):
        ReferenceGene("gene1", "Example gene", "ATXCTGA")

@pytest.mark.parametrize("k, expected", [
    (3, ["ATG", "TGC", "GCT", "CTG", "TGA"]),
    (7, ["ATGCTGA"]),
    (10, [])
])

def test_kmer_generation(k, expected):
    """testing for correct kmers"""
    
    gene = ReferenceGene("gene1", "Example gene", "ATGCTGA")
    assert gene.get_kmers(k) == expected

@pytest.mark.parametrize("k, expected", [
    (0, ValueError),
    (-1, ValueError),
    (2.5, TypeError),
    ("3", TypeError)
])

def test_invalid_kmers(k, expected):
    """testing for invalid kmers sizes"""

    gene = ReferenceGene("gene1", "Example gene", "ATGCTGA")
    with pytest.raises(expected):
        gene.get_kmers(k)


### testing fasta parsing ###
def test_parse_single_gene(tmp_path):
    """testing parse_fasta's returned dictionary for a single gene"""

    file = tmp_path / "single_gene.fasta"
    file.write_text(">gene1 Aminoglycoside resistance\nATGCTGA")

    single_gene = parse_fasta(file)

    assert len(single_gene) == 1
    assert single_gene["gene1"].id == "gene1"
    assert single_gene["gene1"].description == "Aminoglycoside resistance"
    assert single_gene["gene1"].sequence == "ATGCTGA"
    assert single_gene["gene1"].sequence_length == 7

def test_parse_multiple_genes(tmp_path):
    """testing the parsing of multiple genes"""

    file = tmp_path / "multiple_genes.fasta"
    file.write_text(">gene1 Aminoglycoside resistance\nATGCTGA" \
    "\n>gene2 Tetracycline resistance\nCTGATGCG" \
    "\n>gene3 Beta-lactam resistance\nATCGATGC")

    expected_seq_desc = {
    "gene1": ["ATGCTGA", "Aminoglycoside resistance"],
    "gene2": ["CTGATGCG", "Tetracycline resistance"],
    "gene3": ["ATCGATGC", "Beta-lactam resistance"]
}
    
    multiple_genes = parse_fasta(file)

    assert len(multiple_genes) == 3

    for key, (sequence, description) in expected_seq_desc.items():
            assert multiple_genes[key].id == key
            assert multiple_genes[key].description == description
            assert multiple_genes[key].sequence == sequence

def test_parse_multiline_sequences(tmp_path):
    """testing fasta files with multiple line sequences"""

    file = tmp_path / "multiline_genes.fasta"
    file.write_text(">gene1 Aminoglycoside resistance\nATGCTGA\nCGATCGA\nTTCG" \
    "\n>gene2 Tetracycline resistance\nCTGAT\nGCG")

    expected_seq_desc = {
        "gene1": ["ATGCTGACGATCGATTCG", "Aminoglycoside resistance"],
        "gene2": ["CTGATGCG", "Tetracycline resistance"]
    }

    multiple_genes = parse_fasta(file)

    assert len(multiple_genes) == 2

    for key, (sequence, description) in expected_seq_desc.items():
        assert multiple_genes[key].sequence == sequence
        assert multiple_genes[key].sequence_length == len(sequence)


def test_parse_missing_desc(tmp_path):
    """testing fasta files with missing description"""

    file = tmp_path / "missing_desc.fasta"
    file.write_text(">gene1\nATGCTGA" \
    "\n>gene2 Tetracycline resistance\nCTGATGCG")

    expected_seq_desc = {
            "gene1": ["ATGCTGA", ""],
            "gene2": ["CTGATGCG", "Tetracycline resistance"]
        }

    multiple_genes = parse_fasta(file)

    for key, (sequence, description) in expected_seq_desc.items():
        assert multiple_genes[key].description == description


@pytest.mark.parametrize("content", [
    "",                              # empty file
    ">gene1\nATGC\n>gene1\nATCG",    # duplicate gene
    ">\nATGC",                       # missing gene id
    ">gene1",                        # missing sequence
    "ATGCTGA",                       # missing header
    ">gene1\nATXCTGA"                # invalid nucleotide
])

def test_parse_invalid_fasta(tmp_path, content):
    """testing for all invalid fasta cases"""

    file = tmp_path / "invalid.fasta"
    file.write_text(content)

    with pytest.raises(ValueError):
        parse_fasta(file)

def test_parse_blank_lines(tmp_path):
    """testing a valid fasta input but with blank lines in between sequence lines"""

    file = tmp_path / "blank_lines.fasta"
    file.write_text(">gene1 Aminoglycoside resistance\n\nATGCTGA\n\nCGATCGA" \
    "\n\n>gene2 Tetracycline resistance\n\nCTGATGCG")

    expected_seq_desc = {
            "gene1": ["ATGCTGACGATCGA", "Aminoglycoside resistance"],
            "gene2": ["CTGATGCG", "Tetracycline resistance"]
        }

    multiple_genes = parse_fasta(file)

    assert len(multiple_genes) == 2

    for key, (sequence, description) in expected_seq_desc.items():
        assert multiple_genes[key].sequence == sequence
        assert multiple_genes[key].sequence_length == len(sequence)
