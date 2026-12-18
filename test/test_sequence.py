import pytest
from amr_detect.sequence import DNASequence

@pytest.mark.parametrize("seq, expected", [
    ("ATGCGA", "TCGCAT"),
    ("ATNGC", "GCNAT"),
    ("A", "T"),
    ("GAATTC", "GAATTC"),
    ("atgc", "GCAT"),
    ("NNNN", "NNNN")
])

def test_reverse_complement(seq, expected):
    """checking reverse complementing function"""

    read = DNASequence("read1", seq)
    assert read.reverse_complement() == expected

def test_sequence_preservation():
    """testing that reverse complement does not modify the object's original sequence"""

    read = DNASequence("read1", "ATGCGA")
    seq = read.sequence

    read.reverse_complement()

    assert seq == read.sequence

def test_rever_complement_reversibility():
    """testing that reverse complementing a reverse complemented sequence gives us the original sequence"""

    read = DNASequence("read1", "ATGCGA")
    rev_comp = read.reverse_complement()
    read2 = DNASequence("read2", rev_comp)
    original_seq = read2.reverse_complement()

    assert original_seq == read.sequence


