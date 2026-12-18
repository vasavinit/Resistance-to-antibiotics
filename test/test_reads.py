import pytest
import gzip
from amr_detect.reads import SequencingRead, parse_fastq

### testing the class ###
def test_sequencing_read_attributes():
    """testing correct sequencing reads"""

    read = SequencingRead("read1", "ATGCTGA", "IIIIIII")
    assert read.id == "read1"
    assert read.sequence == "ATGCTGA"
    assert read.quality == "IIIIIII"
    assert read.sequence_length == len(read.quality)

@pytest.mark.parametrize("quality", [
    "", "IIIIII", "IIIIIIII"
])

def test_invalid_quality(quality):
    """testing invalid quality string lengths"""

    with pytest.raises(ValueError):
        SequencingRead("read1", "ATGCTGA", quality)

def test_read_kmers():
    """testing correct kmer generation"""

    read = SequencingRead("read1", "ATGCTGA", "IIIIIII")
    assert read.get_kmers(3) == ["ATG", "TGC", "GCT", "CTG", "TGA"]

def test_read_reverse_complement():
    """testing correct reverse complementation"""

    read = SequencingRead("read1", "ATGCTGA", "IIIIIII")
    assert read.reverse_complement() == "TCAGCAT"

### testing fastq parsing ###
def test_parse_single_read(tmp_path):
    """testing parse_fastq's returned generator for a single read"""

    file = tmp_path / "single_read.fastq"
    file.write_text("@read1\nATGCTGA\n+\nIIIIIII")

    reads = list(parse_fastq(file))

    assert len(reads) == 1
    assert reads[0].id == "read1"
    assert reads[0].sequence == "ATGCTGA"
    assert reads[0].quality == "IIIIIII"
    assert reads[0].sequence_length == 7

def test_parse_multiple_reads(tmp_path):
    """testing parse_fastq's returned generator for a multiple read"""

    file = tmp_path / "multiple_reads.fastq"
    file.write_text("@read1\nATGCTGA\n+\nIIIIIII\n" \
    "@read2\nCTGATGCG\n+\nHHHHHHHH\n" \
    "@read3\nATCG\n+\nFFFF")

    expected_reads = [
        ("read1", "ATGCTGA", "IIIIIII"),
        ("read2", "CTGATGCG", "HHHHHHHH"),
        ("read3", "ATCG", "FFFF")
        ]

    reads = list(parse_fastq(file))

    assert len(reads) == len(expected_reads)

    for read, example in zip(reads, expected_reads):
        assert (read.id, read.sequence,read.quality) == example
    
def test_parse_compressed_fastq(tmp_path):
    """testing compressed fastq file"""

    file = tmp_path / "compressed.fastq.gz"
    with gzip.open(file, "wt") as outfile:
        outfile.write("@read1\nATGCTGA\n+\nIIIIIII\n" \
                      "@read2\nCTGATGCG\n+\nHHHHHHHH")

    expected_reads = [
            ("read1", "ATGCTGA", "IIIIIII"),
            ("read2", "CTGATGCG", "HHHHHHHH")]

    reads = list(parse_fastq(file))
    assert len(reads) == len(expected_reads)
    for read, example in zip (reads, expected_reads):
        assert (read.id, read.sequence, read.quality) == example

def test_empty_fastq(tmp_path):
    """testing that an empty fastq yields no reads"""

    file = tmp_path/ "empty.fastq"
    file.write_text("")

    reads = list(parse_fastq(file))

    assert reads == []

@pytest.mark.parametrize("content", [
    "read1\nATGC\n+\nIIII",     # invalid id
    "@read1\nATGC\n-\nIIII",    # invalid separator
    "@read1\n",                 # missing seqeunce
    "@read1\nATGC\n",           # missing separator
    "@read1\nATGC\n+\n",        # missing quality
    "@read1\nATXC\n+\nIIII",     # invalid nucleotide
    "@read1\nATGC\n+\nIII"      # mismatch quality lengh
])

def test_parse_invalid_fastq(tmp_path, content):
    """testing for all invalid fastq cases"""

    file = tmp_path / "invalid.fastq"
    file.write_text(content)

    with pytest.raises(ValueError):
       list(parse_fastq(file))




        

        
    





    
