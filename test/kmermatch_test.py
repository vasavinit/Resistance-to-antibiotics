import pytest
import gzip
import os
import tempfile
import sys

sys.path.append("src")

from core import kmermatching

# Helper to write a small FASTQ file and return the path
def create_fastq_file(contents):
    temp = tempfile.NamedTemporaryFile(delete=False, suffix=".fastq.gz")
    with gzip.open(temp.name, 'wt') as f:
        f.write(contents)
    return temp.name

def test_empty_fastq_raises_error():
    # Tests that an empty FASTQ file raises a RuntimeError indicating the file is empty.
    path = create_fastq_file("")
    with pytest.raises(RuntimeError, match="Input FASTQ file .* is empty"):
        kmermatching(path, {}, {}, {})
    os.remove(path)

def test_fastq_invalid_sequence_position():
    # Tests that a '+' line without a preceding '@' and sequence raises a format error.
    content = "+\nACTG\n"
    path = create_fastq_file(content)
    with pytest.raises(RuntimeError, match=r"Format error in FASTQ file.*\+.*no sequence collected"):
        kmermatching(path, {}, {}, {})
    os.remove(path)

def test_fastq_valid_processing_updates_tracking(tmp_path):
    # Tests that a valid FASTQ file with a known k-mer updates the tracking dictionary correctly.
    kmer_dict = {
        "ACGT": {"locations": [("geneX", 0)]}
    }
    tracking = {
        "geneX": {"coverage_array": [0, 0, 0, 0], "depth": 0, "coverage_percent": 0}
    }
    gene_lengths = {"geneX": 4}

    fastq_path = tmp_path / "valid.fastq.gz"
    with gzip.open(fastq_path, "wt") as f:
        f.write("@SEQ_ID\nACGT\n+\n!!!!\n")

    kmermatching(fastq_path, kmer_dict, tracking, gene_lengths, K=4)
    assert tracking["geneX"]["coverage_percent"] > 0
