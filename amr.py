#! /usr/bin/env python3 

import gzip
import re
from tqdm import tqdm 
import sys
import os
import matplotlib.pyplot as plt

### Loads AMR genes from a FASTA file, cut into kmers, store in a dictionary
def load_amr_kmers(fasta_file):
    """Loads AMR genes from a FASTA file, cut into kmers, store in a dictionary"""
    kmer_dict = {}
    gene_lengths = {}
    valid_bases = set('ATCGN')

    try:
        with open(fasta_file, 'r') as infile:
            for line in infile:
                if line.strip():
                    break
            else:
                raise ValueError(f"Input FASTA file '{fasta_file}' is empty.")  # Checks if file is empty
            
            infile.seek(0) #Make sure we don't skip first line

            gene_id = None
            res_seq = []
            line_num = 0

            for line in tqdm(infile, desc="Processing reads", unit="line"):     # O(n) reading through each line 
                line_num += 1
                line = line.strip()
                if line.startswith('>'):
                    if gene_id: 
                        if not res_seq:
                            raise ValueError(f"Missing sequence for gene ID '{gene_id}' (line {line_num})")
                        full_sequence = ''.join(res_seq)
                        gene_lengths[gene_id] = len(full_sequence)
                        add_kmers(full_sequence, gene_id, kmer_dict) # cut genes into kmers and add to dict
                    
                    header_content = line[1:].strip()
                    if not header_content:
                        raise ValueError(f"Empty or invalid FASTA header at line {line_num}")
                    gene_id = header_content.split()[0]
                    res_seq = []  # Reset for new gene
                else:
                    # Validate that sequence contains only valid characters
                    if not set(line.upper()).issubset(valid_bases):
                        raise ValueError(f"Invalid characters in sequence line {line_num}: {line}")
                    res_seq.append(line.upper())

            # Process the last gene - because we process every gene when we see the next gene header 
            if gene_id:
                if not res_seq:
                    raise ValueError(f"Missing sequence for gene ID '{gene_id}' at end of file")  # Ensure last header was followed by a sequence
                full_sequence = ''.join(res_seq)
                gene_lengths[gene_id] = len(full_sequence)
                add_kmers(full_sequence, gene_id, kmer_dict)

        return kmer_dict, gene_lengths 
    
    except FileNotFoundError:
        raise RuntimeError(f"FASTA file not found: {fasta_file}")
    except IOError as e:
        raise RuntimeError(f"Cound not read FASTA file {fasta_file}: {e}")
    except ValueError as ve:
        raise RuntimeError(f"Format error in FASTA file {fasta_file}: {ve}")
    except Exception as e:
        raise RuntimeError(f"Unexpected error while parsing FASTA file {fasta_file}: {e}")


### Adds kmers from gene sequence to kmer_dict
def add_kmers(full_sequence, gene_id, kmer_dict, k=19):  
    """Cut AMR gene into kmers and add to kmer dict"""  
    for i in range(len(full_sequence) - k + 1):          #O(n*m) where n is number of lines and m is the length of the line 
        kmer = full_sequence[i:i + k]
        if kmer not in kmer_dict:
            kmer_dict[kmer] = {
                "locations": []
            }
        kmer_dict[kmer]["locations"].append((gene_id, i)) # add location and position 


### creates a tracking dictionary for the coverage and depth 
def init_tracking(gene_lengths):
    """Tracking dictionary for coverage and depth of AMR genes"""
    tracking = {}
    for gene_id, length in gene_lengths.items():  # the legnth of gene_lengths is a constant therefore we dont include it 
        tracking[gene_id] = {
            "coverage_array": [0] * length,
            "depth": 0,
            "coverage_percent":0
        }
    return tracking


### Find matching kmers and add to coverage array 
def findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths, K=19):
    """Identify matching k-mers from FASTQ reads and update coverage for sufficiently matched reads."""
    gene_bases_covered = {}  # Tracks which gene base positions are hit per read
    read_bases_covered = set()  # Tracks which positions in rawseq are hit

    for i in range(len(rawseq) - K + 1):                        # multiply O(l*g) L is number of lines and g is going through everyone in raw sequence
        seq = rawseq[i:i + K]
        if seq in kmer_dict:
            for gene_id, pos in kmer_dict[seq]["locations"]:    # O(n) of kmers in kmer dict
                if gene_id not in gene_bases_covered:
                    gene_bases_covered[gene_id] = set()
                for j in range(pos, pos + K):                    #O(n) constant becuase we are only going over pos + K each time
                    if 0 <= j < gene_lengths[gene_id]:
                        gene_bases_covered[gene_id].add(j)  # Only added once per base, per read

            for j in range(i, i + K):                            # O(n) also constant 
                if 0 <= j < len(rawseq):
                    read_bases_covered.add(j)

    base_coverage = len(read_bases_covered) / len(rawseq)

    if base_coverage <= 0.9:
        return 0

    for gene_id, positions in gene_bases_covered.items():     #O(n) n is lengthof gene_bases_covered.items()
        for j in positions:
            tracking[gene_id]["coverage_array"][j] += 1

    return 1


def reverse_complement(seq):
    """Reverse Complement of DNA sequence"""
    complement = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(complement)[::-1]


### Matches kmers from FASTQ reads against known kmer_dict, updates tracking 
def kmermatching(fastq_file, kmer_dict, tracking, gene_lengths):
    """Matches kmers from FASTQ reads against known kmer_dict, updates tracking"""
    try:
        with gzip.open(fastq_file, "rt") as infile:
            # Check for non-empty file
            for line in infile:
                if line.strip():
                    break
            else:
                raise ValueError(f"Input FASTQ file '{fastq_file}' is empty.")
            infile.seek(0)

            rawseq = ""
            reading_seq = False
            skip_quality = False
            line_num = 0

            for line in tqdm(infile, desc="Processing reads", unit="line"):
                line_num += 1
                line = line.strip()

                if skip_quality:
                    skip_quality = False
                    continue

                if line.startswith("@"):
                    if reading_seq:
                        raise ValueError(
                            f"Line {line_num}: Found '@' header before completing previous read "
                            f"(missing '+' line or quality line)"
                        )
                    rawseq = ""
                    reading_seq = True
                    continue

                elif line.startswith("+"):
                    if not rawseq:
                        raise ValueError(
                            f"Line {line_num}: '+' encountered but no sequence collected after '@' header"
                        )
                    # Process both directions
                    findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths)
                    findSequenceMatch(reverse_complement(rawseq), kmer_dict, tracking, gene_lengths)

                    reading_seq = False
                    skip_quality = True
                else:
                    if not reading_seq:
                        raise ValueError(
                            f"Line {line_num}: Sequence found before '@' header or after '+' line"
                        )
                    rawseq += line

    except FileNotFoundError:
        raise RuntimeError(f"FASTQ file not found: {fastq_file}")
    except OSError as e:
        raise RuntimeError(f"Could not read or decompress FASTQ file '{fastq_file}': {e}")
    except ValueError as ve:
        raise RuntimeError(f"Format error in FASTQ file '{fastq_file}': {ve}")
    except Exception as e:
        raise RuntimeError(f"Unexpected error while parsing FASTQ file '{fastq_file}': {e}")

    # Compute depth/coverage
    for gene_id in tracking:
        coverage = tracking[gene_id]["coverage_array"]
        tracking[gene_id]["depth"] = sum(coverage) / len(coverage) if coverage else 0
        tracking[gene_id]["coverage_percent"] = (
            sum(1 for c in coverage if c > 0) / len(coverage) * 100 if coverage else 0
        )

    return tracking


def get_variant(gene):
    match = re.match(r"^[^\-_0-9()]+(?:\([^\)]*\))?", gene)
    return match.group(0) if match else gene

def parse_inputs():
    if len(sys.argv) < 3:
        print("Usage: python script.py <res_genes_file> <read_file1> <read_file2> ...")
        sys.exit(1)

    res_gene_file = sys.argv[1]
    readfiles = sys.argv[2:]

    if not os.path.isfile(res_gene_file):
        raise FileNotFoundError(f"Resistance Genes FASTA file not found: {res_gene_file}")
    
    for readfile in readfiles:
        if not os.path.isfile(readfile):
            raise FileNotFoundError(f"FASTQ Read file not found: {readfile}")
    
    return res_gene_file, readfiles

def main():
    try:
        res_gene_file, readfiles = parse_inputs()

        print(f"Resistance Genes FASTA file: {res_gene_file}")
        print("FASTQ Read files:")
        for readfile in readfiles:
            print(f" - {readfile}")

        kmer_dict, gene_lengths = load_amr_kmers(res_gene_file)
        tracking = init_tracking(gene_lengths)

        for file in readfiles:
            tracking = kmermatching(file, kmer_dict, tracking, gene_lengths)

        # Identify top hits
        top_hits_by_variant = {}
        for gene, stats in tracking.items():
            variant = get_variant(gene)
            if (variant not in top_hits_by_variant or 
                stats["coverage_percent"] > top_hits_by_variant[variant]["coverage_percent"]):
                top_hits_by_variant[variant] = {"gene": gene, **stats}

        sorted_top_hits = sorted(
            [hit for hit in top_hits_by_variant.values() if hit["coverage_percent"] >= 95],
            key=lambda x: (x["coverage_percent"], x["depth"]),
            reverse=True
        )

        # Output
        if not sorted_top_hits:
            print("No genes met the coverage threshold (≥ 95%).")
        else:
            for hit in sorted_top_hits:
                print(f"{hit['gene']}: coverage={hit['coverage_percent']:.2f}%, depth={hit['depth']:.2f}")
                fig, ax = plt.subplots()
                gene_id = hit['gene']
                covarray = tracking[gene_id]["coverage_array"]
                ax.plot(range(len(covarray)), covarray, label=f"{gene_id}")
                plt.legend()
                plt.xlabel("Gene Position")
                plt.ylabel("Coverage")
                plt.title(f"Coverage plot for {gene_id}")
                plt.savefig(f"{gene_id}.png")
                plt.close()

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()