#! /usr/bin/env python3 

import gzip
import sys
import os
import re
import matplotlib.pyplot as plt

def reverse_complement(seq):
    """Reverse Complement of DNA sequence."""
    complement = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(complement)[::-1]

def is_matching(seq_i, seq_j, threshold):
    """
    Check if seq_i approximately matches any substring of seq_j within a mismatch threshold.
    Used to detect similar AMR gene sequences that have >95% coverage.
    """

    # If threshold is 100%, require exact substring. 
    if threshold == 1.0:
        return seq_i in seq_j

    max_allowed_diff = int(len(seq_i) * (1-threshold))

    # Compare sequence of one gene against another, allow for a certain number of mismatches based on threshold.
    for i in range(len(seq_j) - len(seq_i) + 1):
        mismatches = 0
        for j in range(len(seq_i)):
            if seq_i[j] != seq_j[i + j]:
                mismatches += 1
                if mismatches > max_allowed_diff:
                    break
        else:
            return True 
        
    return False    

def add_kmers(full_sequence, gene_id, kmer_dict, k=19):  
    """
    Cut AMR gene into k-mers and add to kmer dict.
    Each k-mer can appear in multiple genes and is stored with its gene ID and start postition.
    """  
    for i in range(len(full_sequence) - k + 1):          
        kmer = full_sequence[i:i + k]
        if kmer not in kmer_dict:
            kmer_dict[kmer] = {"locations": []}
        kmer_dict[kmer]["locations"].append((gene_id, i))  

def parse_inputs():
    """Parse command-line arguments and validate input files."""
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

def load_amr_kmers(fasta_file):
    """Loads AMR genes from a FASTA file, cut into kmers, store in a dictionary"""
    kmer_dict = {}
    gene_lengths = {}
    valid_bases = set('ATCGN')
    amr_seq = []       # Collect gene sequence.
    amr_headers = []   # Collect gene headers.
    resistance_headers = []

    try:
        with open(fasta_file, 'r') as infile:
            for line in infile:
                if line.strip():
                    break
            else:
                raise ValueError(f"Input FASTA file '{fasta_file}' is empty.") 
            infile.seek(0) # Rewind to the beginning of the file.

            gene_id = None
            res_seq = []
            line_num = 0

            for line in infile:     
                line_num += 1
                line = line.strip()
                if line.startswith('>'):
                    # Process the previous gene before starting a new one.
                    if gene_id: 
                        if not res_seq:
                            raise ValueError(f"Missing sequence for gene ID '{gene_id}' (line {line_num})")
                        full_sequence = ''.join(res_seq)
                        gene_lengths[gene_id] = len(full_sequence)
                        amr_seq.append(full_sequence)
                        add_kmers(full_sequence, gene_id, kmer_dict) 

                    # Extract gene ID from the header. 
                    resistance_headers.append(line)  
                    header_content = line[1:].strip()
                    if not header_content:
                        raise ValueError(f"Empty or invalid FASTA header at line {line_num}")
                    gene_id = header_content.split()[0]
                    amr_headers.append(gene_id)
                    res_seq = []  # Reset sequence collector for new gene.

                else:
                    # Validate characters in the sequence.
                    if not set(line.upper()).issubset(valid_bases):     
                        raise ValueError(f"Invalid characters in sequence line {line_num}: {line}")
                    res_seq.append(line.upper())

            # Handle the final gene after the loop. 
            if gene_id:   
                if not res_seq:
                    raise ValueError(f"Missing sequence for gene ID '{gene_id}' at end of file")  # Ensure last header was followed by a sequence
                full_sequence = ''.join(res_seq)
                amr_seq.append(full_sequence)
                gene_lengths[gene_id] = len(full_sequence)
                add_kmers(full_sequence, gene_id, kmer_dict)

        return kmer_dict, gene_lengths, amr_headers, amr_seq, resistance_headers
    
    except FileNotFoundError:
        raise RuntimeError(f"FASTA file not found: {fasta_file}")
    except IOError as e:
        raise RuntimeError(f"Cound not read FASTA file {fasta_file}: {e}")
    except ValueError as ve:
        raise RuntimeError(f"Format error in FASTA file {fasta_file}: {ve}")
    except Exception as e:
        raise RuntimeError(f"Unexpected error while parsing FASTA file {fasta_file}: {e}")

def init_tracking(gene_lengths):
    """Tracking dictionary for coverage and depth of AMR genes."""
    tracking = {}
    for gene_id, length in gene_lengths.items(): 
        tracking[gene_id] = {
            "coverage_array": [0] * length,
            "depth": 0,
            "coverage_percent":0
        }
    return tracking

def findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths, K=19, threshold=0.7):
    """
    Match k-mers from a read against reference genes and update per-base coverage.
    Only update gene coverage if a certain threshold of the read matches.
    """
    gene_bases_covered = {}  # Records which position in each gene are matched by the read.
    read_bases_covered = set()  # Tracks which parts of the read are covered by matching k-mers.

    # For each matching k-mer, record which gene and positions it aligns to. 
    for i in range(len(rawseq) - K + 1):                        
        seq = rawseq[i:i + K]
        if seq in kmer_dict:
            for gene_id, pos in kmer_dict[seq]["locations"]:    
                if gene_id not in gene_bases_covered:
                    gene_bases_covered[gene_id] = set()

                for j in range(pos, pos + K):                    
                    if 0 <= j < gene_lengths[gene_id]:
                        gene_bases_covered[gene_id].add(j)  
            
            # Mark the position in the read that are covered by the matching k-mer.
            for j in range(i, i + K):                           
                if 0 <= j < len(rawseq):
                    read_bases_covered.add(j)

            # Estimate how much of the read could still be covered, if it's impossible to meet the threshold, exit early. 
            covered_so_far = len(read_bases_covered)
            remaining_kmers = len(rawseq) - i
            max_possible_new = remaining_kmers * K  
            max_total_coverage = covered_so_far + max_possible_new
            if max_total_coverage / len(rawseq) < threshold:
                return 0 

    
    base_coverage = len(read_bases_covered) / len(rawseq)
    if base_coverage <= threshold:
        return 0

    # If sufficient % of the read was covered by matching k-mers, update coverage arrays for all mathed gene positions. 
    for gene_id, positions in gene_bases_covered.items():   
        for j in positions:
            tracking[gene_id]["coverage_array"][j] += 1

    return 1

def kmermatching(fastq_file, kmer_dict, tracking, gene_lengths, K=19):
    """
    Process a FASTQ file to identify k-mer matches against reference genes.
    Updates gene coverage and depth based on both read orientations.
    """

    try:
        with gzip.open(fastq_file, "rt") as infile:
            for line in infile:
                if line.strip():
                    break
            else:
                raise ValueError(f"Input FASTQ file '{fastq_file}' is empty.")
            infile.seek(0) # Rewind to the start of the file. 

            rawseq = ""
            reading_seq = False  # Track whether we're collecting a read.
            skip_quality = False
            line_num = 0

            for line in infile:
                line_num += 1
                line = line.strip()

                if skip_quality:
                    skip_quality = False
                    continue

                if line.startswith("@"):
                    # Start a new read; check if previous read was incomplete. 
                    if reading_seq:
                        raise ValueError(f"Line {line_num}: Found '@' header before completing previous read ")
                    rawseq = ""
                    reading_seq = True
                    continue

                elif line.startswith("+"):
                    if not rawseq:
                        raise ValueError(f"Line {line_num}: '+' encountered but no sequence collected after '@' header")
                    
                    # Process both the read and its reverse complement
                    findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths, K=K)                     
                    findSequenceMatch(reverse_complement(rawseq), kmer_dict, tracking, gene_lengths, K=K)

                    reading_seq = False
                    skip_quality = True  # Skip the quality line. 
                else:
                    if not reading_seq:
                        raise ValueError(f"Line {line_num}: Sequence found before '@' header or after '+' line")
                    rawseq += line

    except FileNotFoundError:
        raise RuntimeError(f"FASTQ file not found: {fastq_file}")
    except OSError as e:
        raise RuntimeError(f"Could not read or decompress FASTQ file '{fastq_file}': {e}")
    except ValueError as ve:
        raise RuntimeError(f"Format error in FASTQ file '{fastq_file}': {ve}")
    except Exception as e:
        raise RuntimeError(f"Unexpected error while parsing FASTQ file '{fastq_file}': {e}")

    # After all reads are processed, compute depth and coverage % for each gene
    for gene_id in tracking:
        coverage = tracking[gene_id]["coverage_array"]
        tracking[gene_id]["depth"] = sum(coverage) / len(coverage) if coverage else 0
        tracking[gene_id]["coverage_percent"] = (
            sum(1 for c in coverage if c > 0) / len(coverage) * 100 if coverage else 0)

    return tracking

def get_top_hits(tracking, threshold=95):
    """Return genes from tracking data with coverage ≥ threshold."""
    return {gene: stats for gene, stats in tracking.items() 
            if stats["coverage_percent"] >= threshold and stats["depth"] >= 10}

def remove_redundant_genes(top_hits_cov, res_dict):
    """Identify genes with >threshold coverage that are redundant or highly similar and should be removed."""
    
    # Get the sequences of genes that are >threshold coverage
    gene_list = list(top_hits_cov.keys())
    sub_dict = {gene: res_dict[gene] for gene in gene_list}
    sorted_list = sorted(sub_dict.items(), key=lambda item: len(item[1]))
    remove_list = set()

    threshold = 1.0 # Similarity threshold between sequences 

    # Compare each gene with longer genes or those of the same size to check for redundancy.
    for i in range(len(sorted_list) - 1):
        for j in range(i + 1, len(sorted_list)):
            gene_i, seq_i = sorted_list[i]
            gene_j, seq_j = sorted_list[j]

            if gene_i in remove_list or gene_j in remove_list:
                continue

            matched = is_matching(seq_i, seq_j, threshold)

            # If sequences are similar and the same length, keep the one with the higher coverage
            if matched:
                cov_i = top_hits_cov[gene_i]["coverage_percent"]
                cov_j = top_hits_cov[gene_j]["coverage_percent"]

                if len(seq_i) == len(seq_j):
                    if cov_i < cov_j:
                        remove_list.add(gene_i)
                    elif cov_j < cov_i:
                        remove_list.add(gene_j)
                else:
                    # If lengths differ, remove the shorter gene
                    shorter_gene = gene_i if len(seq_i) < len(seq_j) else gene_j
                    remove_list.add(shorter_gene)

    return remove_list

def apply_removals(top_hits_cov, remove_list):
    """Remove redundant genes from top hits"""
    ctr = 0
    for gene in remove_list:
        if top_hits_cov.pop(gene, None) is not None:
            ctr += 1
    return top_hits_cov

def display_results(sorted_hits, resistance_headers):
    """Print coverage and depth for genes that passed the coverage threshold."""
    if not sorted_hits:
        print("No genes met the coverage threshold (≥ 95%).")
        return

    print(f"{'Gene':<30} {'Resistance':<40} {'Coverage %':<12} {'Depth':<10}")
    print("-" * 90)

    for gene, stats in sorted_hits:
        resistance_type = "Unknown"

        # Search for matching gene in resistance headers
        for header in resistance_headers:
            match = re.match(r"^>(\S+)\s+(.+?)\s+resistance:", header)
            if match:
                gene_name = match.group(1)
                resistance = match.group(2)

                if gene == gene_name:
                    resistance_type = resistance
                    break  # Stop after first match

        print(f"{gene:<30} {resistance_type:<40} {stats['coverage_percent']:<12.2f} {stats['depth']:<10.2f}")
    print("Total Genes Displayed:", len(sorted_hits))

'''
def plot_gene_coverages(sorted_hits):
    """Plots coverage graphs for each gene in the sorted_hits list and saves them"""
        for hit in sorted_top_hits:
            fig, ax = plt.subplots()
            gene_id = hit['gene']
            covarray = tracking[gene_id]["coverage_array"]
            ax.plot(range(len(covarray)), covarray, label=f"{gene_id}")
            plt.legend()
            plt.xlabel("Gene Position")
            plt.ylabel("Depth")
            plt.title(f"Coverage plot for {gene_id}")
            plt.savefig(f"{gene_id}.png")
            plt.close()
'''


def main():
    try:

        res_gene_file, readfiles = parse_inputs()

        # Print input information. 
        print(f"Resistance Genes FASTA file: {res_gene_file}")
        print("FASTQ Read files:")
        for readfile in readfiles:
            print(f" - {readfile}")


        kmer_dict, gene_lengths, amr_headers, amr_seq, resistance_headers = load_amr_kmers(res_gene_file)
        res_dict = dict(zip(amr_headers, amr_seq))
        tracking = init_tracking(gene_lengths)

        # Process each FASTQ read file.
        for file in readfiles:
            tracking = kmermatching(file, kmer_dict, tracking, gene_lengths, K=19)

        # Filter genes with sufficient coverage and remove redundant hits. 
        top_hits_cov = get_top_hits(tracking)
        remove_list = remove_redundant_genes(top_hits_cov, res_dict)
        top_hits_cov = apply_removals(top_hits_cov, remove_list)

        # Sort remaining high-confidence hits by coverage and depth. 
        sorted_hits = sorted(
            top_hits_cov.items(),
            key=lambda item: (-item[1]["coverage_percent"], -item[1]["depth"])
        )

        # Print final results. 
        display_results(sorted_hits, resistance_headers)
    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()
