import gzip
import re
from tqdm import tqdm

### Loads AMR genes from a FASTA file, cut into kmers, store in a dictionary
def load_amr_kmers(fasta_file):
    kmer_data = {}
    gene_lengths = {}

    with open(fasta_file, 'r') as infile:
        gene_id = None
        res_seq = []

        for line in tqdm(infile, desc="Processing reads", unit="line"):    
            line = line.strip()
            if line.startswith('>'):
                if gene_id: 
                    full_sequence = ''.join(res_seq)
                    gene_lengths[gene_id] = len(full_sequence)
                    add_kmers(full_sequence, gene_id, kmer_data) # cut genes into kmers and add to dict
                gene_id = line[1:].split()[0]  # Get gene ID (ignore rest of header)
                res_seq = []  # Reset for new gene
            else:
                res_seq.append(line) # Add to the seqeunce

        # Process the last gene - because we process every gene when we see the next gene header 
        if gene_id:
            full_sequence = ''.join(res_seq)
            gene_lengths[gene_id] = len(full_sequence)
            add_kmers(full_sequence, gene_id, kmer_data)

    return kmer_data, gene_lengths 

### Adds kmers from gene sequence to kmer_data
def add_kmers(full_sequence, gene_id, kmer_data, k=19):
    for i in range(len(full_sequence) - k + 1):
        kmer = full_sequence[i:i + k]
        if kmer not in kmer_data:
            kmer_data[kmer] = {
                "locations": []
            }
        kmer_data[kmer]["locations"].append((gene_id, i)) # add location and position 


### creates a tracking dictionary for the coverage and depth 

def init_tracking(gene_lengths):
    tracking = {}
    for gene_id, length in gene_lengths.items():
        tracking[gene_id] = {
            "coverage_array": [0] * length,
            "depth": 0,
            "coverage_percent":0
        }
    return tracking

def findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths, K=19):
    gene_bases_covered = {}  # Tracks which gene base positions are hit per read
    read_bases_covered = set()  # Tracks which positions in rawseq are hit

    for i in range(len(rawseq) - K + 1):
        seq = rawseq[i:i + K]
        if seq in kmer_dict:
            for gene_id, pos in kmer_dict[seq]["locations"]:
                if gene_id not in gene_bases_covered:
                    gene_bases_covered[gene_id] = set()
                for j in range(pos, pos + K):
                    if 0 <= j < gene_lengths[gene_id]:
                        gene_bases_covered[gene_id].add(j)  # Only added once per base, per read

            for j in range(i, i + K):
                if 0 <= j < len(rawseq):
                    read_bases_covered.add(j)

    base_coverage = len(read_bases_covered) / len(rawseq)

    if base_coverage <= 0.9:
        return 0

    for gene_id, positions in gene_bases_covered.items():
        for j in positions:
            tracking[gene_id]["coverage_array"][j] += 1

    return 1

def reverse_complement(seq):
    complement = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(complement)[::-1]

### Matches kmers from FASTQ reads against known kmer_dict, updates tracking 
def kmermatching(fastq_file, kmer_dict, tracking):
    with gzip.open(fastq_file,"rt") as infile:  # To unzip
        rawseq = ""
        for line in tqdm(infile, desc="Processing reads", unit="line"):
            line = line.strip()
            if line.startswith("@"):
                rawseq = ""
                continue
            
            if line.startswith("+"):
                findSequenceMatch(rawseq, kmer_dict, tracking, gene_lengths)
                findSequenceMatch(reverse_complement(rawseq), kmer_dict, tracking, gene_lengths)
            else:
                rawseq += line

    # Calculate depth for each gene (mean coverage per base)
    for gene_id in tracking:
        coverage = tracking[gene_id]["coverage_array"]
        if len(coverage) > 0:
            tracking[gene_id]["depth"] = sum(coverage) / len(coverage)

            # Calculate coverage % (how many positions have at least 1 read)
            covered_bases = sum(1 for c in coverage if c > 0)
            tracking[gene_id]["coverage_percent"] = (covered_bases / len(coverage)) * 100
        else:
            tracking[gene_id]["depth"] = 0
            tracking[gene_id]["coverage_percent"] = 0

    return tracking

def get_family(gene):
    match = re.match(r"^[^\-_0-9()]+(?:\([^\)]*\))?", gene)
    return match.group(0) if match else gene



kmer_data, gene_lengths = load_amr_kmers("resistance_genes.fsa")
tracking = init_tracking(gene_lengths)

readfiles = ["Unknown3_raw_reads_1.txt.gz","Unknown3_raw_reads_2.txt.gz"]

for file in readfiles:
    tracking = kmermatching(file, kmer_data, tracking)


# Build top hits per family
top_by_family = {}
for gene, stats in tracking.items():
    family = get_family(gene)
    if family not in top_by_family or stats["coverage_percent"] > top_by_family[family]["coverage_percent"]:
        top_by_family[family] = {"gene": gene, **stats}

# Sort and filter top hits
sorted_top_hits = sorted(
    [hit for hit in top_by_family.values() if hit["coverage_percent"] >= 95],
    key=lambda x: (x["coverage_percent"], x["depth"]),
    reverse=True
)

# Print results
for hit in sorted_top_hits:
    print(f"{hit['gene']}: coverage={hit['coverage_percent']:.2f}%, depth={hit['depth']:.2f}")
