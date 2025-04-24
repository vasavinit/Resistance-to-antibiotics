
from tqdm import tqdm
import gzip

### Loads AMR genes from a FASTA file, cut into kmers, store in a dictionary
def load_amr_kmers(fasta_file):
    kmer_data = {}
    gene_lengths = {}

    with open(fasta_file, 'r') as infile:
        gene_id = None
        res_seq = []

        for line in tqdm(infile, desc="Processing reads", unit="line"):    # Shows process 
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
                "count": 0,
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

### Find kmers in raw reads and update their counts in the kmer_dict 
def findSequenceMatch(rawseq: str, kmer_dict: dict, tracking: dict):
    sp = 0   # start position
    ep = 19  # End position 

    while ep <= len(rawseq):
        seq = rawseq[sp:ep]
        
        if seq in kmer_dict:
            kmer_dict[seq]["count"] += 1
            
            # update coverage based on where the kmer was found in the reference
            for gene_id, pos in kmer_dict[seq]["locations"]:
                for i in range(pos, pos + 19):
                    if pos < len(tracking[gene_id]["coverage_array"]):
                        tracking[gene_id]["coverage_array"][pos] += 1

        sp += 1  # Move to the next sliding window
        ep += 1

### Matches kmers from FASTQ reads against known kmer_dict, updates tracking 
def kmermatching(fastq_file, kmer_dict, tracking):
    with open(fastq_file,"r") as infile:  # Need to unzip somehow (Use gzip library)
        rawseq = ""
        for line in tqdm(infile, desc="Processing reads", unit="line"):
            line = line.strip()
            if line.startswith("@"):
                rawseq = ""
                continue
            
            if line.startswith("+"):
                findSequenceMatch(rawseq, kmer_dict, tracking)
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

def print_top_20_tracking(tracking):
    print(f"{'Gene ID':<30} {'Depth':>10} {'Coverage %':>15}")
    print("-" * 60)

    # Create a list of (gene_id, depth, coverage_percent)
    results = [
        (gene_id, info["depth"], info["coverage_percent"])
        for gene_id, info in tracking.items()
    ]

    # Sort by coverage_percent (descending)
    results.sort(key=lambda x: x[2], reverse=True)

    # Take only the top 20
    top_20 = results[:20]

    for gene_id, depth, coverage_percent in top_20:
        print(f"{gene_id:<30} {depth:10.2f} {coverage_percent:15.2f}")


kmer_data, gene_lengths = load_amr_kmers("Test Project/resistance_genes.fsa")
tracking = init_tracking(gene_lengths)
tracking = kmermatching("Test Project/Raw_read_fastq.txt", kmer_data, tracking)
print_top_20_tracking(tracking)