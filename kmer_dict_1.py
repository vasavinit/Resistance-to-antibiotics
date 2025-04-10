#! /usr/bin/env python3

import os

# Extract Sequences from raw read fastQ and divide into kmers (RAW READS)

class Raw_reads:
        
    def __init__(self):
        """Initialise instance variable to store sequences"""
        self.sequences = []
        #self.kmers_dict = {}

    def raw_reads(self, filename):

        current_sequence = ""
        flag = False

        try:
            with open(filename, "r") as file:
                for line in file:
                    line = line.strip()
                    if line.startswith("@"):
                        flag = True
                        current_sequence = ""

                    elif line.startswith("+"):
                            flag = False
                            if current_sequence:
                                self.sequences.append(current_sequence)

                    elif flag:
                        current_sequence += line  # Collect sequence lines 
            
            if current_sequence and flag:           # In case the file ends before we hit another "+"
                self.sequences.append(current_sequence)

        except FileNotFoundError:
            raise FileNotFoundError(f"Error: File '{filename}' not found.")
        
        return self.sequences

    def save(self, filename):
        """Write sequences to a new file"""
        try:
            with open(filename, "w") as outfile:
                for seq in self.sequences:
                    outfile.write(seq + "\n")
            
            print(f"File has been written to '{filename}'")
        
        except Exception as e:
            print(f"Error writing to file '{filename}' : {e}")
                
'''
    def kmer_dict_per_sequence(self, sequences, k_size):
        """Return a dictionary of kmers mapped to specific sequences"""
        kmer_counts = {} 

        for sequence in enumerate(sequences):           # Making all the kmers 
            for i in range(len(sequence) - k_size + 1):
                kmer = sequence[i:i + k_size]

                if kmer not in kmer_counts:             # Only getting unique kmers 
                    kmer_counts[kmer] = {}

                # if seq_index not in kmer_counts[kmer]:
                #     kmer_counts[kmer][seq_index] = 0
                
                # kmer_counts[kmer][seq_index] += 1
            
            return kmer_counts
   '''     

reader = Raw_reads()
reads = reader.raw_reads("Raw_read_fastq.txt")
reader.save("all_raw_read_kmers.txt")

'''
with open("all_raw_read_kmers.txt", "r") as infile:
    for line in infile:
        kmercounts = reader.kmer_dict_per_sequence(line, 19)
        print(len(kmercounts))
   '''     
        


#for kmer in kmer_dict:
 #    print(kmer)


# Extract sequences from Resistance genes and store them in a list (RESISTANCE GENES)
class Fasta:

    def __init__(self):
        """Initialize instance variables to store headers and sequences."""
        self.headers = []
        self.sequences = []

    def load(self, filename):
        """Loads a FASTA file and parses headers and sequences into instance lists."""
        self.headers = []
        self.sequences = []
        current_sequence = ""

        if not os.path.isabs(filename):
            filename = os.path.abspath(filename)

        try:
            with open(filename, "r") as file:
                for line in file:
                    line = line.strip()
                    if line.startswith(">"):
                        if current_sequence:  # Store previous sequence before new header
                            self.sequences.append(current_sequence)
                            current_sequence = ""
                        self.headers.append(line)  # Store new header
                    else:
                        current_sequence += line  # Append sequence

            if current_sequence:  # Store last sequence
                self.sequences.append(current_sequence)
            
             # Check if no headers were found and raise an exception
            if not self.headers:
                raise Exception(f"Error: No headers found in the file '{filename}'.")

        except FileNotFoundError:
            raise FileNotFoundError(f"Error: File '{filename}' not found.")  # This raises the error instead of printing it.
        except Exception as e:
            raise Exception(f"Error reading file '{filename}': {e}")

        

fasta = Fasta()
fasta.load("resistance_genes.fsa")
sequences = fasta.sequences

### Check if kmers from RAW READS are in RESISTANCE GENES sequences ###
'''
kmer_hit = {}  # Track which kmer was found in which sequences

for kmer in kmer_counts:
    for i, seq in enumerate(sequences):
        if kmer in seq:
            kmer_hit.setdefault(kmer, []).append(i)

print("\nMatched kmers in resistance gene sequences:")
for i, (kmer, indices) in enumerate(kmer_hit.items()):
    print(f"{kmer} found in resistance gene sequence(s): {indices}")
    if i == 9:  # Limit output
        break
        '''
