#Preprocessing
# #Load the small file
# dictionary = {}
# #while f.readline():
# with open("resistance_genes.fsa") as file:
#     lines = [line.rstrip() for line in file]
#     if lines[0] != ">":

import os 
from tqdm import tqdm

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
fasta.load("test_res.txt")
sequences = fasta.sequences

dictionary = {}
for sequence in sequences:
    for i in range(len(sequence)):
        if i+19 > len(sequence):
            break
        dictionary[sequence[i:i+19]] = 0

# with open("all_raw_read_kmers.txt") as file:
#     lines = [line.rstrip() for line in file]
    
#     for line in tqdm(lines):
#         for i in range(len(line)):
#             if i+19 > len(line):
#                 kmer = line[i:i + 19]    
#                 break
#             try:
#                 if kmer in dictionary:
#                     dictionary[kmer] += 1
#             except:
#                 pass

#     print("Not found it")





for sequence in sequences:
    for i in range(len(sequence)):
        if i+19 > len(sequence):
            break
        dictionary[sequence[i:i+19]] = 0

with open("all_raw_read_kmers.txt") as file:
    lines = [line.rstrip() for line in file]
    
    for line in tqdm(lines):
        for i in range(len(line)):
            if i+19 > len(line):    
                break
            try:
                dictionary[line[i:i+19]] += 1
            except:
                pass

with open("dictionary_out", "w") as outfile:
    print(dictionary, file = outfile)