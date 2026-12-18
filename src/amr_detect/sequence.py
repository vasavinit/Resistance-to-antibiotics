class DNASequence:
    def __init__(self, id, sequence):

        if not id:
            raise ValueError("No identifier found for the sequence")

        self.id = id

        if not sequence:
            raise ValueError(f"No sequence found for the id: {self.id} ")

        sequence = sequence.upper()

        # checking for invalid char
        valid_char = {"A","T","G","C","N"}
        invalid_chars = set(sequence) - valid_char
        if invalid_chars:
            raise ValueError(f"Invalid characters {invalid_chars} found in id: {self.id}")

        self.sequence = sequence
        self.sequence_length = len(sequence)

    def get_kmers(self, k):
        """provides a list of kmers of the sequence of length k"""
    
        if not isinstance(k, int):
            raise TypeError("Only integers allowed!")
    
        if k <= 0:
            raise ValueError("kmer length can't be 0 or less than 0")
    
        kmers = []
        for i in range(0, self.sequence_length-k+1):
            kmers.append(self.sequence[i:i+k])
        return kmers

    def reverse_complement(self):
        """makes complement of a dna strand and reverses it"""

        complement_table = str.maketrans("ATCGN", "TAGCN")
        return self.sequence.translate(complement_table)[::-1]