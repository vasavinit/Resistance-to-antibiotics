class KmerIndex:
    def __init__(self, reference_genes, k=19):
        
        self.reference_genes = reference_genes  
        
        if not isinstance(k, int):
              raise TypeError("Only integers allowed!")
        if k <= 0:
             raise ValueError("kmer length can't be 0 or less than 0")

        self.k = k
        self.index = {}
        self.build_index()

    def build_index(self):
         """builds a dictionary with the key as the kmers and value as 
         the gene in which it occurs and the position"""

         self.index = {}   # so that every call starts with empty dict
         for key, gene in self.reference_genes.items():
              kmers = gene.get_kmers(self.k)

              for position, kmer in enumerate(kmers):
                   if kmer in self.index:
                        self.index[kmer].append((key, position))
                   else:
                       self.index[kmer] = [(key,position)]

