from src.sequence import DNASequence

class ReferenceGene(DNASequence):
    # initialising the object's attributes
    def __init__(self, id, description, sequence):
        super().__init__(id, sequence)
        self.description = description
                
def parse_fasta(fasta_file):
    """reads the fasta file and stores each ReferenceGene object in a dictionary"""
    reference_genes = {}
    with open (fasta_file, 'r') as infile:
        gene_id = None
        description = ""
        sequence = ""
        for line in infile:
            line = line.strip()
            if not line:
                continue
            
            if line.startswith(">"):

                if gene_id is not None:
                    reference_genes[gene_id] = ReferenceGene(gene_id, description, sequence)
               
                header = line[1:].split(maxsplit = 1)

                if not header:
                    raise ValueError("FASTA header is missing a gene ID!")

                gene_id = header[0]
                if gene_id in reference_genes:
                    raise ValueError(f"2 instances of the same gene: {gene_id}!")

                # checking if description is present or not
                if len(header) != 2:
                    description = ""
                else:
                    description = header[1]
                sequence = ""

            else:
                if gene_id is None:
                    raise ValueError(f"No header found for the sequence: {line}")
                sequence += line

        # adding last gene
        if gene_id is not None:
            reference_genes[gene_id] = ReferenceGene(gene_id, description, sequence)
        
    # check for empty fasta file
    if not reference_genes:
        raise ValueError("FASTA file is empty!")
    
    return reference_genes