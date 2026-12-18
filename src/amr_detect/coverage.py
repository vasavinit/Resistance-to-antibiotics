class CoverageTracker:
    def __init__(self, reference_genes):
        self.reference_genes = reference_genes

        self.gene_depth = {}

        for gene_id, gene in reference_genes.items():
            self.gene_depth[gene_id] = [0]*gene.sequence_length

    def update_depth(self, read_matches):
        """Updates nucleotide depth using matches from an individual read"""

        for gene_id, positions in read_matches.items():
            for position in positions:
                self.gene_depth[gene_id][position] += 1

    def get_coverage(self, gene_id):
        """returns teh percentage of the reference gene covered by reads"""

        covered_positions = 0
        positions = self.gene_depth[gene_id]

        for depth in positions:
            if depth > 0:
                covered_positions += 1

        return (covered_positions/len(positions))*100

    def get_mean_depth(self, gene_id):
        """returns the mean sequencing depth of refernce gene"""

        positions = self.gene_depth[gene_id]
        return sum(positions)/len(positions)