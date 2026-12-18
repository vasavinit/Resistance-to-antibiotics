from src.sequence import DNASequence

def match_reads(read, kmer_index, min_match_fraction = 0.5):
    """collects candidate reference positions supported by a sequencing read"""

    # validating min_match_fraction
    if not isinstance(min_match_fraction, (int, float)):
        raise TypeError("Fraction needs to be an integer or float")

    if not 0 <= min_match_fraction <= 1:
         raise ValueError("Fraction needs to be between 0 and 1")
    
    read_matches = {}
    k = kmer_index.k
    forward_kmers = read.get_kmers(k)

    # if the kmer length is greater than read length and forward_kmers is empty
    if not forward_kmers:
        return {}
    
    # getting kmers of the reverse complement
    rev_comp = read.reverse_complement()
    rev_read = DNASequence(read.id, rev_comp)
    reverse_kmers = rev_read.get_kmers(k)

    oriented_kmers = {
        "forward": forward_kmers,
        "reverse": reverse_kmers
    }

    for orientation, kmers in oriented_kmers.items():
        for read_position, kmer in enumerate(kmers):
            if "N" in kmer:
                continue

            if kmer in kmer_index.index:
                for gene_id, position in kmer_index.index[kmer]:
                    offset = position - read_position
                    placement = (gene_id, orientation, offset)
                    if placement not in read_matches:
                        read_matches[placement] = {"hits": 0,
                                                   "positions": set()}

                    read_matches[placement]["hits"] += 1
                    read_matches[placement]["positions"].update(range(position, position + k))

    # Group all candidate placements by gene ID
    placements_by_gene = {}

    for placement, match in read_matches.items():
        gene_id = placement[0]

        if gene_id not in placements_by_gene:
            placements_by_gene[gene_id] = []

        placements_by_gene[gene_id].append(placement)

    accepted_matches = {}

    # Evaluate each reference gene independently
    for gene_id, placements in placements_by_gene.items():

        # Find the maximum number of matching k-mers for this gene
        max_hits = max(
            read_matches[placement]["hits"]
            for placement in placements
        )

        # Calculate the matching fraction for this gene
        match_fraction = max_hits / len(forward_kmers)

        if match_fraction < min_match_fraction:
            continue

        # Identify the best placements within this gene
        best_placements = []

        for placement in placements:
            if read_matches[placement]["hits"] == max_hits:
                best_placements.append(placement)

        # Reject ambiguous placements within the same gene
        if len(best_placements) != 1:
            continue

        best_placement = best_placements[0]

        accepted_matches[gene_id] = read_matches[best_placement]["positions"]

    return accepted_matches