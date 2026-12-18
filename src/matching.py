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

    # getting the maximum numbers of kmer matches from the read to account for ties
    max_hits = 0

    for match in read_matches.values():
        if match["hits"] > max_hits:
            max_hits = match["hits"]

    best_placements = []

    # calculating the match fraction so best placements with low matching does not get included
    match_fraction = max_hits/len(forward_kmers)

    
    for placement, match in read_matches.items():
        if max_hits == match["hits"]:
            best_placements.append(placement)

    # if there is a tie i am rejecting the read
    if len(best_placements) != 1:
        return {}

    elif match_fraction < min_match_fraction:
        return {}

    else:
        best_placement = best_placements[0]
        return{best_placement[0]: read_matches[best_placement]["positions"]}


