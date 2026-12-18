def jaccard_similarity(kmers_a, kmers_b):
    """Calculates Jaccard similarity between two k-mer sets."""

    intersection = kmers_a & kmers_b
    union = kmers_a | kmers_b

    if not union:
        return 0.0

    return len(intersection) / len(union)


def select_variants(
    results,
    reference_genes,
    k=19,
    similarity_threshold=0.8
):
    """Selects better-supported variants among similar reference genes.

    Candidates are ranked by coverage and mean sequencing depth.
    A candidate is suppressed if a sufficiently similar, previously
    retained candidate has stronger coverage and depth evidence.

    Candidates with identical coverage and depth are retained.
    """

    # Parameter validation
    if not isinstance(k, int):
        raise TypeError("K-mer length must be an integer")

    if k <= 0:
        raise ValueError("K-mer length must be positive")

    if not isinstance(similarity_threshold, (int, float)):
        raise TypeError("Similarity threshold must be an integer or float")

    if not 0 <= similarity_threshold <= 1:
        raise ValueError("Similarity threshold must be between 0 and 1")

    # Sort candidates by coverage and mean depth
    sorted_results = sorted(
        results,
        key=lambda x: (x["coverage"], x["mean_depth"]),
        reverse=True
    )

    # Precompute k-mer sets for each candidate gene
    gene_kmers = {}

    for result in sorted_results:
        gene_id = result["gene_id"]
        gene = reference_genes[gene_id]

        gene_kmers[gene_id] = {
            kmer for kmer in gene.get_kmers(k)
            if "N" not in kmer
        }

    selected_genes = []

    # Compare each candidate against previously selected genes
    for candidate in sorted_results:

        candidate_id = candidate["gene_id"]
        suppress = False

        for selected in selected_genes:

            selected_id = selected["gene_id"]

            similarity = jaccard_similarity(
                gene_kmers[candidate_id],
                gene_kmers[selected_id]
            )

            if similarity < similarity_threshold:
                continue

            # Check whether the selected gene has stronger evidence
            better_coverage = (
                selected["coverage"] > candidate["coverage"]
                and selected["mean_depth"] >= candidate["mean_depth"]
            )

            better_depth = (
                selected["coverage"] >= candidate["coverage"]
                and selected["mean_depth"] > candidate["mean_depth"]
            )

            if better_coverage or better_depth:
                suppress = True
                break

        if not suppress:
            selected_genes.append(candidate)

    return selected_genes