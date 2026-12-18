from src.reference import parse_fasta
from src.kmer_index import KmerIndex
from src.reads import parse_fastq
from src.matching import match_reads
from src.coverage import CoverageTracker
from src.variant_selection import select_variants
import math

def detect_amr_genes(reference_file, fastq_files,
                     k = 19,
                     min_match_fraction = 0.5,
                     min_coverage = 95.0,
                     min_depth = 10,
                    winner_takes_all = False,
                    similarity_threshold = 0.8):

    """running all the individual components for detection"""

    # validating the input parameters
    if not isinstance(min_coverage, (int, float)) or not isinstance(min_depth, (int, float)):
        raise TypeError("Coverage/Depth needs to be an integer or float")

    if not 0 <= min_coverage <= 100:
        raise ValueError("Minimum coverage should be between 0 and 100")

    if min_depth < 0 or not math.isfinite(min_depth):
        raise ValueError("Minimum depth must be finite and non-negative")

    if not isinstance(fastq_files, (list, tuple)):
        raise TypeError("FASTQ files must be provided as a list or tuple")

    if not fastq_files:
        raise ValueError("No FASTQ files provided")

    if not isinstance(k, int):
        raise TypeError("Only integers allowed!")
    if k <= 0:
        raise ValueError("kmer length can't be 0 or less than 0")

    if not isinstance(min_match_fraction, (int, float)):
        raise TypeError("Fraction needs to be an integer or float")
    
    if not 0 <= min_match_fraction <= 1:
        raise ValueError("Fraction needs to be between 0 and 1")


    reference_genes = parse_fasta(reference_file)
    kmer_index = KmerIndex(reference_genes, k)
    tracker = CoverageTracker(reference_genes)

    # processing the sequencing reads
    for file in fastq_files:
        reads = parse_fastq(file)
        for read in reads:
            read_matches = match_reads(read,kmer_index, min_match_fraction)
            tracker.update_depth(read_matches)

    # making a list of all the genes that have coverage and depth more than minimum
    results = []

    for gene_id in reference_genes:
        coverage = tracker.get_coverage(gene_id)
        depth = tracker.get_mean_depth(gene_id)

        if coverage >= min_coverage and depth >= min_depth:
            selected_genes = {}
            selected_genes["gene_id"] = gene_id
            selected_genes["coverage"] = coverage
            selected_genes["mean_depth"] = depth
            results.append(selected_genes)

    # sorting the list according to coverage and then mean_depth if coverage is the same
    results.sort(key=lambda x: (x["coverage"], x["mean_depth"]), reverse=True)

    if winner_takes_all:
        results = select_variants(
            results,
            reference_genes,
            k=k,
            similarity_threshold=similarity_threshold
            )


    return results

    
