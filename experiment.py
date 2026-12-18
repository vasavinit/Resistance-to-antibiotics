from src.pipeline import detect_amr_genes
from time import perf_counter

reference_file = "testdata/resistance_genes.fsa"

fastq_files = [
    "testdata/Unknown3_raw_reads_1.txt.gz",
    "testdata/Unknown3_raw_reads_2.txt.gz"
]

expected_genes = {
    "aac(6')Ib-cr_1_DQ303918",
    "strA_4_AF321551",
    "strB_1_M96392",
    "aac(3)-IIa_1_CP023555.1",
    "blaCTX-M-15_23_DQ302097",
    "blaOXA-1_1_J02967",
    "blaSHV-28_1_HM751101",
    "blaTEM-1B_1_JF910132",
    "fosA_3_ACWO01000079",
    "catB4_1_EU935739",
    "oqxA_1_EU370913",
    "oqxB_1_EU370913",
    "sul2_2_GQ421466",
    "tet(A)_4_AJ517790",
    "dfrA14_1_DQ388123"
}

start = perf_counter()

results = detect_amr_genes(
    reference_file,
    fastq_files,
    k=19,
    min_match_fraction=0.5,
    min_coverage=95,
    min_depth=10,
    winner_takes_all = True,
    similarity_threshold = 0.8
)

end = perf_counter()

print(f"{'Gene ID':<35} {'Coverage (%)':>15} {'Mean depth':>15}")
print("-" * 67)

found_genes = set()

for result in results:
    if result["gene_id"] in expected_genes:
        print(
            f"{result['gene_id']:<35} "
            f"{result['coverage']:>15.2f} "
            f"{result['mean_depth']:>15.2f}"
        )
        found_genes.add(result["gene_id"])

print("-" * 67)

print("Expected genes absent from reference:", expected_genes - found_genes)
print(f"Execution time: {end - start:.2f} seconds")

detected_genes = {
    result["gene_id"]
    for result in results
    if result["coverage"] >= 95
    and result["mean_depth"] >= 10
}

true_positives = detected_genes & expected_genes
additional_genes = detected_genes - expected_genes
missing_genes = expected_genes - detected_genes

print("\nDetection summary")
print(f"Total detected genes: {len(detected_genes)}")
print(f"Expected genes recovered: {len(true_positives)}")
print(f"Additional genes: {len(additional_genes)}")
print(f"Missing genes: {len(missing_genes)}")

print("\nAdditional detected genes:")

for result in results:
    if result["gene_id"] in additional_genes:
        print(
            f"{result['gene_id']:<35} "
            f"{result['coverage']:>15.2f} "
            f"{result['mean_depth']:>15.2f}"
        )