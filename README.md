# Resistance-to-antibiotics
Antibiotic resistance is a major challenge to both public health and agriculture, driven by the increasing
prevalence of resistant bacterial strains in both human and animal environments. Quick and accurate
identification of antibiotic-resistant genes (ARGs) in complex biological samples such as stool or sewage is
important for making informed decisions about treatment, infection control, and environmental monitoring.

This project aims to analyse next-generation sequencing (NGS) data in order to detect ARGs within
metagenomic samples. Metagenomic sequencing captures genetic material from an entire microbial community, providing a comprehensive view of the resistance genes present in a sample. The complexity of
this dataset requires robust computational methods that can differentiate between true ARGs and similar
non-resistant gene variants.

By using a k-mer based approach, this program compares NGS reads (FASTQ file) against a known
database of resistance genes (FASTA file), identifying which genes are present based on sequence coverage
and depth. Thresholds filter out unreliable matches and reduce false positives from sequencing errors,
ensuring accurate gene detection for surveillance and diagnostic use.

## Run
Navigate to `src/` containing the `core.py` file, the FASTA file and the FASTQ file/files, then execute in a terminal:
```
python3 core.py <FASTA_file> <FASTQ_file_1> <FASTQ_file_2>  # if there are 2 FASTQ files
```
### Test
Navigate to the parent directory containing `src/`, `test/`, and `testdata/`, then execute in a terminal:
```
pytest test
```

## Example
An output table is generated sorted by coverage, then depth. 

![Image](https://github.com/user-attachments/assets/233ce10e-687b-4fde-8871-7ae3d9a75c03)

Although commented out, code is also included to generate plots of the depth for each position of the gene that seems to be present in the sample. 

![Image](https://github.com/user-attachments/assets/7356bd42-e2f5-4eb4-a2e2-45f9702f4f53)

## Authors
👤 Molly Hong Minh&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;👤 Vinit Nilesh Vasa
