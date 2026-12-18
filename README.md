# amr-detect

![Python](https://img.shields.io/badge/Python-3.10%2B-blue)
![License](https://img.shields.io/badge/License-MIT-green)
![Tests](https://img.shields.io/badge/Tests-208%20passing-brightgreen)
![Version](https://img.shields.io/badge/Version-0.1.0-orange)

A lightweight, dependency-free Python package for detecting
antimicrobial resistance (AMR) genes in metagenomic sequencing
data using reference-based k-mer matching.

## Overview

Antimicrobial resistance (AMR) is a major challenge in public
health, agriculture and environmental monitoring. Identifying
antimicrobial resistance genes (ARGs) within complex microbial
communities is an important aspect of understanding the
distribution of resistance determinants.

`amr-detect` compares sequencing reads against a reference
database of known resistance genes using exact k-mer matching.
Candidate resistance genes are identified based on nucleotide
coverage and mean sequencing depth.

The package provides a modular Python API and a command-line
interface for processing sequencing datasets, with an optional
variant-selection strategy to reduce redundant predictions
among closely related reference genes.

## Features

- Reference-based AMR gene detection using exact k-mer matching.
- Configurable k-mer length, with a default of 19 nucleotides.
- Forward and reverse-complement strand matching.
- Position-aware read matching using consistent k-mer offsets.
- Independent read matching against candidate reference genes.
- Memory-efficient streaming of FASTQ files.
- Support for uncompressed and gzip-compressed FASTQ files.
- Support for multiple sequencing input files.
- Per-nucleotide depth tracking.
- Configurable coverage and mean depth thresholds.
- Optional winner-takes-all selection of homologous variants.
- TSV output for downstream analysis.
- Python API and command-line interface.
- Zero third-party runtime dependencies.
- 208 passing automated unit and integration tests.

## Installation

### From PyPI

Once version 0.1.0 is published:

```bash
pip install amr-detect
```

### From source

Clone the repository and install the package:

```bash
git clone https://github.com/vinitlol/Resistance-to-antibiotics.git
cd Resistance-to-antibiotics

python -m pip install .
```

For development:

```bash
python -m pip install -e ".[dev]"
```

Python 3.10 or later is required.

## Quick Start

Detect resistance genes using a reference FASTA file and a
gzip-compressed FASTQ file:

```bash
amr-detect \
    --reference resistance_genes.fasta \
    --reads sample.fastq.gz \
    --output results.tsv
```

Multiple FASTQ files can be processed together:

```bash
amr-detect \
    --reference resistance_genes.fasta \
    --reads sample_R1.fastq.gz sample_R2.fastq.gz \
    --output results.tsv
```

Paired-end reads are processed independently and their
sequencing evidence is accumulated across both files.

### Optional Variant Selection

Enable the winner-takes-all strategy to reduce redundant
predictions among closely related reference genes:

```bash
amr-detect \
    --reference resistance_genes.fasta \
    --reads sample_R1.fastq.gz sample_R2.fastq.gz \
    --output results.tsv \
    --winner-takes-all \
    --similarity-threshold 0.8
```

### Custom Detection Parameters

```bash
amr-detect \
    --reference resistance_genes.fasta \
    --reads sample.fastq.gz \
    --output results.tsv \
    --kmer-size 19 \
    --min-match-fraction 0.5 \
    --min-coverage 95 \
    --min-depth 10
```

## Command-Line Arguments

| Argument | Description | Default |
| --- | --- | --- |
| `-r`, `--reference` | Reference FASTA file | Required |
| `-i`, `--reads` | One or more FASTQ files | Required |
| `-o`, `--output` | Output TSV file | Standard output |
| `-k`, `--kmer-size` | K-mer length | 19 |
| `--min-match-fraction` | Minimum fraction of matching read k-mers | 0.5 |
| `--min-coverage` | Minimum reference gene coverage (%) | 95.0 |
| `--min-depth` | Minimum mean sequencing depth | 10.0 |
| `--winner-takes-all` | Enable homologous variant selection | Disabled |
| `--similarity-threshold` | Minimum Jaccard similarity for variant selection | 0.8 |
| `--version` | Display package version | |
| `-h`, `--help` | Display help information | |

The similarity threshold is only used when
`--winner-takes-all` is enabled.

## Output

The program reports candidate resistance genes in TSV format,
sorted by coverage in descending order, followed by mean
sequencing depth in descending order.

Example output:

| gene_id | coverage | mean_depth |
| --- | ---: | ---: |
| catB4_1_EU935739 | 100.00 | 91.74 |
| blaSHV-28_1_HM751101 | 100.00 | 72.02 |
| tet(A)_4_AJ517790 | 100.00 | 59.36 |
| aac(6')Ib-cr_1_DQ303918 | 100.00 | 50.38 |

Output columns:

- `gene_id`: Identifier from the reference FASTA file.
- `coverage`: Percentage of reference nucleotide positions
  supported by accepted read k-mers.
- `mean_depth`: Mean per-nucleotide depth across the entire
  reference gene.

If no output file is specified, results are written to standard
output. Diagnostic messages and execution statistics are
written to standard error.

## Methodology

### 1. Reference K-mer Indexing

Reference resistance genes are parsed from a FASTA file.

Each reference sequence is decomposed into overlapping
k-mers. An index maps each k-mer to the corresponding
reference gene identifiers and nucleotide positions.

### 2. Sequencing Read Processing

Sequencing reads are streamed from FASTQ files without
loading the entire dataset into memory.

K-mers are generated from both the forward sequence and its
reverse complement to account for sequencing strand
orientation.

K-mers containing ambiguous nucleotides (N) are excluded
from matching.

### 3. Position-Aware Read Matching

Matching k-mers are grouped by reference gene, strand
orientation and positional offset.

The positional offset is calculated as:

```text
offset = reference_position - read_position
```

Consistent offsets provide evidence that matching k-mers
originate from the same ungapped placement within a
reference sequence.

For each reference gene, the highest-scoring placement
is identified independently.

A placement is accepted when its matching k-mer fraction
satisfies the configured threshold. Equally scoring
placements within the same gene are rejected as ambiguous.

A read may contribute evidence to multiple reference genes,
allowing conserved regions of homologous genes to retain
sequencing support.

### 4. Coverage and Depth Calculation

For each accepted placement, nucleotide positions supported
by exact matching k-mers are recorded.

Overlapping k-mers from the same read contribute at most
one depth increment per nucleotide position within each
reference gene.

Gene coverage is calculated as:

```text
Coverage (%) = (Number of positions with depth > 0
                / Reference gene length) × 100
```

Mean sequencing depth is calculated as:

```text
Mean depth = Sum of nucleotide depths / Reference gene length
```

Uncovered nucleotide positions are included in the mean
depth calculation.

### 5. Candidate Gene Detection

Reference genes are retained when they satisfy both
detection thresholds.

The default thresholds are:

- Minimum coverage: 95%
- Minimum mean sequencing depth: 10×

The retained candidates are ranked by coverage and mean depth.

### 6. Optional Homologous Variant Selection

Closely related resistance genes may differ by only a small
number of nucleotides. Consequently, sequencing reads from
one gene may provide substantial coverage to several
homologous reference sequences.

The optional winner-takes-all strategy compares candidate
reference genes using Jaccard similarity between their
k-mer sets.

```text
Jaccard similarity = |A ∩ B| / |A ∪ B|
```

Candidates are processed in descending order of coverage
and mean depth.

A candidate is suppressed when a sufficiently similar,
previously retained candidate has:

- Better coverage and equal or greater mean depth; or
- Better mean depth and equal or greater coverage.

Candidates with conflicting or identical coverage and
depth evidence are retained.

This procedure is a heuristic intended to reduce redundant
predictions. It does not establish definitive variant identity
or exclude the possibility of coexisting homologous genes.

## Evaluation

The package was evaluated using a metagenomic sequencing
dataset provided as part of a bioinformatics programming
assignment at the Technical University of Denmark (DTU).

The reference database contained 2,126 resistance gene
sequences. The supplied assignment solution identified
15 expected resistance genes.

The evaluation used the following parameters:

| Parameter | Value |
| --- | ---: |
| K-mer length | 19 |
| Minimum matching fraction | 0.5 |
| Minimum coverage | 95% |
| Minimum mean depth | 10× |
| Variant similarity threshold | 0.8 |

### Detection Results

| Metric | Without variant selection | With variant selection |
| --- | ---: | ---: |
| Total candidate genes | 386 | 54 |
| Expected genes recovered | 15/15 | 15/15 |
| Recall against supplied solution | 100% | 100% |
| Additional detections | 371 | 39 |
| Missing expected genes | 0 | 0 |

These results demonstrate the behaviour of the algorithm
on a single evaluation dataset. Additional detections have
not been independently established as false positives.

### Algorithm Development

During redevelopment, several read-placement strategies
were investigated.

| Matching strategy | Expected genes recovered |
| --- | ---: |
| Unique-best placement | 2/15 |
| Shared-best placements | 3/15 |
| Independent per-gene matching | 15/15 |
| Per-gene matching with variant selection | 15/15 |

Independent per-gene matching improved sensitivity by
retaining sequencing evidence shared between closely
related reference genes.

Optional variant selection subsequently reduced redundant
candidate predictions.

## Python API

The detection pipeline can also be used programmatically:

```python
from amr_detect.pipeline import detect_amr_genes

results = detect_amr_genes(
    reference_file="resistance_genes.fasta",
    fastq_files=[
        "sample_R1.fastq.gz",
        "sample_R2.fastq.gz"
    ],
    k=19,
    min_match_fraction=0.5,
    min_coverage=95.0,
    min_depth=10.0,
    winner_takes_all=True,
    similarity_threshold=0.8
)

for result in results:
    print(result)
```

The function returns a list of dictionaries containing
the reference gene identifier, coverage and mean depth.

Example:

```python
[
    {
        "gene_id": "catB4_1_EU935739",
        "coverage": 100.0,
        "mean_depth": 91.74
    }
]
```

## Package Architecture

```text
src/amr_detect/
├── __init__.py
├── sequence.py
├── reference.py
├── reads.py
├── kmer_index.py
├── matching.py
├── coverage.py
├── variant_selection.py
├── pipeline.py
└── cli.py
```

| Module | Responsibility |
| --- | --- |
| `sequence.py` | DNA sequence representation and sequence operations |
| `reference.py` | Reference gene representation and FASTA parsing |
| `reads.py` | Sequencing read representation and FASTQ parsing |
| `kmer_index.py` | Reference k-mer index construction |
| `matching.py` | Position-aware read matching |
| `coverage.py` | Nucleotide depth accumulation and coverage calculation |
| `variant_selection.py` | Optional homologous variant selection |
| `pipeline.py` | End-to-end AMR detection pipeline |
| `cli.py` | Command-line interface and TSV output |

## Testing

The package currently includes 208 passing automated tests
covering:

- DNA sequence validation and manipulation.
- FASTA parsing.
- FASTQ parsing and gzip support.
- K-mer index construction.
- Forward and reverse-complement matching.
- Independent per-gene matching.
- Ambiguous placement handling.
- Nucleotide depth accumulation.
- Coverage and mean depth calculations.
- Homologous variant selection.
- Parameter validation and error handling.
- End-to-end pipeline integration.
- Command-line argument parsing and TSV output.

Install the development dependencies:

```bash
python -m pip install -e ".[dev]"
```

Run the test suite:

```bash
python -m pytest -v
```

The automated tests use small synthetic datasets and do not
require downloading the original metagenomic sequencing data.

## Limitations

- Exact k-mer matching is sensitive to sequencing errors,
  mutations and insertions or deletions.
- FASTQ quality scores are not currently used to weight
  sequencing evidence.
- Position-aware matching does not perform full sequence
  alignment or indel-aware read mapping.
- Shared reads may contribute evidence to multiple reference
  genes. Reported depth should therefore not be interpreted
  as uniquely assigned sequencing depth.
- The optional variant-selection strategy may suppress
  genuinely coexisting homologous genes.
- Jaccard similarity between k-mer sets is not equivalent
  to nucleotide sequence identity.
- Detection depends on the completeness and quality of the
  user-provided reference database.
- The current implementation does not independently annotate
  antibiotic resistance phenotypes or drug classes.
- The package has not been extensively validated across
  independent metagenomic datasets.

This software is an experimental bioinformatics tool
intended for research, education and software development.
It is not clinically validated and should not be used as
the sole basis for diagnostic or treatment decisions.

## Future Development

- Performance profiling and optimisation.
- Optional per-nucleotide coverage and depth visualisation.
- Quality-aware read matching.
- Improved discrimination of closely related gene variants.
- Reference database annotation support.
- Evaluation against established AMR detection tools.
- Validation using additional metagenomic sequencing datasets.

## Author

**Vinit Nilesh Vasa**

GitHub: [vasavinit](https://github.com/vasavinit)

## Acknowledgements

This project originated as a bioinformatics programming
assignment at the Technical University of Denmark (DTU),
originally completed collaboratively by Molly Hong Minh
and me.

The project was subsequently refactored by me into a 
modular, tested and installable Python package,
incorporating position-aware k-mer matching, independent
per-gene evidence accumulation, optional homologous variant
selection and a command-line interface.

The original assignment provided the problem formulation,
reference database, sequencing dataset and expected
resistance gene identifiers used during evaluation.

This is an independent software project and is not an
official DTU software release.

## License

This project is distributed under the MIT License.

See the [LICENSE](LICENSE) file for details.
