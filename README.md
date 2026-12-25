# GenomeLab — SARS-CoV-2 Genomic Analysis

![Python](https://img.shields.io/badge/Python-3.12-3776AB?logo=python&logoColor=white)
![Streamlit](https://img.shields.io/badge/Streamlit-Dashboard-FF4B4B?logo=streamlit&logoColor=white)
![MAFFT](https://img.shields.io/badge/MAFFT-7.526-8055A5)
![Tests](https://img.shields.io/badge/Automated%20tests-565-8055A5)

GenomeLab is a modular bioinformatics application developed to investigate genomic differences and evolutionary relationships among SARS-CoV-2 variants. It integrates sequence preprocessing, alignment, mutation detection, phylogenetic analysis and interactive visualization into a single workflow.

Developed as part of the **CENG461 Bioinformatics** course at Gazi University, Department of Computer Engineering.

## Table of Contents

- [Objectives](#objectives)
- [Dataset](#dataset)
- [Analysis Pipeline](#analysis-pipeline)
- [Methods and Algorithms](#methods-and-algorithms)
- [Key Results](#key-results)
- [Interactive Dashboard](#interactive-dashboard)
- [Installation and Usage](#installation-and-usage)
- [Testing](#testing)
- [Outputs](#outputs)
- [Limitations](#limitations)
- [References](#references)
- [Contributors](#contributors)

## Objectives

- Compare SARS-CoV-2 genomes against a common reference sequence.
- Identify nucleotide mutations and investigate their effects on coding regions and amino acids.
- Analyze mutation frequencies and variant-specific genomic profiles.
- Investigate genetic distances, conserved regions and evolutionary relationships.
- Provide an interactive dashboard for exploring analysis results.
- Support reuse with different genomic datasets and sample sizes through a modular, configurable architecture.

## Dataset

The study uses 26 SARS-CoV-2 genomes, including the Wuhan reference genome and 25 query genomes representing five variant groups.

| Group | Number of genomes |
| --- | ---: |
| Wuhan reference | 1 |
| Alpha | 5 |
| Beta | 5 |
| Gamma | 5 |
| Delta | 5 |
| Omicron | 5 |
| **Total** | **26** |

- **Reference accession:** [NC_045512.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_045512.2)
- **Reference length:** 29,903 bp
- **Spike RBD reference interval:** 22,517–23,185 (1-based, inclusive)
- **Data formats:** FASTA, GenBank and associated sample metadata

## Analysis Pipeline

```mermaid
flowchart TD
    A[Genome sequences and metadata] --> B[Data preprocessing]
    B --> C[Multiple sequence alignment]
    C --> D[Pairwise alignment and dot plots]
    C --> E[Mutation analysis]
    C --> F[Phylogenetic analysis]
    E --> G[Variant comparison]
    F --> G
    D --> H[Reports and visualizations]
    G --> H
    H --> I[GenomeLab dashboard]
```

## Methods and Algorithms

| Module | Methods | Purpose |
| --- | --- | --- |
| Preprocessing | Sequence validation, standardization, GC content, ambiguous-base ratio | Prepare consistent genomic inputs |
| Multiple alignment | MAFFT | Align all genomes in a shared coordinate system |
| Global alignment | Needleman–Wunsch | Compare complete extracted RBD sequences |
| Local alignment | Smith–Waterman | Identify the best matching RBD subsequences |
| Similarity visualization | Dot plot | Visualize matching sequence positions |
| Mutation analysis | Reference-based comparison and coordinate mapping | Detect substitutions, insertions and deletions |
| Amino acid analysis | Coding-region annotation and codon translation | Classify potential protein-level effects |
| Genetic distance | p-distance, Jukes–Cantor | Quantify genomic divergence |
| Phylogenetic reconstruction | Neighbor-Joining, UPGMA | Infer distance-based evolutionary relationships |
| Tree evaluation | Bootstrap resampling, Robinson–Foulds distance | Assess branch support and compare tree topologies |
| Conservation analysis | Conserved-site and region detection | Identify stable genomic regions |

Pairwise alignment uses a match score of +1, mismatch penalty of −1 and gap penalty of −2. Needleman–Wunsch and Smith–Waterman use dynamic programming with O(mn) time complexity for sequences of lengths m and n.

## Key Results

### Sequence Alignment

| Metric | Result |
| --- | ---: |
| Aligned genomes | 26 |
| Multiple alignment length | 29,916 columns |
| Reference gap columns | 13 |
| RBD pairwise comparisons | 25 |
| Mean RBD sequence identity | 99.2346% |

### Mutation Analysis

| Metric | Result |
| --- | ---: |
| Total mutation observations | 1,075 |
| Unique mutations | 300 |
| Substitutions | 988 |
| Insertions | 10 |
| Deletions | 77 |
| Coding-region mutation observations | 1,005 |
| Non-coding mutation observations | 70 |
| Spike RBD mutation observations | 128 |
| Variant-characteristic mutations | 122 |

| Variant | Mutation observations |
| --- | ---: |
| Alpha | 205 |
| Beta | 128 |
| Gamma | 190 |
| Delta | 288 |
| Omicron | 264 |

Four nucleotide mutations were observed in all 25 query genomes: `A23403G`, `C14408T`, `C241T` and `C3037T`.

Mutation observations count occurrences across samples, whereas unique mutations count distinct mutation events. Variant-characteristic and shared mutations refer to the selected dataset, not necessarily all circulating genomes.

### Phylogenetic Analysis

| Metric | Result |
| --- | ---: |
| Conserved sites | 29,516 |
| Variable sites | 143 |
| Conserved regions | 115 |
| Longest conserved region | 2,232 bp |
| Bootstrap replicates | 100 |
| Exported Newick trees | 8 |

The conserved and variable site counts follow the analysis module's filtering criteria and do not necessarily partition every alignment column. Distance-based trees provide an exploratory representation of genetic relationships among the selected genomes.

## Interactive Dashboard

GenomeLab provides a Streamlit-based interface for exploring genomic data, visualizations, numerical results and pipeline outputs.

| Workspace | Pages |
| --- | --- |
| Workspace | Overview, Dataset Explorer |
| Genomic Analysis | Preprocessing, Sequence Alignment, Mutation Analysis, Phylogenetic Analysis, Variant Comparison |
| Project Management | Reports & Export, Pipeline & Tests |

The dashboard brings together sequence statistics, mutation profiles, alignment visualizations, phylogenetic trees and exported reports without requiring users to inspect individual output files manually.

## Installation and Usage

### Requirements

- Python 3.12
- MAFFT 7.526 (installed separately and accessible to the project)
- Git

### Setup

```bash
git clone https://github.com/spnelifeyza/SARS-CoV-2-Genomic-Analysis.git
cd SARS-CoV-2-Genomic-Analysis
python -m venv .venv
```

Activate the virtual environment on Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

On Linux or macOS:

```bash
source .venv/bin/activate
```

Install Python dependencies:

```bash
python -m pip install -r requirements.txt
```

Ensure that MAFFT is available and that the input genome files, metadata and configuration paths are correctly set before running the analysis.

### Run the Analysis

Execute the preprocessing stage first, followed by alignment, mutation analysis and phylogenetic analysis. For example, the alignment pipeline can be launched from the repository root:

```bash
python -m src.alignment.pipeline
```

Verbose alignment logging:

```bash
python -m src.alignment.pipeline --verbose
```

### Launch the Dashboard

Use Streamlit with the dashboard entry-point script in the `dashboard/` directory:

```bash
streamlit run <dashboard-entry-point.py>
```

Replace the placeholder with the actual dashboard entry-point path. Generate the analysis outputs before opening result-dependent pages.

## Testing

The project includes automated tests for the core genomic analysis modules.

| Module | Automated tests |
| --- | ---: |
| Data preprocessing | 39 |
| Sequence alignment | 90 |
| Mutation analysis | 308 |
| Phylogenetic analysis | 128 |
| **Total** | **565** |

Run the test suite from the repository root:

```bash
python -m pytest tests/ -v
```

## Outputs

The analysis workflow produces machine-readable and human-readable outputs, including CSV tables, JSON summaries, Newick trees, figures, logs and analysis reports.

```text
results/
├── figures/
│   ├── preprocessing/
│   ├── alignment/
│   ├── mutation/
│   └── phylogenetic analysis outputs
├── logs/
└── reports/
    └── tests/
```

Generated data and results may be excluded from version control. Run the analysis pipelines locally to regenerate them when necessary.

## Limitations

This project is an educational genomic analysis prototype. The dataset contains five query genomes per variant, so the findings should not be interpreted as population-wide mutation frequencies or clinical conclusions.

Phylogenetic results depend on sequence quality, alignment, distance models and sampling. The software is not intended for clinical diagnosis.

## References

- [NCBI Reference Sequence: SARS-CoV-2 NC_045512.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_045512.2)
- [MAFFT — Multiple Sequence Alignment Software](https://mafft.cbrc.jp/alignment/software/)
- [Needleman & Wunsch (1970) — Global sequence alignment](https://doi.org/10.1016/0022-2836(70)90057-4)
- [Smith & Waterman (1981) — Local sequence alignment](https://doi.org/10.1016/0022-2836(81)90087-5)
- [Saitou & Nei (1987) — Neighbor-Joining](https://doi.org/10.1093/oxfordjournals.molbev.a040454)
- [Felsenstein (1985) — Bootstrap confidence limits on phylogenies](https://doi.org/10.1111/j.1558-5646.1985.tb00420.x)
- [Streamlit Documentation](https://docs.streamlit.io/)

## Contributors

- **Feyza SAPAN**
- **Yiğit ÜNAL**

---

Gazi University | Department of Computer Engineering | CENG461 Bioinformatics | 2026