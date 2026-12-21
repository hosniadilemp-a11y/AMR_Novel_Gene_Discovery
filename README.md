
# AMR Novel Gene Discovery

[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-3.12-blue.svg)](https://www.python.org/)
[![Conda](https://img.shields.io/badge/Conda-Supported-44A833.svg?logo=anaconda&logoColor=white)](https://anaconda.org/)
[![Ubuntu](https://img.shields.io/badge/Tested%20on-Ubuntu%2024.04-E95420.svg?logo=ubuntu)](https://ubuntu.com/)
[![GitHub release](https://img.shields.io/github/v/release/hosniadilemp-a11y/AMR_Novel_Gene_Discovery)](https://github.com/hosniadilemp-a11y/AMR_Novel_Gene_Discovery/releases)
[![GitHub last commit](https://img.shields.io/github/last-commit/hosniadilemp-a11y/AMR_Novel_Gene_Discovery)](https://github.com/hosniadilemp-a11y/AMR_Novel_Gene_Discovery/commits/main)
[![GitHub issues](https://img.shields.io/github/issues/hosniadilemp-a11y/AMR_Novel_Gene_Discovery)](https://github.com/hosniadilemp-a11y/AMR_Novel_Gene_Discovery/issues)
[![GitHub stars](https://img.shields.io/github/stars/hosniadilemp-a11y/AMR_Novel_Gene_Discovery?style=social)](https://github.com/hosniadilemp-a11y/AMR_Novel_Gene_Discovery/stargazers)

![Zenodo](https://img.shields.io/badge/Zenodo-Archive-blue)

![Organism](https://img.shields.io/badge/Organism-Escherichia%20coli-blue)
![Research](https://img.shields.io/badge/Research-Antimicrobial%20Resistance-red)
![Pipeline](https://img.shields.io/badge/Pipeline-Pangenomics-success)
![GraphML](https://img.shields.io/badge/Machine%20Learning-Graph%20Neural%20Networks-orange)
![Status](https://img.shields.io/badge/Status-Reproducible-brightgreen)
![Method](https://img.shields.io/badge/Method-Structural%20Bioinformatics-orange)
![AI](https://img.shields.io/badge/AI-Protein%20Language%20Models-blue)
![GNN](https://img.shields.io/badge/Machine%20Learning-Graph%20Neural%20Networks-ff69b4)
![Docking](https://img.shields.io/badge/Molecular-Docking-success)
![MD](https://img.shields.io/badge/Molecular%20Dynamics-OpenMM-blue)
![Foldseek](https://img.shields.io/badge/Foldseek-Enabled-success)
# AMR Novel Gene Discovery — Reproducibility Package

**Manuscript:** Structure-guided prioritization of divergent virulence and resistance candidates in an open pangenome clinical *Escherichia coli* isolate

**Journal:** ---

**Authors:** Sarra Benmoumou-Hosni, Atika Meklat, Ikram Haleche

**Isolate:** *Escherichia coli* QA5221 (Sequence Type ST354, ExPEC)

**Raw Sequencing Reads:** NCBI SRA accession **SRR39314025** ![NCBI](https://img.shields.io/badge/NCBI-SRR39314025-blue)
 (BioProject: **PRJNA1481519**) ![BioProject](https://img.shields.io/badge/BioProject-PRJNA1481519-green)

[![Paper](https://img.shields.io/badge/Paper-Microbiology-blue)]()
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21073429.svg)](https://doi.org/10.5281/zenodo.21073429)
[![Citation](https://img.shields.io/badge/Citation-CFF-blue)](CITATION.cff)
[![Python](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](https://www.python.org/)
[![Conda](https://img.shields.io/badge/Conda-Environment-44A833.svg?logo=anaconda&logoColor=white)](environment/environment.yml)
[![OS](https://img.shields.io/badge/OS-Linux%20%7C%20Windows-lightgrey.svg)](https://github.com/hosniadilemp-a11y/AMR_Novel_Gene_Discovery)
[![Ubuntu](https://img.shields.io/badge/Tested%20on-Ubuntu%2024.04-E95420.svg?logo=ubuntu)](https://ubuntu.com/)
[![GitHub Release](https://img.shields.io/github/v/release/hosniadilemp-a11y/AMR_Novel_Gene_Discovery)](https://github.com/hosniadilemp-a11y/AMR_Novel_Gene_Discovery/releases)
[![NCBI SRA](https://img.shields.io/badge/NCBI%20SRA-SRR39314025-blue)](https://www.ncbi.nlm.nih.gov/sra/SRR39314025)
[![BioProject](https://img.shields.io/badge/BioProject-PRJNA1481519-green)](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1481519)
<br>
![Organism](https://img.shields.io/badge/Organism-Escherichia%20coli-3776AB)
![Species](https://img.shields.io/badge/ST-ST354-success)
![Domain](https://img.shields.io/badge/Research-AMR-red)
![Pipeline](https://img.shields.io/badge/Pipeline-Pangenomics-blueviolet)
![Method](https://img.shields.io/badge/Method-Structural%20Bioinformatics-orange)
![AI](https://img.shields.io/badge/AI-Protein%20Language%20Models-blue)
![MD](https://img.shields.io/badge/Molecular%20Dynamics-OpenMM-blue)
![Reproducible](https://img.shields.io/badge/Reproducible-Research-brightgreen)
![FAIR](https://img.shields.io/badge/FAIR-Compliant-success)
![Documentation](https://img.shields.io/badge/Documentation-Complete-success)

## Pipeline Schema

![Computational Genomics Prioritization Pipeline Schema](figures/Fig01_Discovery_Pipeline_Schema.png)

---

## Table of Contents

1. [Scientific Objective](#scientific-objective)
2. [Repository Structure](#repository-structure)
3. [System Requirements](#system-requirements)
4. [Installation](#installation)
5. [Data Acquisition](#data-acquisition)
6. [Pipeline Overview](#pipeline-overview)
7. [Step-by-Step Execution](#step-by-step-execution)
8. [Cross-Taxa & Custom Isolate Quickstart](#cross-taxa--custom-isolate-quickstart)
9. [Figure and Table Map](#figure-and-table-map)
10. [Supplementary Materials](#supplementary-materials)
11. [Computational Resources](#computational-resources)
12. [Reproducibility Notes](#reproducibility-notes)
13. [Citation](#citation)

---

## Scientific Objective

A substantial fraction of predicted coding sequences in draft bacterial genomes—frequently exceeding 30%—are classified as hypothetical proteins because they lie in the "twilight zone" of sequence homology (<20–25% amino acid identity with characterized proteins). These divergent genes may encode unannotated antimicrobial resistance (AMR) or virulence determinants that escape detection by standard sequence-alignment tools.

This repository provides an automated, structure-guided computational framework designed to:

1. **Characterize** clinical bacterial draft genomes through automated de novo assembly, annotation, mobile genetic element (MGE) detection, and lineage-specific pangenome profiling.
2. **Isolate** pangenomic singleton hypothetical proteins residing in the sequence homology "twilight zone" (<20–25% sequence identity).
3. **Prioritize and Validate** functional resistance and virulence candidates through an integrated pangenome-to-structure pipeline combining:
   - High-throughput 3D structural fold prediction (ESMFold, AlphaFold3)
   - Structural fold homology search against structural databases (Foldseek, TM-align)
   - Protein language model representations (ESM-2 650M, UMAP, t-SNE)
   - Explicit-solvent molecular dynamics simulations (OpenMM)
   - Molecular docking and MM-GBSA binding free energy validation (AutoDock Vina)

---

## Repository Structure

```
AMR_Novel_Gene_Discovery/
├── README.md                          # This file
├── LICENSE                            # MIT License
├── CITATION.cff                       # Citation metadata
├── .gitignore                         # Files not tracked by git
│
├── environment/
│   ├── environment.yml                # Conda environment (amr_env)
│   ├── requirements.txt               # Python pip packages
│   └── INSTALL.md                     # Detailed installation guide
│
├── config/
│   ├── pipeline_config.yaml           # Master pipeline parameters
│   └── md_config.yaml                 # Molecular dynamics parameters
│
├── scripts/
│   ├── 01_qc_trimming.sh              # Step 1: FastQC + Cutadapt + MultiQC
│   ├── 02_assembly.sh                 # Step 2: SPAdes + QUAST + Minimap2 + mosdepth
│   ├── 03_annotation.sh               # Step 3: Prokka + ABRicate + AMRFinderPlus + MOB-suite
│   ├── 03b_pangenome.sh               # Step 3b: Download genomes + Panaroo + IQ-TREE
│   ├── 04_mge_detection.sh            # Step 4: ISEScan + IntegronFinder + clinker
│   ├── 05_novel_candidates.py         # Step 5: Pangenome singleton extraction + BLASTp + Pfam
│   ├── 06a_esmfold_prediction.py      # Step 6a: ESMFold structure prediction (Kaggle/GPU)
│   ├── 06b_foldseek_search.py         # Step 6b: Foldseek structural homology search
│   ├── 06c_tmalign_validation.py      # Step 6c: Local TM-align validation
│   ├── 07_plm_embeddings.py           # Step 7: ESM-2 PLM embeddings + UMAP + t-SNE + DeepARG
│   ├── 08_novelty_scoring.py          # Step 8: 16-point weighted novelty scoring
│   ├── 09a_md_setup.py                # Step 9a: OpenMM MD system preparation
│   ├── 09b_md_production.py           # Step 9b: OpenMM MD production run
│   ├── 09c_md_analysis.py             # Step 9c: RMSD, RMSF, Rg, DCCM, block averaging
│   ├── 10_docking.py                  # Step 10: AutoDock Vina docking + MM-GBSA
│   ├── generate_figures.py            # Generates all publication figures (Fig 1–23)
│   ├── download_genomes.py            # NCBI genome batch downloader
│   └── annotate_references.py         # Parallel Prokka annotation of reference genomes
│
├── workflows/
│   ├── run_all.sh                     # Master pipeline orchestrator
│   ├── run_genomics_only.sh           # Steps 1–8 (no MD/docking)
│   └── run_md_only.sh                 # MD and docking steps only
│
├── data/
│   ├── README.md                      # Data acquisition instructions
│   ├── reference_accessions/
│   │   ├── st354_cohort_accessions.txt     # 32 ST354 reference genomes (NCBI)
│   │   └── outgroup_accessions.txt         # 4 outgroup reference genomes
│   └── sequences/
│       ├── candidates.faa             # Filtered candidate protein sequences (FASTA)
│       ├── prioritized_candidates.faa # Prioritized candidate subset (FASTA)
│       └── amr_reference_panel.faa    # Reference AMR protein panel (FASTA)
│
├── results/
│   ├── README.md
│   ├── step5_candidates/
│   │   ├── prioritized_candidates.tsv # Prioritized candidate summary table
│   │   └── advanced_stats_results.json
│   ├── step7_plm/
│   │   ├── esm2_650m_embeddings.npy   # 1280-dim ESM-2 embeddings
│   │   ├── esm2_650m_coordinates.tsv  # UMAP + t-SNE 2D coordinates
│   │   └── plm_distance_matrix.tsv    # Pairwise Euclidean distances
│   ├── step7_docking/
│   │   ├── docking_specificity_results.tsv
│   │   └── mmgbsa_binding_energies.tsv
│   └── step7_blast/
│       └── candidate_*_blast_hits.tsv # Homology search results per candidate
│
├── figures/
│   ├── README.md                      # Figure-to-script mapping table
│   └── [all manuscript figures — PDF + PNG]
│
├── logs/
│   ├── README.md                      # Log file registry
│   ├── step1_cutadapt.log
│   ├── step7_md_*.csv                 # Molecular dynamics thermodynamic logs
│   └── step7_vina_docking/            # AutoDock Vina log files per ligand
│
├── supplementary/
│   ├── Supplementary_Data_1_1200_Genomes_Catalog.tsv
│   ├── Table_S1_Assembly_QC.tsv
│   ├── Table_S2_ST354_Cohort_Accessions.tsv
│   ├── Table_S6_Codon_Bias_Statistics.tsv
│   ├── Table_S8_Foldseek_Alignments.tsv
│   ├── Table_S11_PanGWAS_Results.tsv
│   └── pan_gwas_association_results.csv
│
├── minor_revision_validation/
│   ├── README.md                      # Minor revision audit & validation guide
│   ├── foldseek_original_json/        # Archived Step 6 Foldseek JSON outputs
│   ├── raw_structural_outputs/        # Verbatim local TM-align logs & domain PDBs
│   ├── raw_docking_validation/        # Biological-assembly Vina logs & docked poses
│   ├── data/                          # Machine-readable summary tables (CSV/TSV)
│   └── scripts/                       # Minor revision validation & plotting scripts
│
└── docs/
    ├── installation.md
    ├── pipeline_overview.md
    ├── reproducibility_notes.md
    └── figure_table_map.md
```

---

## System Requirements
![GPU](https://img.shields.io/badge/GPU-Kaggle%20T4-important)
![GPU2](https://img.shields.io/badge/GPU-RTX3090-success)
![CPU](https://img.shields.io/badge/CPU-16%20Cores-blue)
![RAM](https://img.shields.io/badge/RAM-64GB-blue)


| Component | Requirement |
|---|---|
| **Operating System** | Linux (Ubuntu 20.04+ / Debian 11+ recommended) |
| **CPU** | Minimum 8 cores; 16+ cores recommended for pangenome steps |
| **RAM** | Minimum 32 GB; 64 GB recommended for Panaroo (400 genome cohort) |
| **Storage** | ~500 GB free space (raw reads + assemblies + MD trajectories) |
| **GPU** | NVIDIA GPU with 16+ GB VRAM for ESMFold (optional; Kaggle T4 used) |
| **Python** | 3.10–3.12 (see conda environment) |
| **Conda** | Miniconda3 or Anaconda |

> **Note on GPU steps:** ESMFold (Step 6) and PLM embedding extraction (Step 7) require a GPU. The scripts are configured to run on [Kaggle](https://www.kaggle.com/) free T4 GPU notebooks. Instructions for uploading and running Kaggle notebooks are in `docs/pipeline_overview.md`.

---

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/hosniadilemp-a11y/AMR_Novel_Gene_Discovery.git
cd AMR_Novel_Gene_Discovery
```

### 2. Create the Conda environment

```bash
conda env create -f environment/environment.yml
conda activate amr_env
```

This creates the `amr_env` environment with all bioinformatics tools. Installation takes approximately 15–30 minutes depending on network speed.

### 3. Initialize databases

```bash
# Update AMRFinderPlus database
conda run -n amr_env amrfinder -u

# Initialize MOB-suite database
conda run -n amr_env mob_init
```

### 4. Verify installation

```bash
bash scripts/01_qc_trimming.sh --check-only
```

See `environment/INSTALL.md` for detailed platform-specific instructions and troubleshooting.

---

## Data Acquisition

### Raw Sequencing Reads

The raw Illumina paired-end reads for isolate QA5221 are deposited in the NCBI Sequence Read Archive:

- **SRA Accession:** `SRR39314025`
- **BioProject:** `PRJNA1481519`

Download using:

```bash
conda run -n amr_env fasterq-dump SRR39314025 --outdir data/raw_reads/ --split-files
gzip data/raw_reads/SRR39314025_1.fastq data/raw_reads/SRR39314025_2.fastq
# Rename to match pipeline expectations
mv data/raw_reads/SRR39314025_1.fastq.gz data/raw_reads/QA5221_R1.fastq.gz
mv data/raw_reads/SRR39314025_2.fastq.gz data/raw_reads/QA5221_R2.fastq.gz
```

### Reference Genome Cohort

The ST354 reference genome accessions are listed in `data/reference_accessions/st354_cohort_accessions.txt`. Download using:

```bash
conda run -n amr_env python3 scripts/download_genomes.py \
    --accessions data/reference_accessions/st354_cohort_accessions.txt \
    --output results/step3/reference_genomes/
```

### Demonstration Data & Output Artifacts

Demonstration output artifacts (ESM-2 embeddings, Foldseek alignments, MD trajectory logs) are provided in the `results/` and `logs/` directories to facilitate immediate pipeline testing and figure generation without requiring multi-day compute runs.

---

## Pipeline Overview

The analysis pipeline consists of 10 sequential steps:

```
Step 1 ──► Step 2 ──► Step 3 ──► Step 4 ──► Step 5
  QC         Assem.    Annot.     MGE        Candidates
  ~1h        ~3h       ~2h        ~1h        ~30min

Step 6 ──► Step 7 ──► Step 8 ──► Step 9 ──► Step 10
  Struct.    PLM        Scoring    MD          Docking
  ~4h(GPU)  ~3h(GPU)   ~30min     ~200h       ~2h
```

| Step | Phase | Key Tool | Input | Output | Runtime |
|---|---|---|---|---|---|
| 1 | QC & Trimming | FastQC, Cutadapt | Raw FASTQ | Trimmed FASTQ | ~1 h |
| 2 | Assembly | SPAdes, QUAST | Trimmed FASTQ | contigs.fasta | ~3 h |
| 3 | Annotation | Prokka, ABRicate, AMRFinderPlus | contigs.fasta | GFF, GBK, TSV | ~2 h |
| 3b | Pangenome | Panaroo, IQ-TREE | 32 GFF files | Pangenome matrix, tree | ~12 h |
| 4 | MGE | ISEScan, IntegronFinder, clinker | contigs.fasta | IS/integron maps | ~1 h |
| 5 | Candidates | Custom Python, BLASTp, Pfam | Prokka GFF + pangenome | candidates.faa | ~30 min |
| 6 | Structure | ESMFold / AlphaFold3, Foldseek | candidates.faa | PDB structures, alignments | ~4 h (GPU) |
| 7 | PLM / Docking | ESM-2, UMAP, DeepARG, AutoDock Vina | candidates.faa | Embeddings, docking poses | ~3 h (GPU) + ~2 h |
| 8 | Scoring | Custom Python | All outputs | Novelty score table | ~30 min |
| 9 | MD Simulation | OpenMM | PDB structures | DCD trajectories, logs | ~200 h GPU |
| 10 | MD Analysis | MDAnalysis, custom Python | DCD + topology | RMSD, RMSF, DCCM figures | ~4 h |

---

## Step-by-Step Execution

### Quick Start — Full Pipeline

```bash
conda activate amr_env
bash workflows/run_all.sh \
    --r1 data/raw_reads/QA5221_R1.fastq.gz \
    --r2 data/raw_reads/QA5221_R2.fastq.gz \
    --threads 16 \
    --output results/
```

### Individual Steps

#### Step 1: Quality Control and Trimming

```bash
bash scripts/01_qc_trimming.sh \
    --r1 data/raw_reads/QA5221_R1.fastq.gz \
    --r2 data/raw_reads/QA5221_R2.fastq.gz \
    --threads 8 \
    --output results/step1_qc/
```

**Outputs:**
- `results/step1_qc/trimmed_reads/trimmed_R1.fastq` — Trimmed forward reads
- `results/step1_qc/trimmed_reads/trimmed_R2.fastq` — Trimmed reverse reads
- `results/step1_qc/multiqc_report/multiqc_report.html` — Quality summary report
- `logs/step1_cutadapt.log` — Cutadapt trimming statistics

**Parameters:** `-q 30` quality cutoff; `-m 50` minimum read length.

---

#### Step 2: De Novo Assembly and Validation

```bash
bash scripts/02_assembly.sh \
    --r1 results/step1_qc/trimmed_reads/trimmed_R1.fastq \
    --r2 results/step1_qc/trimmed_reads/trimmed_R2.fastq \
    --threads 8 \
    --output results/step2_assembly/
```

**Outputs:**
- `results/step2_assembly/spades_output/contigs.fasta` — De novo assembly
- `results/step2_assembly/quast_report/report.html` — QUAST assembly statistics
- `results/step2_assembly/coverage_validation/coverage_report.mosdepth.summary.txt` — Per-contig coverage

**Assembly Quality Verification:**
Assembly contiguity (N50, L50, contig count) and read coverage depth are evaluated via QUAST and mosdepth summary tables, ensuring draft assemblies satisfy QC thresholds before proceeding to annotation.

---

#### Step 3: Genome Annotation and AMR Profiling

```bash
bash scripts/03_annotation.sh \
    --contigs results/step2_assembly/spades_output/contigs.fasta \
    --threads 4 \
    --output results/step3_annotation/
```

Includes:
- Prokka gene annotation
- ABRicate against ResFinder and VFDB
- AMRFinderPlus comprehensive screening
- MOB-suite plasmid reconstruction and typing
- MLST sequence typing

---

#### Step 3b: Pangenome and Phylogenetics

```bash
bash scripts/03b_pangenome.sh \
    --accessions data/reference_accessions/st354_cohort_accessions.txt \
    --focal-gff results/step3_annotation/prokka_out/QA5221.gff \
    --threads 16 \
    --output results/step3_pangenome/
```

**Key parameters:**
- Panaroo: `--clean-mode strict`, MAFFT alignment
- IQ-TREE: `-m GTR+F+I+G4 -bb 1000`

**Pangenome Partitioning:**
Panaroo clusters orthologous genes and reports presence/absence across four frequency partitions: Core (≥99%), Soft Core (95–99%), Shell (15–95%), and Cloud (<15%), alongside pangenome openness estimation via Heap's Law ($\alpha$ parameter).

---

#### Step 4: Mobile Genetic Element Detection

```bash
bash scripts/04_mge_detection.sh \
    --contigs results/step2_assembly/spades_output/contigs.fasta \
    --threads 8 \
    --output results/step4_mge/
```

**Generated Outputs:**
- Identified insertion sequences and transposon families (`results/step4_mge/isescan/`)
- Complete and CALIN integron arrays with associated *attC* cassette sites (`results/step4_mge/integron_finder/`)
- Multi-locus synteny alignment diagrams (`results/step4_mge/clinker/`)

---

#### Step 5: Novel Candidate Extraction

```bash
conda run -n amr_env python3 scripts/05_novel_candidates.py \
    --prokka-dir results/step3_annotation/prokka_out/ \
    --pangenome results/step3_pangenome/panaroo_out/gene_presence_absence.csv \
    --min-length 200 \
    --output results/step5_candidates/
```

**Candidate filtering criteria:**
1. Hypothetical proteins ≥200 aa in Prokka annotation
2. Private pangenomic singletons (absent from all 31 reference genomes)
3. BLASTp against UniProt Swiss-Prot (E-value < 1e-5) — retain no-hit sequences
4. EBI Pfam REST API scan — retain sequences with no domain signature
5. Non-low-complexity (DUST filter)

**Expected output:** Isolated candidate protein sequences in `data/sequences/candidates.faa` and metadata summary in `results/step5_candidates/prioritized_candidates.tsv`.

---

#### Step 6: Protein Structure Prediction (GPU Required)

> **Note:** Steps 6a and 7 require GPU resources. Upload `scripts/06a_esmfold_prediction.py` and `scripts/07_plm_embeddings.py` to a Kaggle notebook with a T4 GPU. Detailed instructions are in `docs/pipeline_overview.md`.

```bash
# ESMFold on Kaggle GPU (upload script to Kaggle notebook)
# Download resulting PDB files to: results/step6_structures/esmfold/

# Local Foldseek search after downloading PDBs
conda run -n amr_env python3 scripts/06b_foldseek_search.py \
    --pdb-dir results/step6_structures/esmfold/ \
    --databases pdb100,afdb50,afdb-swissprot \
    --output results/step6_structures/foldseek_results/

# TM-align local validation
conda run -n amr_env python3 scripts/06c_tmalign_validation.py \
    --query-pdb results/step6_structures/esmfold/ \
    --target-pdb results/step6_structures/target_structures/ \
    --output results/step6_structures/tmalign_results.tsv
```

**Structural Alignment Metrics:**
TM-align evaluates pairwise alignment between predicted 3D folds and structural homologs, reporting TM-score ($\ge 0.50$ indicates structural fold equivalence), root-mean-square deviation (RMSD, Å), and alignment length in `results/step6_structures/tmalign_results.tsv`.

---

#### Step 7: PLM Embeddings and Molecular Docking

```bash
# PLM embeddings (GPU — Kaggle)
# Script: scripts/07_plm_embeddings.py
# Upload to Kaggle, download: results/step7_plm/

# Local docking
conda run -n amr_env python3 scripts/10_docking.py \
    --receptor results/step6_structures/esmfold/candidate_model.pdb \
    --ligands data/ligands/ \
    --grid-center "2.964 2.776 2.588" \
    --output results/step7_docking/
```

**Docking and Free-Energy Scoring:**
AutoDock Vina calculates binding affinities (kcal/mol) across substrate panels and negative decoys. Downstream MM-GBSA calculates binding free energies ($\Delta G_\text{binding}$) incorporating molecular mechanics gas-phase energies and continuum solvation models to evaluate substrate selectivity gaps.

---

#### Step 8: Novelty Scoring

```bash
conda run -n amr_env python3 scripts/08_novelty_scoring.py \
    --candidates results/step5_candidates/prioritized_candidates.tsv \
    --foldseek results/step6_structures/foldseek_results/ \
    --plm results/step7_plm/ \
    --mge results/step4_mge/ \
    --coverage results/step2_assembly/coverage_validation/ \
    --output results/step8_scoring/
```

**16-point weighted scoring framework:**

| Criterion | Max Points |
|---|---|
| Pangenome singleton (private) | 3 |
| Structural novelty (Foldseek) | 3 |
| HGT GC-content evidence | 2 |
| PLM AMR proximity | 2 |
| Novel domain / No Pfam hit | 2 |
| Selection pressure proxy | 2 |
| Genomic island context | 1 |
| Read-coverage support | 1 |
| **Total** | **16** |

---

#### Step 9: Molecular Dynamics Simulations

> **Note:** Full MD simulations require 100+ ns production runs (~5–7 days per system on an NVIDIA RTX 3090 / A100 GPU). Representative trajectory logs and analysis outputs are available in `logs/`.

```bash
# System preparation
conda run -n amr_openmm python3 scripts/09a_md_setup.py \
    --pdb results/step6_structures/esmfold/candidate_model.pdb \
    --output results/step9_md/candidate_sim/

# Production MD
conda run -n amr_openmm python3 scripts/09b_md_production.py \
    --system results/step9_md/candidate_sim/solvated_system.pdb \
    --steps 64000000 \
    --output results/step9_md/candidate_sim/

# Analysis
conda run -n amr_openmm python3 scripts/09c_md_analysis.py \
    --topology results/step9_md/candidate_sim/solvated_system.pdb \
    --trajectory results/step9_md/candidate_sim/md_trajectory.dcd \
    --output results/step9_md/candidate_sim/analysis/
```

**MD simulation parameters:**
- Force field: AMBER14-all + TIP3P water
- Ensemble: NPT at 310 K, 1.0 atm
- Timestep: 2 fs; reporting every 1000 steps
- Integration: Langevin thermostat (1 ps⁻¹ friction), Monte Carlo barostat
- Non-bonded cutoff: 1.0 nm; PME long-range electrostatics
- Constraint: HBonds

---

#### Step 10: Figure Generation

```bash
conda run -n amr_env python3 scripts/generate_figures.py \
    --all \
    --output figures/
```

Or generate individual figures:

```bash
# Figure 1 (Pipeline schema)
python3 scripts/generate_figures.py --fig 1

# Figure 21 (MD RMSD/Rg panel)
python3 scripts/generate_figures.py --fig 21
```

---

## Cross-Taxa & Custom Isolate Quickstart

While calibrated on clinical *Escherichia coli* QA5221, the prioritization pipeline is designed to be transferable across bacterial taxa with open or accessory-rich genomes. A generic configuration template is provided at [`config/pipeline_config_template.yaml`](config/pipeline_config_template.yaml).

### Scenario A: Analyzing Another Strain of the Same Species (*E. coli*)

To run the discovery pipeline on another *E. coli* isolate (e.g., sequence type ST131 or ST410):

1. Place your paired-end FASTQ reads in `data/raw_reads/`:
   ```bash
   data/raw_reads/MY_STRAIN_R1.fastq.gz
   data/raw_reads/MY_STRAIN_R2.fastq.gz
   ```
2. Provide a list of NCBI GenBank accessions for your lineage peer cohort (30–50 assemblies) in `data/reference_accessions/my_cohort_accessions.txt`.
3. Execute the master workflow:
   ```bash
   bash workflows/run_all.sh \
       --r1 data/raw_reads/MY_STRAIN_R1.fastq.gz \
       --r2 data/raw_reads/MY_STRAIN_R2.fastq.gz \
       --strain MY_STRAIN \
       --cohort-accessions data/reference_accessions/my_cohort_accessions.txt \
       --threads 16
   ```

---

### Scenario B: Analyzing Other Enterobacteriaceae (*Salmonella*, *Klebsiella*)

The pangenomic singleton extraction, twilight-zone homology filtering (<20–25% identity), and structural fold matching operate identically. Only taxonomic database flags need to be adjusted:

```bash
# Example: Salmonella enterica clinical isolate
bash workflows/run_all.sh \
    --r1 data/raw_reads/salmonella_R1.fastq.gz \
    --r2 data/raw_reads/salmonella_R2.fastq.gz \
    --strain SALM_01 \
    --genus Salmonella \
    --species enterica \
    --cohort-accessions data/reference_accessions/salmonella_cohort.txt \
    --threads 16
```

---

### Scenario C: Adapting to Bacteria Outside Enterobacteriaceae (*Pseudomonas*, *Staphylococcus*)

The 3D structural fold prediction (ESMFold) and structural homology search (Foldseek/TM-align) are sequence-independent and universal across the tree of life. However, two host-specific parameters must be calibrated:

1. **Dynamic GC Baseline Calibration:**  
   In `config/pipeline_config_template.yaml`, anchor the core GC percentage to the host species genome rather than using *E. coli* default (50.8%):
   | Organism | Core GC Baseline | Taxonomic Group |
   |---|:---:|---|
   | *Escherichia coli* | 50.8% | Enterobacteriaceae (Gram-negative) |
   | *Salmonella enterica* | 52.2% | Enterobacteriaceae (Gram-negative) |
   | *Klebsiella pneumoniae* | 57.5% | Enterobacteriaceae (Gram-negative) |
   | *Pseudomonas aeruginosa* | 66.2% | Pseudomonadota (Gram-negative) |
   | *Acinetobacter baumannii* | 39.1% | Moraxellaceae (Gram-negative) |
   | *Staphylococcus aureus* | 32.8% | Bacillota (Gram-positive) |

2. **Membrane Biophysics Calibration (for MD Simulations):**  
   For membrane-associated proteins (e.g., hemolysins or autotransporters), customize the lipid force field in OpenMM:
   - **Gram-negatives (*Pseudomonas*, *Acinetobacter*):** Asymmetric lipopolysaccharide (LPS) / phosphatidylethanolamine (PE) outer-membrane bilayer.
   - **Gram-positives (*Staphylococcus*):** Symmetric phosphatidylglycerol (POPG) / cardiolipin cytoplasmic membrane.

---

### Hardware Deployment: Local GPU vs. Free Cloud Execution

| Resource Tier | Supported Pipeline Steps | Recommended Environment | Computational Requirements |
|---|---|---|---|
| **CPU Workstation (Standard)** | Steps 1–5, Step 8 | Local Linux Desktop / Server | 8–16 CPU cores, 16–32 GB RAM (runs via `environment.yml`) |
| **Local GPU Workstation** | Full Pipeline (Steps 1–8 end-to-end) | Local Linux + NVIDIA GPU | NVIDIA GPU ($\ge 8$\,GB VRAM, CUDA 11.8+); invoke via `--run-gpu-local` |
| **Free Cloud GPU (Colab / Kaggle)** | Steps 6–7 (ESMFold & ESM-2) | [Google Colab](https://colab.research.google.com/) or [Kaggle](https://www.kaggle.com/) | Free T4 GPU instance; run `scripts/06a_esmfold_prediction.py` and `scripts/07_plm_embeddings.py` |
| **High-Performance Cluster** | Steps 9–10 (Production MD simulations) | GPU Cluster / Cloud A100 | Multi-day production runs (optional, toggle with `--skip-md`) |

---

## Figure and Table Map

| Figure | Title | Generating Script | Data Source |
|---|---|---|---|
| Fig. 1 | Discovery pipeline schema | `generate_figures.py --fig 1` | Conceptual |
| Fig. 3c | Pangenome accumulation (Heap's Law) | `generate_figures.py --fig 3c` | `results/step3_pangenome/` |
| Fig. 4 | Core-genome ML phylogeny | `generate_figures.py --fig 4` | IQ-TREE treefile |
| Fig. 6 | AMR genetic context maps | `generate_figures.py --fig 6` | `results/step4_mge/` |
| Fig. 8 | GC vs GC3 codon bias scatter | `generate_figures.py --fig 8` | Prokka `.ffn` + pangenome |
| Fig. 9b | Candidate codon bias | `generate_figures.py --fig 9b` | `results/step5_candidates/` |
| Fig. 10b | Candidate structural fold alignment | `generate_figures.py --fig 10b` | TM-align + PDB |
| Fig. 12 | Candidate superfamily phylogeny | `generate_figures.py --fig 12` | IQ-TREE + MAFFT |
| Fig. 13 | Secondary candidate structural alignment | `generate_figures.py --fig 13` | TM-align + PDB |
| Fig. 14 | Membrane-associated candidate structural alignment | `generate_figures.py --fig 14` | TM-align + PDB |
| Fig. 16 | Autotransporter structural alignment | `generate_figures.py --fig 16` | TM-align + PDB |
| Fig. 17 | pLDDT confidence profiles | `generate_figures.py --fig 17` | ESMFold output |
| Fig. 20a | PLM UMAP projection | `generate_figures.py --fig 20a` | `results/step7_plm/` |
| Fig. 20b | PLM t-SNE projection | `generate_figures.py --fig 20b` | `results/step7_plm/` |
| Fig. 21 | Candidate MD RMSD + Rg trajectory analysis | `generate_figures.py --fig 21` | `logs/step7_md_*.csv` |
| Fig. 22 | Multi-protein MD RMSF fluctuation profile | `generate_figures.py --fig 22` | `logs/step7_md_*.csv` |

| Table | Title | Source |
|---|---|---|
| Table S1 | Assembly QC metrics | `results/step2_assembly/quast_report/` |
| Table S2 | ST354 cohort accessions | `data/reference_accessions/` |
| Table S6 | Codon bias statistics | `results/step5_candidates/advanced_stats_results.json` |
| Table S8 | Foldseek alignments | `results/step6_structures/foldseek_results/` |
| Table S11 | Pan-GWAS results | `results/step3_pangenome/pan_gwas_results.csv` |

---

## Supplementary Materials

All supplementary tables are provided in TSV format in the `supplementary/` directory.

The supplementary materials PDF is compiled from `docs/supplementary_materials.tex`.

---

## Computational Resources

| Analysis | Resources Used | Estimated Runtime |
|---|---|---|
| Step 1–5 (Genomics) | 16 CPU cores, 64 GB RAM | ~20 hours |
| Step 6 (ESMFold) | Kaggle T4 GPU (16 GB) | ~4 hours |
| Step 7 (PLM embeddings) | Kaggle T4 GPU (16 GB) | ~3 hours |
| Step 9 (Production MD, 100–127 ns per system) | NVIDIA RTX 3090 / A100, 24 GB VRAM | ~5–7 days per system |
| MD Analysis (Steps 10) | 8 CPU cores, 32 GB RAM | ~4 hours |
| **Total (excl. MD)** | — | **~32 hours** |
| **Total (incl. MD)** | — | **~17 days** |

---

## Reproducibility Notes

1. **Random seeds:** UMAP uses `random_state=42`, t-SNE uses `random_state=42`. These values are hardcoded in `scripts/07_plm_embeddings.py` and `config/pipeline_config.yaml`.

2. **Database versions:**
   - AMRFinderPlus database: 2026-05-15.1
   - UniProt Swiss-Prot: downloaded 2025-12 (local BLASTp)
   - EBI Pfam API: accessed 2025-11 (version 37.0)
   - Foldseek databases: afdb50, pdb100 (accessed 2025-12)

3. **ESMFold model:** `esm_if1_gvp4_t16_142M_UR50` (Meta ESM v1, Kaggle-cached)

4. **Panaroo pangenome:** `--clean-mode strict` with MAFFT alignment. Running in `--clean-mode relaxed` may produce slightly different cluster counts.

5. **IQ-TREE:** Ultrafast bootstraps (1000 replicates) with `-m GTR+F+I+G4`. Exact bootstrap values may differ across runs due to the stochastic nature of the algorithm; the topology is robust.

6. **MD trajectories:** Large binary DCD trajectory files (typically 6–10 GB per 100-ns trajectory) are not stored in this repository due to GitHub file size limits. They are archived at:
   - NCBI BioProject `PRJNA1481519` (SRA: `SRR39314025`, GenBank WGS: `JCACXV000000000`)
   - Zenodo Concept DOI: `10.5281/zenodo.21073429` (resolves to the latest archived release, including `v1.1.0` minor-revision validation outputs)

7. **IntegronFinder bug workaround:** The integron detection script includes a custom fix for an IntegronFinder database cross-contamination bug. See `docs/reproducibility_notes.md` for details.

8. **MOB-suite patches:** Three Pandas 3.0 compatibility patches were applied to the MOB-suite package. These patches are documented in `docs/reproducibility_notes.md` and are automatically applied by the setup script.

---

## Citation

If you use this pipeline or data in your research, please cite:

```bibtex
@article{benmoumou2026amr,
  title     = {Structure-guided prioritization of uncharacterized accessory virulence and resistance
               candidates in an open pangenome clinical {Escherichia coli} isolate},
  author    = {Benmoumou-Hosni, Sarra and Meklat, Atika and Haleche, Ikram},
  journal   = {Archives of Microbiology},
  year      = {2026},
  doi       = {10.5281/zenodo.21073429},
  url       = {https://github.com/hosniadilemp-a11y/AMR_Novel_Gene_Discovery}
}
```

Raw sequencing data is deposited at NCBI SRA under accession **SRR39314025** (BioProject **PRJNA1481519**).

---

## License

This repository is released under the [MIT License](LICENSE). See `LICENSE` for details.

---

## Contact

**Corresponding Author:** Sarra Benmoumou-Hosni  
**Email:** sarra_ben@outlook.fr  
**Affiliation:** Laboratoire de Biologie des Systèmes Microbiens, École Normale Supérieure de Kouba, 16000 Alger, Algeria
