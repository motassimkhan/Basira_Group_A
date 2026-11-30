# TCGA-STAD Cadherin & TP53 Genomic, Transcriptomic & Immune Microenvironment Analysis

[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![R 4.x](https://img.shields.io/badge/R-4.x-276DC3.svg)](https://cran.r-project.org/)
[![Git LFS](https://img.shields.io/badge/Git%20LFS-enabled-orange.svg)](https://git-lfs.github.com/)
[![Cohort](https://img.shields.io/badge/TCGA--STAD-Discovery%20Cohort-green.svg)](https://portal.gdc.cancer.gov/projects/TCGA-STAD)
[![Validation](https://img.shields.io/badge/GSE84437-Validation%20Cohort%201-teal.svg)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84437)
[![CPTAC-GC](https://img.shields.io/badge/CPTAC--GC-Validation%20Cohort%202-purple.svg)](https://cptac-data-portal.georgetown.edu/)

A comprehensive bioinformatic workflow investigating **cadherin-family gene dysregulation** and its co-occurrence with **TP53 mutations** in **Stomach Adenocarcinoma (STAD)**. This study stratifies gastric cancer patients into distinct genomic subgroups to uncover demographic, clinical, immune microenvironment, and functional distinctions across a discovery cohort (TCGA-STAD) and two independent validation cohorts (GEO GSE84437, CPTAC-GC).

---

## Table of Contents
- [Scientific Rationale & Background](#scientific-rationale--background)
- [Cadherin Gene Panel](#cadherin-gene-panel)
- [Patient Stratification (The Four Cohorts)](#patient-stratification-the-four-cohorts)
- [Demographic & Clinical Characteristics (Table 1)](#demographic--clinical-characteristics-table-1)
- [Datasets & Data Architecture](#datasets--data-architecture)
- [Repository Structure](#repository-structure)
- [Installation & Getting Started](#installation--getting-started)
- [Workflow & Reproduction Guide](#workflow--reproduction-guide)
- [References & Citations](#references--citations)

---

## Scientific Rationale & Background

Cadherins and protocadherins mediate calcium-dependent cell-cell adhesion, tissue morphogenesis, and epithelial-to-mesenchymal transition (EMT). Alterations in cadherin expression and structure are hallmark features of gastric cancer progression and diffuse-type histologies. Concurrently, *TP53* is the most frequently mutated tumor suppressor in stomach adenocarcinoma, governing DNA damage response, apoptosis, and genomic stability.

This project builds upon the bioinformatic survey published by **Wang et al. (2023)** (*J Gastrointest Oncol* 2023;14(5):2064-2082), which identified cadherin-family genes differentially expressed between STAD tumors and normal gastric tissue. We advance this inquiry by:
1. Mapping non-silent somatic mutations in the differentially expressed cadherin panel across primary TCGA-STAD tumor samples.
2. Intersecting cadherin alterations with *TP53* mutation status to establish four mutually exclusive patient cohorts.
3. Conducting rigorous clinical and demographic characterization (age, biological sex, AJCC pathologic tumor stage) across subgroups.
4. Profiling the tumor immune microenvironment using CYT scores, ESTIMATE, and MCPcounter across the four mutation groups.
5. Validating findings in two external independent cohorts: **GSE84437** ($n = 433$, microarray) and **CPTAC-GC** ($n = 149$, multi-omic).

---

## Cadherin Gene Panel

From the complete HGNC cadherin superfamily (125 genes spanning classical type I/II cadherins, protocadherins, desmosomal cadherins, and cadherin-related receptors), **Wang et al. (2023)** isolated **16 significantly differentially expressed genes** ($|\log_2 \text{FC}| > 1$, Benjamini-Hochberg adjusted $p < 0.05$):

| Gene Symbol | Full Name / Subfamily | Expression in STAD |
|:------------|:----------------------|:-------------------|
| **CDH1** | E-cadherin (Classical Type I) | Upregulated in TCGA-STAD pool |
| **CDH2** | N-cadherin (Classical Type I) | Downregulated in STAD |
| **CDH3** | P-cadherin (Classical Type I) | Upregulated in STAD |
| **CDH11** | OB-cadherin (Classical Type II) | Upregulated in STAD |
| **CDH13** | T-cadherin (Truncated cadherin) | Upregulated in STAD |
| **CDH17** | LI-cadherin (Liver-intestine cadherin) | Upregulated in STAD |
| **CDHR2** | Cadherin-related family member 2 | Upregulated in STAD |
| **CDHR5** | Cadherin-related family member 5 | Upregulated in STAD |
| **CLSTN1** | Calsyntenin 1 | Upregulated in STAD |
| **DSC2** | Desmocollin 2 (Desmosomal) | Upregulated in STAD |
| **DSG2** | Desmoglein 2 (Desmosomal) | Upregulated in STAD |
| **FAT1** | FAT atypical cadherin 1 | Upregulated in STAD |
| **PCDH1** | Protocadherin 1 (Non-clustered) | Upregulated in STAD |
| **PCDH17** | Protocadherin 17 (Non-clustered) | Upregulated in STAD |
| **PCDH18** | Protocadherin 18 (Non-clustered) | Upregulated in STAD |
| **PCDHGA10** | Protocadherin gamma subfamily A, 10 | Upregulated in STAD |

> [!NOTE]
> Additional candidate extensions such as `FAT4`, `CDH6`, and `CDH10` were also computationally screened to assess their cohort migration impact on wild-type vs. mutated strata.

---

## Patient Stratification (The Four Cohorts)

Mutation calling considers **non-silent coding somatic variants** from masked TCGA-STAD Whole Exome Sequencing (WXS) MAF files:
- Missense Mutation
- Nonsense Mutation
- Frame Shift Deletion / Insertion
- In Frame Deletion / Insertion
- Splice Site
- Translation Start Site / Nonstop Mutation

Primary solid tumors (Sample barcode `01A`) are classified into four mutually exclusive groups:

```mermaid
flowchart TD
    All["TCGA-STAD Primary Tumor Cohort"] --> TP53_Status{"TP53 Altered?"}
    
    TP53_Status -- Yes --> Cad_Check1{"Cadherin Panel Altered?"}
    Cad_Check1 -- Yes --> CoMut["Co-mutated (TP53 + Cadherin)"]
    Cad_Check1 -- No --> TP53Only["TP53 Only"]
    
    TP53_Status -- No --> Cad_Check2{"Cadherin Panel Altered?"}
    Cad_Check2 -- Yes --> CadOnly["Cadherin Only"]
    Cad_Check2 -- No --> WT["Wild-type (Neither)"]
```

The same four-group stratification is applied independently to each validation cohort using their respective mutation data sources.

---

## Demographic & Clinical Characteristics (Table 1)

For patients with matched mutation profiling, RNA-seq quantification, and GDC clinical records ($n = 401$):

| Characteristic | Overall ($n=401$) | Co-mutated ($n=76$) | TP53 only ($n=107$) | Cadherin only ($n=88$) | Wild-type ($n=130$) | $p$-value |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| **Age, median (IQR)** | 67.5 (58.0–73.0) | 66.0 (58.5–72.0) | 69.0 (59.2–74.0) | 69.5 (60.0–73.2) | 65.0 (57.0–71.5) | $p = 0.052$ (Kruskal-Wallis) |
| *Age missing, n* | 5 | 1 | 1 | 0 | 3 | — |
| **Sex: Female, n (%)** | 142 (35.4%) | 20 (26.3%) | 41 (38.3%) | 38 (43.2%) | 43 (33.1%) | $p = 0.124$ ($\chi^2$) |
| **Sex: Male, n (%)** | 259 (64.6%) | 56 (73.7%) | 66 (61.7%) | 50 (56.8%) | 87 (66.9%) | |
| *Sex missing, n* | 0 | 0 | 0 | 0 | 0 | — |
| **AJCC Stage: I, n (%)** | 50 (12.5%) | 12 (15.8%) | 12 (11.2%) | 11 (12.5%) | 15 (11.5%) | $p = 0.941$ ($\chi^2$) |
| **AJCC Stage: II, n (%)** | 101 (25.2%) | 18 (23.7%) | 30 (28.0%) | 24 (27.3%) | 29 (22.3%) | |
| **AJCC Stage: III, n (%)** | 142 (35.4%) | 27 (35.5%) | 35 (32.7%) | 32 (36.4%) | 48 (36.9%) | |
| **AJCC Stage: IV, n (%)** | 31 (7.7%) | 3 (3.9%) | 9 (8.4%) | 7 (8.0%) | 12 (9.2%) | |
| *Stage missing, n* | 77 | 16 | 21 | 14 | 26 | — |

*Exported artifact available at [`scripts/table1_cohort_demographics.csv`](scripts/table1_cohort_demographics.csv).*

---

## Datasets & Data Architecture

### 1. TCGA-STAD Discovery Cohort
- **Mutation Calls (WXS)**: 434 ensemble masked Mutation Annotation Format files (`.maf.gz`) under `mutation/maf_files/`.
- **Transcriptome Profiling**: RNA-seq gene expression quantification (`data_rna/gdc_sample_sheet.2026-10-11.tsv`, 412 primary tumor files).
- **Clinical & Biospecimen Data**: Standardized GDC metadata tables (`clinical.tsv`, `sample.tsv`, `aliquot.tsv`, `exposure.tsv`, `family_history.tsv`, `follow_up.tsv`, `pathology_detail.tsv`, `portion.tsv`, `slide.tsv`).

### 2. External Validation Cohort 1 — GSE84437
- **Source**: NCBI Gene Expression Omnibus ([GSE84437](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84437))
- **Platform**: Illumina HumanHT-12 V3.0 Expression BeadChip (GPL6947)
- **Data**: Raw intensity files (`GSE84437_RAW.tar` and 484 beadchip `.idat.gz` files) tracked via **Git LFS**.

### 3. External Validation Cohort 2 — CPTAC Gastric Cancer (CPTAC-GC)
- **Source**: [Clinical Proteomic Tumor Analysis Consortium](https://cptac-data-portal.georgetown.edu/) — Gastric Cancer study
- **Patients**: $n = 149$ primary gastric tumors with matched multi-omic profiling
- **Data** (stored under `validation_data/CPTAC-GC/`):
  | File | Description |
  |:-----|:------------|
  | `GC_WES_gene-level-somatic-mutation-binary.cbt.txt` | Gene-level binary somatic mutation matrix (WES) |
  | `GC_RNAseq_gene_rsem_rm_circRNA_UQ_log2(x+1)_Tumor.cct.txt` | RNA-seq log₂(x+1) upper-quartile normalized expression |
  | `GC_TMT_proteomics_ratio_gene_MD_GencodeV42_Tumor.cct.txt` | TMT proteomics ratio (gene-level, GENCODE v42) |
  | `GC_Broad_WGS_CNV_by_gene.cct.txt` | Whole-genome sequencing copy-number variation by gene |
  | `GC_Jan2025_clinical_data.tsi.txt` | Clinical metadata (survival, demographics) |
  | `GC_metatable.tsi.txt` | Sample-level metadata |

---

## Repository Structure

```text
Basira_Group_A/
├── .gitattributes                          # Git LFS tracking rules (*.tar, *.idat.gz, *.bgx.gz, *.exe)
├── .gitignore                              # Environment and local cache rules
├── README.md                               # Project documentation
├── requirements.txt                        # Python dependencies
│
├── assets/
│   └── gene_list_table.jpeg                # Wang et al. 2023 cadherin DE gene reference table
│
├── data_rna/
│   ├── clinical.cart.2026-10-06.tar.gz     # TCGA-STAD clinical data cart
│   ├── gdc_sample_sheet.2026-10-11.tsv     # GDC RNA-seq sample sheet (412 tumor samples)
│   └── metadata.cart.2026-10-11.json       # RNA-seq download metadata
│
├── mutation/
│   ├── biospecimen.cart.2026-10-11.tar.gz   # Biospecimen cart archive
│   ├── clinical.cart.2026-10-11.tar.gz      # Clinical cart archive
│   ├── clinical.tsv                         # Clean clinical metadata table
│   ├── sample.tsv                           # GDC sample metadata
│   ├── aliquot.tsv                          # Aliquot-level metadata
│   ├── analyte.tsv                          # Analyte-level metadata
│   ├── exposure.tsv                         # Exposure (smoking, alcohol) metadata
│   ├── family_history.tsv                   # Family history records
│   ├── follow_up.tsv                        # Follow-up visit data
│   ├── pathology_detail.tsv                 # Detailed pathology annotations
│   ├── portion.tsv                          # Portion-level metadata
│   ├── slide.tsv                            # Slide-level metadata
│   ├── patient_table.csv                    # Patient-level summary table
│   ├── gdc_manifest.2026-10-11.113021.txt   # Manifest for 434 MAF downloads
│   ├── gdc_sample_sheet.2026-10-11.tsv      # GDC mutation sample sheet
│   ├── metadata.cart.2026-10-11.json        # Mutation download metadata
│   ├── gdc-client.exe                       # NCI GDC Data Transfer tool (Git LFS)
│   └── maf_files/                           # 434 masked MAF files (recursively organized)
│
├── scripts/
│   ├── GeneAnalysis.ipynb                   # Step 1: Primary Cadherin + TP53 somatic mutation analysis
│   ├── CohortDemographics.ipynb             # Step 2: Table 1 generation & clinical statistical testing
│   ├── TCGA_STAD_mutation_alalysis.ipynb     # Step 3: Superfamily sensitivity analysis (FAT4, CDH6, CDH10)
│   ├── TCGA_STAD_statistical_alalysis (2).ipynb  # Step 4: TCGA-STAD immune microenvironment scoring
│   ├── validation_notebook.ipynb            # Step 5: CPTAC-GC independent validation analysis
│   ├── cptac_scores.R                       # R script for ESTIMATE + MCPcounter immune scoring
│   └── table1_cohort_demographics.csv       # Publication-ready Table 1 export
│
└── validation_data/
    └── CPTAC-GC/
        ├── GC_WES_gene-level-somatic-mutation-binary.cbt.txt    # Binary mutation matrix
        ├── GC_RNAseq_gene_rsem_rm_circRNA_UQ_log2(x+1)_Tumor.cct.txt  # RNA-seq expression
        ├── GC_TMT_proteomics_ratio_gene_MD_GencodeV42_Tumor.cct.txt    # TMT proteomics
        ├── GC_Broad_WGS_CNV_by_gene.cct.txt                    # WGS copy-number variation
        ├── GC_Jan2025_clinical_data.tsi.txt                     # Clinical data
        ├── GC_metatable.tsi.txt                                 # Sample metadata
        ├── CPTAC_groups.csv                                     # 4-group mutation labels
        ├── CPTAC_log2_genes.tsv                                 # Processed expression matrix
        ├── GSE84437_RAW.tar                                     # Raw GEO GSE84437 archive (Git LFS)
        └── CPTAC_Processed/                                     # Analysis outputs
            ├── CPTAC_analysis_table.csv         # Combined analysis table
            ├── CPTAC_table1.csv                 # CPTAC validation Table 1
            ├── CPTAC_Immune_Scores.csv          # Merged immune scores
            ├── CPTAC_ESTIMATE.csv               # ESTIMATE immune & stromal scores
            ├── CPTAC_MCPcounter_all.csv          # MCPcounter cell-type estimates
            ├── CPTAC_kruskal.csv                # Kruskal-Wallis test results
            ├── CPTAC_interaction_models.csv      # Interaction model results
            ├── CPTAC_posthoc.csv                # Post-hoc pairwise comparisons
            ├── CPTAC_Figure1_combined.png        # Combined immune score figure
            ├── CPTAC_CYT_log_Final.png          # CYT score box plots
            ├── CPTAC_CD8_Score_Final.png         # CD8 T-cell score box plots
            ├── CPTAC_ESTIMATE_Immune_Score_Final.png  # ESTIMATE immune score box plots
            ├── ESTIMATE_Filtered.gct            # ESTIMATE filtered gene set
            └── ESTIMATE_Results.gct             # ESTIMATE raw output
```

---

## Installation & Getting Started

### 1. Prerequisites
- **Git** with **Git Large File Storage (LFS)** installed:
  ```bash
  git lfs install
  ```
- **Python 3.10+** (Python 3.12 recommended)
- **R 4.x** (required for immune microenvironment scoring in Steps 4–5)

### 2. Clone the Repository
Clone the repository and pull the LFS binary pointers:
```bash
git clone https://github.com/motassimkhan/Basira_Group_A.git
cd Basira_Group_A
git lfs pull
```

### 3. Set Up Python Virtual Environment
```bash
# Create and activate virtual environment
python -m venv .venv

# Windows PowerShell:
.venv\Scripts\Activate.ps1

# Linux / macOS:
source .venv/bin/activate

# Install required packages:
pip install -r requirements.txt
```

### 4. Install R Packages
The immune scoring pipeline uses the R packages **ESTIMATE** and **MCPcounter**. Install them from an R console:
```R
# Install BiocManager if not already available
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install ESTIMATE
BiocManager::install("estimate")

# Install MCPcounter from GitHub
if (!requireNamespace("devtools", quietly = TRUE))
    install.packages("devtools")
devtools::install_github("ebecht/MCPcounter", ref = "master",
                         subdir = "Source")
```

> [!TIP]
> If you encounter library path issues on Windows, the notebooks automatically prepend `~/R_libs` to `.libPaths()`. Create that directory and install packages there if needed:
> ```R
> dir.create(file.path(path.expand("~"), "R_libs"), recursive = TRUE)
> .libPaths(c(file.path(path.expand("~"), "R_libs"), .libPaths()))
> ```

---

## Workflow & Reproduction Guide

### Step 1: Somatic Mutation & Cohort Grouping
Open and execute [`scripts/GeneAnalysis.ipynb`](scripts/GeneAnalysis.ipynb):
- Scans all 434 masked MAF files.
- Extracts unique primary tumor patient IDs ($n = 431$).
- Filters for non-silent mutations across the 16 cadherin genes and *TP53*.
- Identifies patient co-mutation breakdown and prevalence.
- Cross-references mutation calls against RNA-seq sample sheet `Case ID`s.

### Step 2: Cohort Demographics (Table 1)
Open and execute [`scripts/CohortDemographics.ipynb`](scripts/CohortDemographics.ipynb):
- Merges clinical diagnoses and demographic variables (`age_at_index`, `sex_at_birth`, `ajcc_pathologic_stage`).
- Subsets the overlapping cohort of 401 matched patients.
- Runs non-parametric Kruskal-Wallis rank-sum tests and Pearson Chi-Square contingency tests.
- Re-generates [`scripts/table1_cohort_demographics.csv`](scripts/table1_cohort_demographics.csv).

### Step 3: Superfamily Sensitivity Analysis
Run [`scripts/TCGA_STAD_mutation_alalysis.ipynb`](scripts/TCGA_STAD_mutation_alalysis.ipynb):
- Evaluates candidate alterations in extended cadherin family members (`FAT4`, `CDH6`, `CDH10`).
- Generates comparative sensitivity outputs (`TCGA_STAD_FAT4_Comparison.csv`).

### Step 4: TCGA-STAD Immune Microenvironment Analysis
Run [`scripts/TCGA_STAD_statistical_alalysis (2).ipynb`](<scripts/TCGA_STAD_statistical_alalysis (2).ipynb>):
- Computes **Cytolytic Activity (CYT)** scores from GZMA and PRF1 expression.
- Runs the R-based immune scoring pipeline ([`scripts/cptac_scores.R`](scripts/cptac_scores.R)) to generate **ESTIMATE** immune/stromal scores and **MCPcounter** cell-type deconvolution estimates.
- Merges all immune metrics with clinical and mutation-group data.
- Performs Kruskal-Wallis tests and post-hoc pairwise comparisons across the four mutation groups.
- Fits interaction models (TP53 × Cadherin) for each immune metric.
- Produces publication-ready box-plot figures.

### Step 5: CPTAC-GC Independent Validation
Run [`scripts/validation_notebook.ipynb`](scripts/validation_notebook.ipynb):
- Applies the same four-group stratification to the **CPTAC Gastric Cancer** cohort ($n = 149$) using its gene-level binary mutation matrix.
- Loads CPTAC RNA-seq expression data and computes CYT, ESTIMATE, and MCPcounter scores.
- Replicates the statistical pipeline (Kruskal-Wallis, interaction models, post-hoc tests).
- Generates a combined validation figure and exports results to `validation_data/CPTAC-GC/CPTAC_Processed/`.

> [!IMPORTANT]
> Steps 4 and 5 require a working R installation with the ESTIMATE and MCPcounter packages (see [Installation Step 4](#4-install-r-packages)).

---

## References & Citations

1. **Wang H, Mazzocca A, Gao P.** (2023). *Cadherin dysregulation in gastric cancer: insights into gene expression, pathways, and prognosis.* **Journal of Gastrointestinal Oncology**, 14(5), 2064–2082. [doi:10.21037/jgo-23-455](https://doi.org/10.21037/jgo-23-455).
2. **The Cancer Genome Atlas Research Network.** (2014). *Comprehensive molecular characterization of gastric adenocarcinoma.* **Nature**, 513(7517), 202–209. [doi:10.1038/nature13480](https://doi.org/10.1038/nature13480).
3. **Yoon SJ, et al.** (2020). *Comprehensive analysis of gastric cancer gene expression cohorts.* NCBI Gene Expression Omnibus **GSE84437**.
4. **Clinical Proteomic Tumor Analysis Consortium (CPTAC).** *Gastric cancer proteogenomic study.* [CPTAC Data Portal](https://cptac-data-portal.georgetown.edu/).
5. **Yoshihara K, et al.** (2013). *Inferring tumour purity and stromal and immune cell admixture from expression data.* **Nature Communications**, 4, 2612. [doi:10.1038/ncomms3612](https://doi.org/10.1038/ncomms3612). *(ESTIMATE method)*
6. **Becht E, et al.** (2016). *Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression.* **Genome Biology**, 17, 218. [doi:10.1186/s13059-016-1070-5](https://doi.org/10.1186/s13059-016-1070-5). *(MCPcounter method)*
