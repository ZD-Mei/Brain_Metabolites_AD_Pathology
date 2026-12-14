# Brain_Metabolites_AD_Pathology

Analysis code for the study:

> **Targeted metabolomics identifies brain metabolites associated with Alzheimer's disease neuropathology.**

Contact: Zhendong Mei (zmei1@bwh.harvard.edu)

---

## Contents

- [Overview](#overview)
- [1. System requirements](#1-system-requirements)
- [2. Installation guide](#2-installation-guide)
- [3. Demo](#3-demo)
- [4. Instructions for use](#4-instructions-for-use)
- [5. Reproduction of the manuscript results](#5-reproduction-of-the-manuscript-results)
- [Data availability](#data-availability)
- [License](#license)

---

## Overview

| Folder | Analysis | Main methods / tools |
|---|---|---|
| `Association/` | Associations of 177 targeted brain metabolites with amyloid load, tangle density and the rate of cognitive decline | Linear regression; Benjamini–Hochberg FDR |
| `Regenie/` | Genome-wide association study of brain metabolite levels (mQTL mapping) | REGENIE step 1 and step 2, submitted on a SLURM cluster |
| `MR/` | One-sample Mendelian randomization in both directions: AD pathology → metabolites (`mr_ad2mets_1sample.R`) and metabolites → AD pathology and cognitive decline (`mr_mets2ad_1sample.R`) | Two-stage least squares (`AER::ivreg`) with weak-instrument F statistics |
| `Mediation/` | Mediation among brain metabolites, AD pathology and cognitive decline | Regression-based causal mediation (`CMAverse::cmest`) |
| `coloc/` | Colocalization of brain metabolite mQTLs with cell-type-specific eQTLs | `coloc::coloc.abf` |
| `visualization/` | Main and supplementary figures and tables, plus secondary analyses (APOE ε4 interaction, serum metabolites, external validation, single-nucleus RNA-seq) | ggplot2, pheatmap, ComplexHeatmap, ComplexUpset |
| `demo/` | Simulated demo dataset, demo script and expected output | See [Demo](#3-demo) |

---

## 1. System requirements

### 1.1 Software dependencies

**R** (≥ 4.4). Developed with R 4.5.2.

R packages, with the versions used in the analyses:

| Package | Version | Source | Used in |
|---|---|---|---|
| tidyverse | 2.0.0 | CRAN | all |
| data.table | 1.18.4 | CRAN | all |
| openxlsx | 4.2.8.1 | CRAN | all |
| AER | 1.2.16 | CRAN | MR |
| nnet | 7.3.20 | CRAN | MR |
| missRanger | 2.6.1 | CRAN | MR, visualization |
| CMAverse | 0.1.0 | GitHub (`BS1125/CMAverse`) | Mediation |
| coloc | 5.2.3 | CRAN | coloc |
| TwoSampleMR | 0.7.9 | GitHub (`MRCIEU/TwoSampleMR`) | MR |
| ieugwasr | 1.1.0 | GitHub (`MRCIEU/ieugwasr`) | MR |
| biomaRt | 2.66.2 | Bioconductor | MR |
| ComplexHeatmap | 2.26.1 | Bioconductor | visualization |
| circlize | 0.4.17 | CRAN | visualization |
| pheatmap | 1.0.13 | CRAN | association, visualization |
| ComplexUpset | 1.3.3 | CRAN | association, visualization |
| eulerr | 7.0.4 | CRAN | visualization |
| qqman | 0.1.9 | CRAN | visualization |
| glmnet | 4.1.10 | CRAN | visualization |
| ppcor | 1.1 | CRAN | visualization |
| vegan | 2.7.2 | CRAN | visualization |
| table1 | 1.5.1 | CRAN | visualization (Table S1) |
| sjmisc, broom, glue, gtools, reshape2 | 2.8.11, 1.0.13, 1.8.1, 3.9.5, 1.4.5 | CRAN | utilities |
| ggsci, ggrepel, paletteer, RColorBrewer, scales, gridExtra | 4.2.0, 0.9.6, 1.7.0, 1.1.3, 1.4.0, 2.3.1 | CRAN | plotting |

**Other software**
- REGENIE v4.1.2 (GWAS; https://rgcgithub.github.io/regenie/)
- PLINK2 v2.00a3.6 (extraction of instrument genotypes with `--recode A`)
- Python v3.9.25 (standard library only; used to submit REGENIE jobs)
- SLURM workload manager (only for `Regenie/run_regenie_step2.py`)

### 1.2 Operating systems and versions tested

| Component | Operating system | Software version |
|---|---|---|
| Demo (`demo/`) | macOS Golden Gate 27.0.1 | R 4.6.2; CMAverse 0.1.0, coloc 5.2.3, AER 1.2-17, data.table 1.18.6.1, dplyr 1.2.1 |
| Main analyses | Rocky Linux 9.8 (Blue Onyx) x86_64-pc-linux-gnu | R 4.5.2 |
| GWAS | Red Hat Enterprise Linux 9 cluster, SLURM | REGENIE v4.1.2 |

### 1.3 Hardware

- **Demo and all R analyses:** a standard desktop or laptop computer (≥ 8 GB RAM). No non-standard hardware is required.
- **GWAS (REGENIE):** run on a high-performance computing cluster. Each step 2 job used 8 CPU cores and up to 500 GB RAM, with a 12-hour limit (see `Regenie/run_regenie_step2.py`). This is needed only to rerun the genome-wide analyses, not for the demo.

---

## 2. Installation guide

### 2.1 Instructions

1. Clone the repository:
   ```bash
   git clone https://github.com/ZD-Mei/Brain_Metabolites_AD_Pathology.git
   cd Brain_Metabolites_AD_Pathology
   ```
2. Install the R packages needed for the demo:
   ```r
   install.packages(c("tidyverse", "data.table", "openxlsx", "AER", "coloc", "remotes"))
   remotes::install_github("BS1125/CMAverse")
   ```
3. (Optional) Install the additional packages needed for the full analyses and figures:
   ```r
   install.packages(c("BiocManager", "missRanger", "nnet", "sjmisc", "pheatmap",
                      "ComplexUpset", "circlize", "eulerr", "qqman", "glmnet",
                      "ppcor", "vegan", "table1", "broom", "glue", "gtools",
                      "reshape2", "ggsci", "ggrepel", "paletteer",
                      "RColorBrewer", "scales", "gridExtra"))
   BiocManager::install(c("biomaRt", "ComplexHeatmap"))
   remotes::install_github(c("MRCIEU/TwoSampleMR", "MRCIEU/ieugwasr"))
   ```
4. (Optional, GWAS only) Install REGENIE following https://rgcgithub.github.io/regenie/install/ (e.g. `conda install -c bioconda regenie`).

No compilation of the code in this repository is required; all scripts are run directly with `Rscript`, `bash` or `python`.

### 2.2 Typical install time

On a normal desktop computer with R already installed:
- demo packages (step 2): about 5–10 minutes
- all packages (steps 2–3): about 15–30 minutes, mostly compiling packages from source

---

## 3. Demo

Individual-level ROSMAP data cannot be redistributed (see [Data availability](#data-availability)). The demo therefore uses a **simulated dataset** with the same object names, variable names and file formats as the study data. All values are random draws generated with a fixed seed; **no values are derived from real participants.** Effects were built into the simulation so that each analysis returns detectable signals.

### 3.1 Demo files

| File | Content |
|---|---|
| `demo/simulate_demo_data.R` | Script that generates all demo input files |
| `demo/data/dat_combine_all.RData` | `dat_all` (600 simulated participants), `dat_brain` (500 with brain metabolomics), `brain_targeted_list` and `brain_targeted_info` (177 simulated metabolites) |
| `demo/lists/ad_path_mets_list.txt` | Metabolites carried forward to MR |
| `demo/gwas/ad_sig_snps.raw`, `mets_sig_snps.raw` | Instrument SNP dosages (PLINK `--recode A` format) |
| `demo/gwas/pc_meta_data.txt` | Genetic principal components and genotyping batch |
| `demo/gwas/mets_clumped_instruments.csv` | Clumped mQTL instruments |
| `demo/for_coloc/` | mQTL and cell-type eQTL summary statistics for one simulated region |
| `demo/run_demo.R` | Runs the analyses on the demo data |
| `demo/expected_output/` | Expected results |

### 3.2 Instructions to run on data

From the repository root:

```bash
Rscript demo/simulate_demo_data.R   # optional: regenerate the demo input files
Rscript demo/run_demo.R             # run the analyses; results go to demo/results/
```

`run_demo.R` uses the same models, covariates and functions as the analysis scripts:

| Step | Corresponding script | Analysis |
|---|---|---|
| 1 | `Association/brain_mets_AD.R` | Metabolite–outcome linear regression with BH-FDR |
| 2 | `MR/mr_ad2mets_1sample.R` | One-sample MR, amyloid/tangles → metabolites |
| 3 | `MR/mr_mets2ad_1sample.R` | One-sample MR, metabolites → amyloid, tangles, cognitive decline |
| 4 | `Mediation/mediation_framework_sample_code.R` | CMAverse mediation (6 exposure–mediator–outcome combinations) |
| 5 | `coloc/coloc_sample_code.R` | mQTL–eQTL colocalization |

The original scripts can also be run on the demo data directly by replacing `setwd("workpath")` with the path to `demo/`. For example, `Association/brain_mets_AD.R` runs unchanged on `demo/data/dat_combine_all.RData`.

### 3.3 Expected output

The files written to `demo/results/` should match those in `demo/expected_output/`:

| File | Expected content |
|---|---|
| `1_association_brain_mets_outcome.csv` | 531 rows (177 metabolites × 3 outcomes) with Beta, SE, P and FDR; FDR < 0.05 for 6 metabolites (amyloid), 5 (tangles) and 7 (cognitive decline) |
| `2_mr_ad_to_mets_1sample.csv` | 20 rows (10 metabolites × 2 exposures) with 2SLS estimates and first-stage F statistics |
| `3_mr_mets_to_ad_1sample.csv` | 9 rows (3 metabolites × 3 outcomes); brain1_com6 → amyloid: Beta = 0.34, SE = 0.12, P = 0.0045, F ≈ 25 |
| `4_mediation_brain1_com2.csv` | Total, direct and indirect effects and proportion mediated for 6 combinations |
| `5_coloc_mqtl_eqtl.csv` | Microglia_GENEA: PP.H4 = 0.999 (shared causal variant); Astrocyte_GENEB: PP.H3 = 0.999 (distinct variants); Neuron_GENEC: PP.H1 = 0.93 (no eQTL signal) |

The script also prints a summary of each step to the console.

### 3.4 Expected run time

- `simulate_demo_data.R`: under 5 seconds
- `run_demo.R`: under 10 seconds on a normal desktop computer

### 3.5 GWAS demo (optional)

The REGENIE scripts can be tested with the example data distributed with REGENIE (https://github.com/rgcgithub/regenie/tree/master/example: `example.bed/.bim/.fam`, `phenotype.txt`, `covariates.txt`). Replace the input file names in `Regenie/regenie_step1.sh` and `Regenie/run_regenie_step2.py`; for a local run, remove the `sbatch` wrapper and call `regenie` directly. This takes a few minutes on a desktop computer.

---

## 4. Instructions for use

To run the analyses on your own data:

1. **Prepare the input data.** Use `demo/data/dat_combine_all.RData` as a template:
   - a participant-level data frame (`dat_all`) with an ID (`projid`), covariates (`age_death`, `msex`, `educ`, `pmi`), outcomes (`amylsqrt`, `tangsqrt`, `cogng_demog_slope`) and one column per metabolite (`brain1_com1`, …);
   - `brain_targeted_list`: a character vector of metabolite column names;
   - `brain_targeted_info`: a metabolite annotation table with columns `com_id`, `Compounds`, `Class` and `HMDB_main`.
2. **Genetic data.** Use REGENIE for the GWAS (`Regenie/`), then extract instrument dosages with PLINK `--recode A` and provide the genetic PCs and batch variables, in the formats shown in `demo/gwas/`.
3. **Set paths.** In each script, replace `setwd("workpath")` with your working directory and update any absolute paths (e.g. the PC file in `MR/`).
4. **Run the scripts in this order:**
   `Association/` → `Regenie/` → `MR/` → `Mediation/` → `coloc/` → `visualization/`.
   `Mediation/` and `coloc/` process one metabolite (or metabolite–locus pair) per run. Set `com_id` / `met_snp` at the top of the script, or loop over the list of metabolites.

---

## 5. Reproduction of the manuscript results

With approved access to the ROSMAP data, run the scripts in the order given in [Instructions for use](#4-instructions-for-use). Figures and supplementary tables are produced by the scripts in `visualization/`:

| Script | Output |
|---|---|
| `Table_S1.R` | Supplementary Table 1 (participant characteristics) |
| `Fig2AB` | Figure 2A–B (volcano plots: metabolites vs. AD pathology) |
| `Fig2CD.R` | Figure 2C–D (UpSet plot and heatmap of significant metabolites; external validation) |
| `Fig3A.R`, `Fig3BC.R` | Figure 3 (APOE ε4 interaction and stratifified analyses) |
| `Fig4A.R` | Figure 4A (mQTL–eQTL colocalization heatmap) |
| `Fig4CEG.R` | Figure 4C, E, G (single-nucleus RNA-seq analyses) |
| `Fig5.R` | Figure 5 (bidirectional one-sample MR) |
| `Fig6A.R` – `Fig6D.R`, `Fig6CE.R` | Figure 6 (brain vs. serum metabolites; serum metabolites adn AD pathology) |
| `Fig_S2S9.R` | Supplementary Figures 2 and 9 (metabolite correlation heatmaps) |
| `FigS3BC.R` | Supplementary Figure 3B–C (external validation) |
| `FigS4-6` | Supplementary Figures 4–6 (carbon number and double bonds of lipid species) |
| `Fig_S7A.R` | Supplementary Figure 7A (Manhattan plot of metabolite GWAS) |
| `Fig_S8.R` | Supplementary Figure 8 (brain vs. serum association comparison) |

External validation datasets (`External_validation/validation_dataset/`) are from published studies and are not redistributed here; see the manuscript for their sources.

---

## Data availability

Individual-level clinical, demographic, and neuropathological data from ROSMAP are available to qualified researchers upon request through the Rush Alzheimer's Disease Center (RADC) Research Resource Sharing Hub (https://www.radc.rush.edu/), subject to approval and applicable data use agreements. ROSMAP multi-omics data, including metabolomic, genomic, and single-nucleus RNA sequencing data, are available through the AD Knowledge Portal (https://adknowledgeportal.synapse.org/), subject to the relevant data access and use requirements.

---

## License

This project is released under the [MIT License](LICENSE).

## Citation

If you use this code, please cite: To be done.

