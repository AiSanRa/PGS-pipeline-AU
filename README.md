# PGS-pipeline-AU

**Polygenic score calculation and quality control for Aarhus University (AU).**

This repository is an adaptation of [Ole Sahlholdt Hansen's PGS pipeline](https://github.com/olex2148/PGS-pipeline). It processes GWAS summary statistics and calculates polygenic scores (PGS) using **LDpred2-auto** and **lassosum2**, with a [gwf](https://gwf.app/) workflow. The AU adaptation, developed by **Ainhoa Sánchez**, adds a shared documentation system, consistent PGS identifiers, automated model-parameter checks, and automated delivery of results to `AU_sumstats_library`.

The pipeline is configured for the **GenomeDK/iPSYCH environment** and uses project-specific genotype and linkage disequilibrium (LD) reference resources. **Cloning this repository alone is not sufficient to run it:** you must configure accessible genotype and reference paths and, when AU integration is enabled, have access to the shared AU library and documentation workbook.

> **Important:** A completed run does not mean that a PGS is suitable for analysis. Inspect the input GWAS, diagnostic plots and model parameters before using the scores. Automated QC is a screening tool, not a measure of predictive validity.

## What the AU version adds

- Links each input GWAS to a standardized identifier: `File_name` → `Trait_code` → `PGS_code`.
- Names PGS outputs and QC records consistently using `PGS_code`.
- Uses `N_eff` or `N_sumstats` documented in the AU workbook when usable sample-size information cannot be obtained from the input summary statistics.
- Runs model-parameter QC for each completed PGS, producing **PASS / WARN / FAIL** classifications and summary tables.
- Copies completed PGS and cleaned summary statistics to `AU_sumstats_library` and updates the latest dated documentation workbook.
- Includes changes to GWAS processing and additional model diagnostics (including LDSC heritability standard error, Z-score and LDSC ratio).

The AU extensions can be disabled with `"run_model_qc": false` to run the calculation workflow without automatic QC or AU library updates. This is **not identical to checking out Ole's original repository**.

## 1. Requirements

**Software:** Linux, Conda, Python (the existing workflow targets Python 3.8+), R 4.2, and [gwf](https://gwf.app/) (2.1 or later). Jobs are configured for an HPC/SLURM environment.

**Data and permissions:**

- Access to **NCRR-PRS** and **iPSYCH2015** resources in the AU setup, or equivalent accessible reference and genotype data.
- Access to **AU_sumstats_library** when `run_model_qc` is `true`.
- The HapMap3+ variant map, chromosome-specific LD reference blocks and target genotype data. These are not all supplied in this GitHub repository.
- GWAS summary statistics with a compatible genome build, alleles, effect sizes, standard errors and sample-size information.

The example paths in `data/paths.json` are placeholders or environment-specific references. Change them to paths you can access.

## 2. Installation from scratch

### Clone the repository

```bash
git clone https://github.com/AiSanRa/PGS-pipeline-AU.git
cd PGS-pipeline-AU
```

The repository's default branch is `au-version`.

### Create the Conda environment

```bash
conda create -n pgs r-base=4.2 rstudio-desktop
conda activate pgs
conda config --add channels gwforg
conda install gwf
conda install -c conda-forge openpyxl
```

Install the R packages available through Conda:

```bash
conda install -c conda-forge \
    r-bigsnpr r-cli r-data.table r-dplyr r-fdrtool \
    r-openxlsx r-rjson r-runonce r-testit r-tidyverse
conda install bioconda::bioconductor-mungesumstats
```

Then start R (`R`) and install the remaining packages used by the setup:

```r
install.packages("gwasrapidd")
install.packages("BiocManager")
BiocManager::install(c(
  "MungeSumstats",
  "SNPlocs.Hsapiens.dbSNP155.GRCh38",
  "BSgenome.Hsapiens.NCBI.GRCh38",
  "SNPlocs.Hsapiens.dbSNP155.GRCh37",
  "BSgenome.Hsapiens.1000genomes.hs37d5"
), ask = FALSE, update = TRUE)
```

Depending on the available HPC environment, additional dependencies of the R scripts (such as `bigstatsr`, `bigsparser` and `cowplot`) may need to be installed. If you encounter R/Bioconductor version conflicts, check version compatibility before reinstalling packages.

### Prepare the reference files

The original pipeline provides links to:

- [HapMap3+ variant map (`map_hm3_plus.rds`)](https://figshare.com/articles/dataset/LD_reference_for_HapMap3_/21305061)
- [LD reference archive (`ldref_hm3_plus.zip`)](https://drive.google.com/uc?export=download&id=17dyKGA2PZjMsivlYb_AjDmuZjM1RIGvs)

Download and extract the reference resources, or use existing copies if you have permission. Configure `hapmap_path` to the `.rds` map file and `ld_blocks_path` to the **filename prefix** of the chromosome LD files (the model appends chromosome numbers and `.rds`). The target genotype data specified in `dosage_path` must also exist and be readable. Ensure the GWAS, reference files and genotype data are compatible.

## 3. Configure `data/paths.json`

The most important settings are:

| Setting | Purpose |
| --- | --- |
| `sumstat_folder` | Directory containing the GWAS input files. The workflow expands files from this path. |
| `work_dir` | Your working directory. |
| `run_model_qc` | `true`: AU documentation, QC and library updates; `false`: calculation workflow without those additions. |
| `au_sumstats_library` | Root of the shared AU library, required when `run_model_qc` is `true`. |
| `dosage_path` | Target genotype data used for scoring. |
| `hapmap_path` | HapMap3+ variant map `.rds` file. |
| `ld_blocks_path` | Prefix of the chromosome-specific LD block files. |
| `chain_file` | Path to a local genome-build conversion chain file, if the liftover code is used. |

Do not remove the other settings in `paths.json`: they point to the R helper scripts and header mapping used by the pipeline.

**Genome build:** The uploaded/current `munge_sumstats.R` has the explicit GRCh38→GRCh37 liftover block commented out. Do not assume that this conversion happens automatically. Verify build compatibility with the chosen reference/genotype resources before running.

## 4. Prepare the GWAS and AU documentation

### Input GWAS

Place the GWAS summary-statistics files in the directory set by `sumstat_folder` (for example, `AU_sumstats_library/raw_sumstats/`). Use the harmonised version when downloading from the GWAS Catalog if available; it often provides mapped rsIDs. The pipeline does not read `.vcf` files directly: convert them to a supported summary-statistics table first.

Check that the column names accurately describe the reported alleles, beta/odds ratio, standard error, allele frequencies and sample sizes. **For binary traits, total sample size (`N`) and effective sample size (`N_eff`) are not interchangeable.** For meta-analysis GWAS, prefer an author-reported or appropriately calculated `N_eff` rather than inferring it from pooled case/control totals without checking the study design.

### Register the GWAS (when `run_model_qc` is `true`)

The AU library contains a workbook named `Sumstats_PGS_iPSYCH_documentation.xlsx`, with dated copies such as `YYYY_MM_DD_Sumstats_PGS_iPSYCH_documentation.xlsx` under `supporting_info_sumstats/`. **Edit the latest dated workbook**, because this is the one the pipeline reads.

1. In `02_Sumstats`, document the GWAS and its **exact** `File_name` (including extension), `Trait_code`, trait definition, source, ancestry, genome build and available sample-size information (`N_eff`, `N_sumstats`, cases/controls as applicable).
2. In `04_PGS`, assign a unique `PGS_code` to that `Trait_code` and set `PGS_method` to `LDpred2-auto` (the spelling `Ldpred2-auto` is also accepted).
3. Confirm that there is **one selected LDpred2-auto PGS entry per input GWAS**, with no duplicate filenames or PGS identifiers. The source filename must match its workbook entry exactly.

Complete the 02_Sumstats sheet as thoroughly as possible to help other researchers identify your GWAS and determine whether the resulting PGS is suitable for their analyses.

The matching process is:

```text
GWAS File_name  →  Trait_code  →  PGS_code
```

Example: the input `example_gwas.tsv.gz` can be linked through its trait code to `PSYCH001`, which then names its score and QC outputs.

When `run_model_qc` is `false`, the pipeline does not read the AU workbook and uses input-derived output names instead.

## 5. Run the workflow

The workflow should be started from the repository root, where `workflow.py` is located. On GenomeDK, request resources as required by your project and local HPC policy; an example interactive allocation is:

```bash
srun -t 10:00:00 --mem 200g -c 23 --account PROJECT_NAME --pty /bin/bash
```

Activate your environment if necessary, navigate to the repository, and submit:

```bash
conda activate pgs
cd /path/to/PGS-pipeline-AU
gwf run
```

Monitor jobs with:

```bash
gwf status
```

Job logs are stored in the hidden `.gwf/` directory. Run `ls -a` to display hidden directories in the terminal. Inspect the failed job's log before rerunning.

The workflow performs summary-statistics harmonisation and variant QC, fits LDpred2-auto and lassosum2, calculates individual scores, then (with AU integration enabled) checks model parameters and updates the AU library.

## 6. Outputs

`<group>` refers to the input GWAS folder name; `<PGS_code>` refers to the identifier assigned in the AU workbook.

| Location | Contents |
| --- | --- |
| `results/<group>/<PGS_code>/` | Per-PGS model outputs, scores and diagnostic plots. |
| `<PGS_code>_scores.rds` | Individual scores, including `ldpred2_pgs` and `lassosum_pgs` (within the per-PGS results folder). |
| `<PGS_code>_model_info.csv` | Model parameters and run metadata. |
| `<PGS_code>_model_info_qc.csv` | Model parameters with automated QC classifications (AU mode). |
| `results/<group>/<group>_model_info_qc.csv` | Combined QC results for all processed PGS (AU mode). |
| `results/<group>/<group>_model_info_qc_warn_fail.csv` | Combined rows classified WARN or FAIL (AU mode). |
| `steps/munged_sumstats/<group>/` | Cleaned/munged summary statistics. |
| `AU_sumstats_library/scores/<PGS_code>/` | Copies of completed PGS result folders (AU mode). |
| `AU_sumstats_library/cleaned_sumstats/` | Copies of completed munged summary statistics (AU mode). |
| Latest dated workbook → `06_PGS_QC` | QC values, classifications, comments and update date (AU mode). |
| `.gwf/` | Workflow logs. |

The per-PGS results also include saved models, LDpred2-auto parameter samples and diagnostic images. Files named `.csv` for model information and QC are **tab-delimited**.

When AU integration is disabled, the pipeline writes the combined original `model_info` table instead of the combined QC tables. A completed calculation can still be classified WARN or FAIL when QC is enabled; completion and usability are separate questions.

## 7. Check PGS quality before use

With `run_model_qc: true`, read the latest workbook's `06_PGS_QC` sheet and consult `05_PGS_QC_key` for the explanation of each parameter. The automatic QC considers heritability validity/precision, retained LDpred2-auto chains, shrinkage, polygenicity and LDSC ratio.

| Classification | Interpretation |
| --- | --- |
| **PASS** | No evaluated parameter triggered a warning or failure. |
| **WARN** | One or more checks need closer inspection; not automatically unusable. |
| **FAIL** | Investigate the flagged problem before using the score. |

Inspect the variant QC and convergence plots as well as the numerical metrics. A PASS classification does **not** establish ancestry transferability, phenotype relevance or predictive performance in the target sample. Scores are not automatically discarded on WARN/FAIL; the QC identifies results requiring review.

## 8. Common problems

| Problem | First thing to check |
| --- | --- |
| GWAS not matched to AU documentation | Exact `File_name` in `02_Sumstats`; linked `Trait_code` and `PGS_code` in `04_PGS`; selected LDpred2-auto method; latest workbook. |
| Missing effective sample size | Summary-statistic columns and, in AU mode, `N_eff` then `N_sumstats` in `02_Sumstats`; confirm the sample-size definition is valid for the trait. |
| `No module named openpyxl` | Install `openpyxl` in the same Conda environment used to run gwf. |
| Invalid gwf target name | Avoid problematic characters (e.g. `-`) in input filenames / PGS codes and update the workbook entry to match. |
| No or very few variants after matching | Check rsIDs, genome build, allele definitions and overlap with HapMap3+ and target genotypes. |
| R/Bioconductor dependency error | Check installed R and Bioconductor versions and their compatibility. |
| PGS computed but absent from AU workbook | Check that downstream QC/library-update jobs finished, that `run_model_qc` is `true`, and that you opened the latest dated workbook. |

## Attribution, citation and license

The **original pipeline and primary methodological implementation** were developed by **Ole Sahlholdt Hansen**: [olex2148/PGS-pipeline](https://github.com/olex2148/PGS-pipeline). It is associated with *Hansen et al., Characterising the genetic architecture of thousands of complex traits from public GWAS summary statistics* (consult the original repository for current citation details).

The **AU adaptation and automated QC/library integration** were developed by **Ainhoa Sánchez** at Aarhus University. If using this version, acknowledge the original pipeline and the AU adaptation as appropriate.

This repository includes an [MIT license](LICENSE); retain the original attribution and license notices when redistributing the code.
