# How to use xTMB

!!! warning "In development (v0.1)"
    xTMB v0.1 is being built now. Commands may still change.

xTMB estimates tumour mutational burden (TMB) from bulk tumour RNA-seq. For each sample it reports a predicted TMB rank within cancer type, an uncertainty estimate from a 50-model ensemble, and the gene coverage of the input. When DNA-based TMB is available, it also reports agreement between the two (Spearman correlation, and AUC / AUPR for TMB-high tumours).

## Commands at a glance

| Command | What it does |
|---|---|
| `pixi install` | Sets up R and all packages xTMB needs. Run once. |
| `pixi run check-install` | Optional. Confirms xTMB gives the correct answers on your computer (PASS / FAIL). |
| `pixi run xtmb_analysis` | **The full analysis in one command:** xTMB score + IO analysis on every ICB cohort in `data/procdata/icb/`, then pooled ([Part 2](#10-run)). |
| `pixi run predict --input <file or folder>` | Scores your data. Add `--clin <file>` to compare with DNA TMB. A folder runs every cohort in it, then pools all studies. |
| `pixi run predict --help` | Lists every option. |
| `pixi run compare-io` | Compares xTMB with DNA TMB and signatures across studies ([Part 2](#12-compare-studies-xtmb-vs-dna-tmb-vs-signatures)). |

The guide has two parts:

- **[Part 1. xTMB score](#part-1-xtmb-score)**: install, score your RNA-seq, compare with DNA TMB (sections 1–7)
- **[Part 2. IO analysis](#part-2-io-analysis)**: xTMB vs immunotherapy response, OS and PFS, next to DNA TMB and IO signatures (sections 8–14)

---

## Part 1. xTMB score

### 1. Install (once)

You need [pixi](https://pixi.sh/latest/). It installs R and every package xTMB needs, so you don't have to set up R yourself.

```bash
# 1. install pixi (macOS / Linux; see pixi.sh for Windows)
curl -fsSL https://pixi.sh/install.sh | bash

# 2. get xTMB
git clone https://github.com/bhklab/xtmb
cd xtmb

# 3. set up the environment (takes a few minutes the first time)
pixi install
```

Works on Linux, macOS and Windows.

!!! note "Windows and SummarizedExperiment"
    On Windows, pixi installs everything except the two Bioconductor packages, because conda has no Windows builds of them. CSV/TSV input works as normal. For SE/MAE input, run this once in R:
    `BiocManager::install(c("SummarizedExperiment", "MultiAssayExperiment"))`

### 2. Check the installation (optional)

This makes sure xTMB gives the right answers on your computer, before you use it on your own data.

```bash
pixi run check-install
```

xTMB comes with 20 example tumours whose correct scores are already known. This command scores them again and checks that the answers match. If everything is fine, you see **PASS**:

```
── 1. Installation check ───────────────────────────────────
✔ Model files are complete and unchanged
✔ Example data gives the expected scores: 20/20 samples   PASS
```

This only tests your installation, not your data. Run it once after installing. If it says **FAIL**, see [Common problems](#15-common-problems).

### 3. Try it on the example data

xTMB comes with example data: 20 TCGA tumours (10 melanoma, 10 bladder) with their DNA TMB. Run it in the format closest to your own data. These are the same commands you will use later, with your own file names.

**CSV table + sample sheet** (most common):

```bash
pixi run predict --input inst/extdata/xtmb_example_expr.csv.gz --clin inst/extdata/xtmb_example_clin.csv
```

**SummarizedExperiment or MultiAssayExperiment** (sample sheet is read from `colData`):

```bash
pixi run predict --input inst/extdata/xtmb_example_se.rds
pixi run predict --input inst/extdata/xtmb_example_mae.rds
```

Results go to `data/results/xtmb_score/xtmb_example/<date-time>/`. [Section 6](#6-your-results) explains each file.

---

### 4. Prepare your files

#### File 1: expression data (required)

**Formats**

| Format | Details |
|---|---|
| CSV table | `.csv`, `.tsv` or `.txt`, optionally gzipped (`.gz`). First column = gene symbols, then one column per sample |
| [SummarizedExperiment](https://bioconductor.org/packages/SummarizedExperiment/) or [MultiAssayExperiment](https://bioconductor.org/packages/MultiAssayExperiment/) | saved as `.rds` / `.rda`. Name the RNA-seq assay (and, for MAE, the experiment) `expr`. The clinical data goes in `colData` |

A CSV looks like this:

```
gene,S01,S02,S03
TP53,12.4,30.1,8.7
EGFR,5.2,0.9,44.0
...
```

**Values.** log2(TPM + 1), the scale the model was trained on. Please use this same normalization for every cohort, so that scores are comparable across cohorts and with ours.

**Genes.** Use HGNC gene symbols (`TP53`): the model and the signatures are defined on symbols. Provide **all** genes, not a filtered list. Duplicate genes are merged; genes the model does not use are ignored.

**Samples.** Tumour tissue from solid tumours only (blood cancers and normal tissue are not supported).

!!! tip
    Compute TPM over the *full* transcriptome before removing any genes.

#### File 2: clinical data

One row per sample, with column names from the [data harmonization standard](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md). Please include all the columns below, with `NA` for unknown values. **`sampleid` is the most important:** it must match the expression column names exactly. A template is in `inst/extdata/clin_template.csv`.

| Column | Values / example | Used for | Standard |
|---|---|---|---|
| `sampleid` | `S01`, must match the expression column names exactly | matching samples | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `cohort`, `patientid` | `myStudy`, `P01` | keeping one sample per patient | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `cancer_type` | OncoTree level 1, e.g. `Melanoma` | DNA TMB comparison; IO analysis: defines the study (`<cohort>__<cancer>__<treatment>`) | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `dna_tmb` | `12.3` (mut/Mb) | DNA TMB comparison | not in the standard (xTMB addition) |
| `tmb_assay` | `FoundationOne CDx`, `WES` | DNA TMB comparison, per assay | not in the standard (xTMB addition) |
| `msi_status` | `MSS`, `MSI-H` | — | not in the standard (xTMB addition) |
| `treatment` | `PD-1/PD-L1`, `CTLA4`, `IO+combo`, `IO+chemo`, `IO+targeted` | IO analysis: defines the study (`<cohort>__<cancer>__<treatment>`) | [treatment categories](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#treatment-categories) |
| `regimen` | `pembrolizumab` | — | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `sample_timing` | `Pre`, `On`, `Post` | choosing that sample (pre-treatment first) | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `sample_type`, `sample_source` | `tumour tissue, FFPE`; `Primary`, `Metastatic` | — | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `recist` | `CR`, `PR`, `SD`, `PD`, `NE` | response, when `response` is missing | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `response` | `R`, `NR` | response test | [binary response](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#binary-response) |
| `survival_time_os`, `event_occurred_os` | months; `1` = death, `0` = censored | OS test | [survival](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#survival) |
| `survival_time_pfs`, `event_occurred_pfs` | months; `1` = progression/death, `0` = censored | PFS test | [survival](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#survival) |
| `age`, `sex`, `stage` | `64`, `F`, `IV` | — | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |

---

### 5. Run xTMB

One command does everything, in this order:

1. reads and checks your files
2. matches genes to the model genes
3. scores every sample with the 50 models and reports coverage
4. if `dna_tmb` is given, compares xTMB with DNA TMB
5. if response / OS / PFS are given, tests xTMB against them, optionally next to IO signatures: see [Part 2](#part-2-io-analysis)

#### A. CSV or TSV table

```bash
# scores only
pixi run predict --input myStudy_expr.csv

# scores + comparison with DNA TMB
pixi run predict --input myStudy_expr.csv --clin myStudy_clin.csv
```

#### B. SummarizedExperiment or MultiAssayExperiment (`.rds` or `.rda`)

Clinical data are read from `colData`, so no `--clin` is needed.

```bash
# SummarizedExperiment: assay "expr"
pixi run predict --input myStudy_SE.rds
pixi run predict --input myStudy_SE.rds --assay gene_expression    # assay with another name

# MultiAssayExperiment: experiment "expr", assay "expr"
pixi run predict --input myStudy_MAE.rds
pixi run predict --input myStudy_MAE.rds --experiment rnaseq --assay gene_expression    # other names
```

#### Several studies

Give a folder instead of a file. xTMB runs every cohort in it, pools all studies at the end and prints one summary table:

```bash
pixi run predict --input my_cohorts/
pixi run predict --input my_cohorts/ --cohorts ICB_Riaz,ICB_Gide   # only some
```

The folder can hold `.rds` / `.rda` files (SE or MAE) and CSV/TSV tables; a table `<name>_expr.csv` uses `<name>_clin.csv` next to it as its sample sheet. If one cohort fails, the others still run and the summary says which one failed.

#### All options

| Option | Default | What it does |
|---|---|---|
| `--input` | (required) | expression file: `.csv` / `.tsv` / `.txt` (optionally `.gz`), or an SE/MAE saved as `.rds` / `.rda`; or a folder of them |
| `--clin` | none | sample sheet (CSV/TSV input; SE/MAE use `colData`) |
| `--assay` | detected | which assay inside an SE/MAE |
| `--experiment` | detected | which experiment inside an MAE |
| `--study_id` | file name | name used for the output folder and files |
| `--cohorts` | all | with a folder as `--input`: which cohorts to run (comma-separated file names, no extension) |
| `--out` | `data/results/` | where results are written (see [Your results](#6-your-results)) |
| `--model` | `xtmb_v1.0` | model version |
| `--quiet` | off | print nothing except errors |

---

### 6. Your results

Each run writes a new `<date-time>/` folder, so earlier results are never overwritten. No expression data is copied into the results, so they are safe to share.

```
data/results/
├── xtmb_score/<cohort>/<date-time>/                  # one folder per cohort (Part 1)
│   ├── <cohort>_xTMB_score.csv                       # xTMB score per sample (start here)
│   ├── <cohort>_missing_genes.csv                    # model genes not in the data
│   ├── <cohort>_vs_DNA_TMB.csv/.pdf                  # agreement with DNA TMB (only with dna_tmb)
│   └── run_info.json                                 # input, options and versions, to repeat the run
└── io_analysis/                                      # only with response or survival (Part 2)
    ├── <cohort>__<cancer>__<treatment>/<date-time>/  # one folder per study, see section 11
    │   ├── Response_association.csv                  # response vs xTMB, DNA TMB, signatures
    │   ├── OS_association.csv                        # overall survival, the same
    │   ├── PFS_association.csv                       # progression-free survival, the same
    │   ├── IO_features.csv                           # all scores and outcomes per patient
    │   ├── signature_scores.csv                      # signature scores per sample
    │   └── run_info.json
    └── pooled/<date-time>/                           # all studies together, see section 12
        ├── ranking.csv                               # xTMB's rank among all features
        ├── head_to_head.csv                          # xTMB vs each signature
        ├── correlation.csv                           # xTMB vs each signature, correlation
        ├── combination.csv                           # AUC gain from adding xTMB to a signature
        ├── all_associations.csv                      # every study's results in one table
        └── studies_used.txt                          # the studies that were pooled
```

The rest of this section explains the `xtmb_score/` files.

#### `<cohort>_xTMB_score.csv`

| sampleid | xtmb_score | xtmb_sd | gene_coverage_pct | weight_coverage_pct | coverage_flag |
|---|---|---|---|---|---|
| S01 | 0.71 | 0.04 | 98.2 | 99.1 | OK |
| S02 | 0.22 | 0.05 | 85.0 | 88.4 | WARN |

- **`xtmb_score`** (about 0–1): the predicted TMB *rank* of the tumour within its cancer type. 0.8 means "higher TMB than about 80% of tumours of this type". It is **not** mutations per Mb.
- **`xtmb_sd`**: how much the 50 models disagree. Smaller means more certain.
- **`weight_coverage_pct`**: how much of the model your data covers, weighted by gene importance. This matters more than the plain gene count.
- **`coverage_flag`**: how much of the model your data covers. `OK` (≥ 90%), `WARN` (40–90%), `FAIL` (< 40%, left out of the xTMB tests).

#### `<cohort>_missing_genes.csv`

Model genes that were not found in the input, most important first. A long list usually means a filtered gene list or a gene ID mismatch.

#### `<cohort>_vs_DNA_TMB.csv` (with DNA TMB)

Everything is computed separately for each TMB assay, because different DNA tests give different mut/Mb for the same tumour.

**Rows**

| Row | What it is |
|---|---|
| one row per cancer type | **The main result.** Only the tumours of that cancer type |
| `ALL (pooled)` | All tumours together, as one group. DNA TMB is first ranked 0–1 within each cancer type (as the model was trained), so tumours of different cancer types are compared fairly |
| `ALL (median of cancer types)` | The median of the cancer-type rows. A summary, not a new test, so it has no p-value |

**Columns**

| Column | Meaning |
|---|---|
| `n`, `n_cancer_types` | Number of tumours and of cancer types in the row |
| `spearman_rho`, `p_value` | Do xTMB and DNA TMB put the tumours in the same order? 1 = same order, 0 = no relation |
| `n_high_top20` | Number of TMB-high tumours. TMB-high = **the top 20% of DNA TMB within the cancer type** |
| `auc_top20`, `aupr_top20` | How well xTMB finds the TMB-high tumours (see below) |
| `aupr_baseline_top20` | The AUPR expected by chance (0.2, the share of TMB-high tumours). Compare `aupr_top20` with it |

- **AUC** (main): if you pick one TMB-high and one TMB-low tumour, how often xTMB scores the TMB-high one higher. 1 = always, 0.5 = chance. It does not depend on how common TMB-high is, so it compares fairly across cohorts.
- **AUPR**: how many of the tumours xTMB ranks highest are really TMB-high. It depends on how common TMB-high is, so always read it next to its baseline.
- Cancer types with fewer than 10 samples are listed without ρ; AUC and AUPR need at least 2 TMB-high and 2 TMB-low tumours.

!!! note "Why top 20% and not a fixed cutoff such as 10 mut/Mb?"
    The xTMB score is a rank *within* the cancer type: a high score means "high for this cancer type". A fixed cutoff in mut/Mb means something different in each cancer type (few prostate tumours reach 10 mut/Mb, most melanomas do) and in each DNA assay. The top 20% within the cancer type is the definition the model was trained and evaluated with.

Result on the bundled example data (20 TCGA tumours):

| Cancer type | n | Spearman ρ | p-value | AUC | AUPR (chance 0.2) |
|---|---|---|---|---|---|
| Bladder | 10 | 0.83 | 0.003 | 0.88 | 0.71 |
| Melanoma | 10 | 0.72 | 0.019 | 1.00 | 1.00 |
| All (pooled) | 20 | 0.77 | < 0.001 | 0.91 | 0.75 |
| All (median of cancer types) | 20 | 0.78 | – | 0.94 | 0.85 |

This example is small (10 tumours per cancer type, 2 TMB-high per cancer type by the top-20% definition): it shows the output, not the accuracy of the model.

#### `run_info.json`

Everything needed to repeat the run, for example:

| Field | Example |
|---|---|
| `input_range`, `scored_range` | min, median and max of the values |
| `n_model_genes_found` | `4033` of `n_model_genes` `4051` |

---

### 7. Use it from R (without pixi)

If you already work in R, you can call the functions directly:

```r
remotes::install_github("bhklab/xtmb")
library(xtmb)

res <- xtmb_predict("myStudy_expr.csv")       # a file path, or an SE / MAE / matrix already in R
head(res)

val <- xtmb_vs_dna_tmb(res, clin = "myStudy_clin.csv")
val$summary
```

---

All exported functions:

| Function | What it does |
|---|---|
| `xtmb_predict()` | Score RNA-seq with the frozen model; checks input format and gene coverage |
| `xtmb_vs_dna_tmb()` | Compare predicted xTMB with DNA-based TMB (Spearman ρ, and AUC / AUPR for TMB-high, per cancer type and assay) |
| `xtmb_io_association()` | Associate xTMB (and DNA TMB, signatures) with immunotherapy response, OS and PFS, as in PredictioR |
| `xtmb_signature_scores()` | Score IO signatures with PredictioR (needs PredictioR + GSVA) |
| `xtmb_compare_studies()` | Across studies: rank xTMB among DNA TMB and signatures, head-to-head models, correlation |
| `xtmb_train()` | Retrain xTMB on a new cohort (planned) |

---

## Part 2. IO analysis

When the sample sheet has immunotherapy outcomes, `pixi run predict` also tests whether xTMB is associated with response and survival. Models, settings and output columns are the same as in [PredictioR](https://github.com/bhklab/PredictioR), so xTMB can be compared directly with DNA TMB and with published IO signatures.

### 8. Overview

| Step | What it does | Needs |
|---|---|---|
| **1a. xTMB score** | Scores every sample, reports gene coverage | expression |
| **1b. xTMB vs DNA TMB** | Does xTMB rank tumours like DNA TMB? (Spearman, AUC) | `dna_tmb`, `cancer_type` |
| **2. IO outcomes** | xTMB (and DNA TMB) vs response, OS, PFS | outcome columns |
| **3. Signatures** (optional) | Scores IO signatures and tests them in the same tables; shows where xTMB ranks | `--sig_dir`, `--sig_info`; PredictioR, GSVA |
| **Compare studies** | Pools several studies: ranking, head-to-head, correlation | `pixi run compare-io` |

The terminal shows the same step names:

```
── Input ───────────────────────────────────────────────────
── Step 1a. xTMB score ─────────────────────────────────────
── Step 1b. xTMB vs DNA TMB ────────────────────────────────
── Step 2. Immunotherapy outcomes (response, OS, PFS) ──────
── Step 3. Signatures ──────────────────────────────────────
── Done ────────────────────────────────────────────────────
```

---

### 9. Prepare outcome data

Expression input is the same as in Part 1; see [section 4](#4-prepare-your-files). Column names follow the [data harmonization standard](https://github.com/bhklab/mar40-data-harmonization), which uses the same outcome names as PredictioR.

#### Outcome columns

| Column | Values | Used for |
|---|---|---|
| `cancer_type` | e.g. `Melanoma` | one per study |
| `treatment` | e.g. `PD-1/PD-L1`, `CTLA4` | one per study |
| `response` | `R` / `NR` | response |
| `recist` | `CR`, `PR`, `SD`, `PD`, `NE` | response, where `response` is missing |
| `survival_time_os`, `event_occurred_os` | months; `1` = death, `0` = censored | OS |
| `survival_time_pfs`, `event_occurred_pfs` | months; `1` = progression or death, `0` = censored | PFS |
| `dna_tmb` | mut/Mb (`TMB_perMb`, `tmb.ch1` and `TMB` are also read; empty columns are skipped) | DNA TMB comparison |
| `patientid`, `sample_timing` | `P01`; `Pre`, `On`, `Post`, any capitalisation (`treatment_timepoint` is also read) | one sample per patient |

Only the outcomes you have are tested.

- **One cancer type and one treatment per study.** If a file holds several, each cancer type × treatment combination is analysed as its own study (`<study>__<cancer_type>__<treatment>`).
- **Binary response.** A given `response` is used as it is. Where it is missing, it is derived from `recist`: CR/PR → R; PD → NR; SD → NR if progression within 6 months, R if progression-free for at least 6 months; otherwise NA.
- **One sample per patient.** The pre-treatment sample (`sample_timing = Pre`) is kept if there is one, else the first. If `patientid` holds one ID per sample (as in some ICB cohorts), the patient column `Patient.no.`, `patient` or `subject_id` is used instead, and the terminal says so.
- **Missing cancer type or treatment** gives `unknown` in the study name, e.g. `ICB_Riaz__Melanoma__unknown`.
- **Coverage FAIL samples are left out** of the xTMB tests (their score is not reliable); they still count for DNA TMB and the signatures. Use `keep_fail = TRUE` in R to keep them.

#### Signatures (step 3)

Signatures are in [PredictioR](https://github.com/bhklab/PredictioR) format. The curated PredictIO set (55 IO signatures) is downloaded from [bhklab/SignatureSets](https://github.com/bhklab/SignatureSets), pinned to the version used for the validation:

```bash
pixi run get-signatures      # once: saves data/procdata/signatures/ and data/procdata/signature_information.csv
```

`pixi run xtmb_analysis` runs this automatically. Run it yourself before using `--sig_dir` with `pixi run predict` or `xtmb_signature_scores()`. Files already in place are kept.

| Option | What |
|---|---|
| `--sig_dir` | folder with one `.rda` file per signature, holding a data frame `sig` (`signature_name`, `gene_name`, `weight`) |
| `--sig_info` | CSV with columns `signature` and `method` (`GSVA`, `ssGSEA`, `Weighted Mean`, `Specific Algorithm`) |

Signatures are scored on log2(TPM + 1).

---

### 10. Run

#### Everything in one command

Put the cohorts in `data/procdata/icb/` (this folder is not in git), or give their folder with `--input`. The signatures are downloaded on the first run.

```bash
pixi run xtmb_analysis                                               # every cohort in data/procdata/icb/
pixi run xtmb_analysis --cohorts ICB_Riaz,ICB_Gide,ICB_Damrauer      # only these (example, a few minutes)
pixi run xtmb_analysis --input /path/to/your/cohorts                 # cohorts stored elsewhere
```

For each cohort the terminal shows the steps below, then the pooled ranking and one summary table:

```
══ Summary ═════════════════════════════════════════════════
  Cohort         Samples   Coverage   DNA TMB rho   Studies   Status
  ICB_Riaz       51        all OK     0.69 (n=21)   1         done
  ICB_Gide       91        all OK     -             2         done
  ICB_Damrauer   90        all OK     0.43 (n=89)   1         done
✔ All 3 cohorts done in 34 s.
```

If the signatures cannot be downloaded (no internet), step 3 is skipped and the rest still runs. The same works on any folder: `pixi run predict --input <folder> --sig_dir data/procdata/signatures/ --sig_info data/procdata/signature_information.csv`.

#### One cohort

```bash
# steps 1-2
pixi run predict --input ICB_myStudy.rda

# CSV input: outcomes in the sample sheet
pixi run predict --input myStudy_expr.csv --clin myStudy_clin.csv

# steps 1-3: also IO signatures (run `pixi run get-signatures` once first)
pixi run predict --input ICB_myStudy.rda --sig_dir data/procdata/signatures/ --sig_info data/procdata/signature_information.csv

# only some signatures
pixi run predict --input ICB_myStudy.rda --sig_dir data/procdata/signatures/ --sig_info data/procdata/signature_information.csv \
  --sigs CYT_Rooney,Teff_McDermott,IFN_Ayers
```

From R:

```r
res <- xtmb_predict("ICB_myStudy.rda")
sig <- xtmb_signature_scores(xtmb_read_input("ICB_myStudy.rda"), "data/procdata/signatures/", "data/procdata/signature_information.csv")  # optional
io  <- xtmb_io_association(res, study = "ICB_myStudy", sig_scores = sig)
io$os; io$pfs; io$response
```

#### Try it on example data

Two public ICB cohorts from [ORCESTRA clinical ICB](https://www.orcestra.ca/clinical_icb) ship with xTMB in `inst/extdata/icb_example/`, one in each input format:

| Cohort | Format | Cancer | Patients | Outcomes |
|---|---|---|---|---|
| ICB_Damrauer | MultiAssayExperiment (`.rds`) | Bladder | 90 | DNA TMB, response, OS, PFS |
| ICB_Cloughesy | CSV pair (`_expr.csv.gz` + `_clin.csv`) | Brain | 28 | response, OS, PFS |

Run one cohort:

```bash
pixi run xtmb_analysis --input inst/extdata/icb_example --cohorts ICB_Damrauer
pixi run xtmb_analysis --input inst/extdata/icb_example --cohorts ICB_Cloughesy
```

Or run both and pool them:

```bash
pixi run xtmb_analysis --input inst/extdata/icb_example
```

The folder run does every step, including signatures, the combination analysis and pooling, in a few minutes. The files hold the original values, so the results are identical to those from the full ORCESTRA files. They are built by `workflow/scripts/make_example_icb.R`.

---

### 11. Outputs

One folder per study. A study is one cohort, cancer type and treatment, so one cohort can give several studies. The files in each folder are listed in the tree in [section 6](#6-your-results).

Characters other than letters, digits and `. _ + -` in a study name become `-` in its folder name (for example `PD-1/PD-L1` → `PD-1-PD-L1`).

Results for all studies together are in `data/results/io_analysis/pooled/` ([section 12](#12-compare-studies-xtmb-vs-dna-tmb-vs-signatures)).

Each association table has the PredictioR columns:

| Column | Meaning |
|---|---|
| `Outcome` | `OS`, `PFS` or `R vs NR` |
| `Gene` | the feature: `xTMB`, `DNA_TMB`, `xTMB_DNA_samples`, or a signature (PredictioR calls this column `Gene`) |
| `Study` | study name |
| `Coef` | log hazard ratio (OS, PFS) or log odds ratio of **non-response** (R vs NR), per 1 unit of the feature |
| `SE`, `Pval` | standard error and p-value |
| `N` | patients in the model |
| `Cancer_type`, `Treatment` | the study's group |
| `FDR` | Benjamini–Hochberg, within the study and outcome |

`NA` means too few samples or events (see the thresholds below).

**Reading `Coef`.** NR is coded 1 and R 0, so a biomarker of benefit has a **negative** `Coef` in all three tables: longer OS, longer PFS, more likely to respond.

**Scale.** xTMB and DNA TMB are both ranked 0–1 within the study (0 = lowest patient, 1 = highest). A study has one cancer type, so this is the rank within cancer type that xTMB was trained to predict, and the `xTMB` and `DNA_TMB` coefficients are on the same scale. Signatures have their own scales: for a fair comparison across features use `compare-io`, which standardizes everything.

**Same samples.** If only some samples have DNA TMB, xTMB is tested twice: on all samples (`xTMB`) and on the samples with DNA TMB (`xTMB_DNA_samples`). Compare `xTMB_DNA_samples` with `DNA_TMB`.

---

### 12. Compare studies: xTMB vs DNA TMB vs signatures

After running several studies, combine them:

```bash
pixi run compare-io                                    # latest run of each study in data/results/io_analysis/
pixi run compare-io --features "data/results/io_analysis/ICB_*/*/IO_features.csv"   # pick the files yourself
```

Every feature is **z-scored within each study**, so `Coef` is per 1 standard deviation and comparable across features. Studies are pooled with a random-effects (DerSimonian–Laird) meta-analysis. Results go to `data/results/io_analysis/pooled/<date-time>/`:

| File | Question | Content |
|---|---|---|
| `ranking.csv` | Where does xTMB rank? | per outcome and feature: pooled `Coef` per SD, 95% CI, p, FDR, I², number of studies, `Rank` by p-value; for response also the median AUC |
| `head_to_head.csv` | Does xTMB add information? | xTMB and one other feature in the same model, per study and pooled: `xTMB_Coef`, `xTMB_Pval` (adjusted for the other) and `Other_Coef`, `Other_Pval` |
| `correlation.csv` | Is xTMB a different signal? | Spearman ρ between xTMB and each feature, per study and median |
| `per_study_standardized.csv` | – | standardized per-study results behind the ranking |
| `all_associations.csv` | – | every per-study association row in one table (input for forest plots) |
| `combination.csv` | Does adding xTMB improve a signature? | per study and signature (response): AUC of xTMB alone, the signature alone and the two combined; `AUC_gain` and paired DeLong p-value (combined vs signature alone) |
| `combination_by_study.csv` | – | per study: number of signatures, xTMB's AUC and rank among them, median gain, share of signatures improved (any rise, and significant rise or fall) |
| `combination_by_signature.csv` | – | per signature across studies: median gain with interquartile range, share of studies improved |
| `studies_used.txt` | – | which run of each study was pooled |

- **AUC** (response): probability that a responder has a higher value than a non-responder; 0.5 = no information, scale-free.
- If xTMB stays significant next to an immune signature in the head-to-head table and correlates only weakly with it, xTMB carries information the signature does not.
- **Combination** (response only): the combined score is the sum of the within-study z-scores of xTMB and the signature, with equal weights. Signatures are first oriented by their published direction (`association` in `signature_information.csv`: resistance signatures are negated), so that a higher value always means response. Nothing is fitted, so the AUCs carry no in-sample optimism. The combination tables need the signature information (`--sig_info`, default `data/procdata/signature_information.csv`).

---

### 13. Analyses performed

Per study, the models copy PredictioR (`geneSigSurvCont`, `geneSigLogReg`); the test suite checks that the numbers are identical.

| Outcome | Model | Settings |
|---|---|---|
| OS | Cox proportional hazards, continuous feature | follow-up censored at 36 months; ≥ 15 samples with known OS status |
| PFS | Cox proportional hazards | censored at 24 months; ≥ 15 samples with known PFS status |
| R vs NR | logistic regression, NR = 1 | ≥ 10 samples, ≥ 3 R and ≥ 3 NR |

Signature scores (step 3) are computed by the PredictioR functions (`geneSigGSVA`, `geneSigssGSEA`, `geneSigMean`, and the signature-specific ones): genes missing in more than 50% of samples removed; at least 80% of a signature's genes present; at least 15 samples.

---

### 14. Install for signatures

Step 3 needs PredictioR and GSVA. pixi sets up both:

| Package | How pixi installs it |
|---|---|
| PredictioR | Not on conda, so it is installed from GitHub (a pinned, tested commit) the first time you run `pixi run predict`, `example` or `compare-io`. |
| GSVA | Linux: installed with the environment (bioconda). Apple Silicon Macs: its dependencies come with the environment and GSVA itself is installed with BiocManager on that same first run. Windows and Intel Macs: installed with BiocManager on that first run; tried once only. |

| Package | Needed for | Without it |
|---|---|---|
| PredictioR | all signatures | `--sig_dir` stops with a message; steps 1–2 still run |
| GSVA | GSVA / ssGSEA signatures and IPRES_Hugo, IPSOV_Shen, PassON_Du, PredictIO_Bareche | those are skipped with a warning; the others are scored |

!!! note "GSVA on Windows and Intel Macs"
    Bioconda builds GSVA for Linux only. On Apple Silicon Macs, pixi installs the dependencies that do not compile there, so GSVA builds on the first run. On Windows and Intel Macs it is compiled from source, which can fail. If it does, xTMB says so once and does not retry (delete `.pixi/envs/default/lib/R/library/.xtmb_gsva_install_failed_v2` to retry). In that case, run step 3 on Linux or an Apple Silicon Mac to score every signature.

---

## Help

### 15. Common problems

xTMB stops with a message when the input can't be scored (file missing or unknown type, non-numeric values, missing or duplicate sample IDs, sample sheet not matching). It warns but continues when more than 10% of values are missing, fewer than 1,000 genes are given, or fewer than half of the model genes are found.

| Message | What to do |
|---|---|
| `Sample IDs don't match the sample sheet` | Make the expression column names and `sampleid` identical |
| `The sample sheet has no sampleid column` | Rename your ID column to `sampleid`, as in the template |
| `To compare with DNA TMB the sample sheet needs cancer_type` | Add the column, spelled exactly as in the template |
| `Fewer than half of the model genes were found` | Check that gene IDs are HGNC symbols |
| `coverage_flag = FAIL` | Your gene list is incomplete. Check `myStudy_missing_genes.csv` and re-export with all genes |
| `SummarizedExperiment is not installed` (Windows) | Run `BiocManager::install(c("SummarizedExperiment", "MultiAssayExperiment"))` |
| Installation check says `FAIL` | Run `pixi install` again. If it still fails, send the output of `pixi run check-install` to the contact below |

### 16. Not supported yet

| | Status |
|---|---|
| Blood cancers, normal tissue | Not supported (excluded from training) |
| Output in mutations per Mb | By design: the score is a rank within cancer type |
| Retraining on a new cohort | Planned for a later version |

#### PredictioR reference

PredictioR: [github.com/bhklab/PredictioR](https://github.com/bhklab/PredictioR) · Leveraging big data of immune checkpoint blockade response identifies novel potential targets ([PMID 36055464](https://pubmed.ncbi.nlm.nih.gov/36055464/))

**Contact:** Nasim Bondar Sahebi, [nasim.bondarsahebi@uhn.ca](mailto:nasim.bondarsahebi@uhn.ca)
