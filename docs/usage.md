# How to use xTMB

!!! warning "In development (v0.1)"
    xTMB v0.1 is being built now. Commands may still change.

xTMB estimates tumour mutational burden (TMB) from bulk tumour RNA-seq. For each sample it reports a predicted TMB rank within cancer type, an uncertainty estimate from a 50-model ensemble, and the gene coverage of the input. When DNA-based TMB is available, it also reports agreement between the two (Spearman correlation, and AUC / AUPR for TMB-high tumours).

## Commands at a glance

| Command | What it does |
|---|---|
| `pixi install` | Sets up R and all packages xTMB needs. Run once. |
| `pixi run check-install` | Optional. Confirms xTMB gives the correct answers on your computer (PASS / FAIL). |
| `pixi run predict --input <file or folder>` | Scores your data. Add `--clin <file>` to compare with DNA TMB. A folder runs every cohort in it, then pools all studies. |
| `pixi run xtmb_analysis` | xTMB score + IO analysis on every ICB cohort in `data/rawdata/icb/`, then pooled ([IO analysis](io_analysis.md#2-run)). |
| `pixi run predict --help` | Lists every option. |
| `pixi run compare-io` | Compares xTMB with DNA TMB and signatures across studies ([IO analysis](io_analysis.md)). |

---

## 1. Install (once)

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

## 2. Check the installation (optional)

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

This only tests your installation, not your data. Run it once after installing. If it says **FAIL**, see [Common problems](#8-common-problems).

## 3. Try it on the example data

xTMB comes with example data: 20 TCGA tumours (10 melanoma, 10 bladder) with their DNA TMB. Run it in the format closest to your own data. These are the same commands you will use later, with your own file names.

**CSV table + sample sheet** (most common):

```bash
pixi run predict --input inst/extdata/xtmb_example_expr.csv.gz --clin inst/extdata/xtmb_example_clin.csv
```

**SummarizedExperiment** (sample sheet is read from `colData`):

```bash
pixi run predict --input inst/extdata/xtmb_example_se.rds
```

**MultiAssayExperiment**:

```bash
pixi run predict --input inst/extdata/xtmb_example_mae.rds
```

Results go to `data/results/xtmb_score/xtmb_example/<date-time>/`. [Section 6](#6-your-results) explains each file.

---

## 4. Prepare your files

### File 1: expression data (required)

**Formats**

| Format | Details |
|---|---|
| Table | `.csv`, `.tsv` or `.txt`, optionally gzipped (`.gz`). First column = gene IDs, then one column per sample |
| SummarizedExperiment | saved as `.rds` / `.rda`. The assay is picked by name, see [Assay and experiment names](#assay-and-experiment-names) |
| MultiAssayExperiment | saved as `.rds` / `.rda`. The RNA experiment and its assay are picked by name, see [Assay and experiment names](#assay-and-experiment-names) |

#### Assay and experiment names

Follow the [data harmonization standard](https://github.com/bhklab/mar40-data-harmonization):

| | Name / scale |
|---|---|
| Experiment (MAE) | `expr` |
| Assay (SE / MAE) | `expr` |
| Values | log2(TPM + 1) |

A CSV looks like this:

```
gene,S01,S02,S03
TP53,12.4,30.1,8.7
EGFR,5.2,0.9,44.0
...
```

**Values.** TPM or log2(TPM + 1) is preferred; raw counts also work. The scale is detected automatically; set it with `--values` if you know it. Everything is converted to log2(TPM + 1), the scale the model was trained on.

| Scale | `--values` | Typical source |
|---|---|---|
| TPM | `tpm` | most RNA-seq pipelines |
| Raw counts | `counts` | converted to TPM with the training gene lengths |
| log2(TPM + 1) | `log2tpm` | TCGA / recount3 |
| log2(TPM + 0.001) | `log2tpm_pseudo0.001` | some public immunotherapy datasets |
| ln(TPM + 1) | `ln_tpm` | Hartwig, PCAWG |

**Genes.** Use HGNC gene symbols (`TP53`): the model and the signatures are defined on symbols. Provide **all** genes, not a filtered list. Duplicate genes are merged; genes the model does not use are ignored.

**Samples.** Tumour tissue from solid tumours only (blood cancers and normal tissue are not supported).

!!! tip
    Compute TPM over the *full* transcriptome before removing any genes. If TPM was computed on a filtered gene set, give raw counts instead and xTMB will compute TPM correctly.

### File 2: sample sheet (optional, needed to compare with DNA TMB)

One row per sample. Column names follow the same data harmonization standard as above; `dna_tmb`, `tmb_assay` and `msi_status` are xTMB additions (the standard has no TMB-value column). A template is in `inst/extdata/clin_template.csv`.

| Column | Needed? | Values / example |
|---|---|---|
| `sampleid` | **required** | `S01`, must match the expression column names exactly |
| `cohort`, `patientid` | recommended | `myStudy`, `P01` |
| `cancer_type` | to compare with DNA TMB | OncoTree level 1, e.g. `Melanoma` |
| `dna_tmb` | to compare with DNA TMB | `12.3` (mut/Mb) |
| `tmb_assay` | recommended | `FoundationOne CDx`, `WES` |
| `msi_status` | where available | `MSS`, `MSI-H` |
| `treatment` | where available | `PD-1/PD-L1`, `CTLA4`, `IO+combo`, `IO+chemo`, `IO+targeted` |
| `regimen` | where available | `pembrolizumab` |
| `sample_timing` | recommended | `Pre`, `On`, `Post` |
| `sample_type`, `sample_source` | recommended | `tumour tissue, FFPE`; `Primary`, `Metastatic` |
| `recist` | where available | `CR`, `PR`, `SD`, `PD`, `NE` |
| `response` | where available | `R`, `NR` (binary-response rule of the harmonization standard) |
| `survival_time_os`, `event_occurred_os` | where available | months; `1` = death, `0` = censored |
| `survival_time_pfs`, `event_occurred_pfs` | where available | months; `1` = progression/death, `0` = censored |
| `age`, `sex`, `stage` | where available | `64`, `F`, `IV` |

Use `NA` for unknown values.

For an SE or MAE, the sample sheet is its `colData`, so you don't need a separate file.

---

## 5. Run xTMB

One command does everything, in this order:

1. reads and checks your files
2. detects the value scale and converts to log2(TPM + 1)
3. matches gene IDs to the model genes
4. scores every sample with the 50 models and reports coverage
5. if `dna_tmb` is given, compares xTMB with DNA TMB
6. if response / OS / PFS are given, tests xTMB against them, optionally next to IO signatures: see [IO analysis](io_analysis.md)

### A. CSV or TSV table

```bash
# scores only
pixi run predict --input myStudy_expr.csv

# scores + comparison with DNA TMB
pixi run predict --input myStudy_expr.csv --clin myStudy_clin.csv

# gzipped raw counts (detected automatically; --values forces it)
pixi run predict --input myStudy_counts.tsv.gz --values counts
```

### B. SummarizedExperiment (`.rds` or `.rda`)

```bash
# assay "expr"; clinical data are read from colData(se)
pixi run predict --input myStudy_SE.rds

# assay with another name
pixi run predict --input myStudy_SE.rds --assay gene_expression
```

### C. MultiAssayExperiment

```bash
# experiment "expr", assay "expr"; clinical data are read from colData(mae)
pixi run predict --input myStudy_MAE.rds

# experiment / assay with other names
pixi run predict --input myStudy_MAE.rds --experiment rnaseq --assay gene_expression
```

### Several studies

Give a folder instead of a file. xTMB runs every cohort in it, pools all studies at the end and prints one summary table:

```bash
pixi run predict --input my_cohorts/
pixi run predict --input my_cohorts/ --cohorts ICB_Riaz,ICB_Gide   # only some
```

The folder can hold `.rds` / `.rda` files (SE or MAE) and CSV/TSV tables; a table `<name>_expr.csv` uses `<name>_clin.csv` next to it as its sample sheet. If one cohort fails, the others still run and the summary says which one failed.

### All options

| Option | Default | What it does |
|---|---|---|
| `--input` | (required) | expression file: `.csv` / `.tsv` / `.txt` (optionally `.gz`), or an SE/MAE saved as `.rds` / `.rda`; or a folder of them |
| `--clin` | none | sample sheet (CSV/TSV input; SE/MAE use `colData`) |
| `--assay` | detected | which assay inside an SE/MAE |
| `--experiment` | detected | which experiment inside an MAE |
| `--values` | `auto` | value scale, see [Values](#file-1-expression-data-required) |
| `--study_id` | file name | name used for the output folder and files |
| `--cohorts` | all | with a folder as `--input`: which cohorts to run (comma-separated file names, no extension) |
| `--out` | `data/results/` | where results are written (see [Your results](#6-your-results)) |
| `--model` | `xtmb_v1.0` | model version |
| `--quiet` | off | print nothing except errors |

---

## 6. Your results

Results are split into the score (Step 1, per cohort) and the IO analysis (Steps 2–3, per study: cohort × cancer type × treatment). Every run gets new folders named by the date and time it started, so earlier results are never overwritten:

```
data/results/
├── xtmb_score/myStudy/2026-11-30_14-05-12/       # Step 1, one folder per cohort
│   ├── myStudy_xTMB_score.csv                    # xTMB score per sample, with uncertainty and gene coverage
│   ├── myStudy_missing_genes.csv                 # model genes not found in the input, most important first
│   ├── myStudy_vs_DNA_TMB.csv                    # agreement with DNA TMB per cancer type (when dna_tmb is given)
│   ├── myStudy_vs_DNA_TMB.pdf                    # scatter plot of xTMB vs DNA TMB (when dna_tmb is given)
│   └── run_info.json                             # input, options, model and package versions
└── io_analysis/                                  # Steps 2-3 (when the sample sheet has outcomes)
    ├── myStudy__Melanoma__PD-1/2026-11-30_14-05-12/   # one folder per study
    │   ├── OS_association.csv                    # association with overall survival
    │   ├── PFS_association.csv                   # association with progression-free survival
    │   ├── Response_association.csv              # association with response (R vs NR)
    │   ├── IO_features.csv                       # one row per patient: outcomes and every score
    │   ├── signature_scores.csv                  # signature scores per sample (with --sig_dir)
    │   └── run_info.json                         # input, options, model and package versions
    └── pooled/2026-11-30_15-00-00/               # all studies together (pixi run compare-io)
```

Characters other than letters, digits and `. _ + -` in a study name become `-` in its folder name (for example `PD-1/PD-L1` → `PD-1-PD-L1`).

No expression data is copied into the results folder, so it is safe to share. `run_info.json` records everything needed to repeat the run, including what was done to the input:

| Field | Example |
|---|---|
| `input_scale` → `scored_on` | `log2(TPM + 0.001)` → `log2(TPM + 1)` |
| `input_range`, `scored_range` | min, median and max of the values before and after conversion |
| `gene_ids_input` → `gene_ids_scored_on` | `Ensembl IDs` → `gene symbols` |
| `gene_id_examples` | `ENSG00000000003.15 -> TSPAN6` |
| `n_model_genes_found` | `4033` of `n_model_genes` `4051` |

### Reading `myStudy_xTMB_score.csv`

| sampleid | xtmb_score | xtmb_sd | gene_coverage_pct | weight_coverage_pct | coverage_flag |
|---|---|---|---|---|---|
| S01 | 0.71 | 0.04 | 98.2 | 99.1 | OK |
| S02 | 0.22 | 0.05 | 85.0 | 88.4 | WARN |

- **`xtmb_score`** (about 0–1): the predicted TMB *rank* of the tumour within its cancer type. 0.8 means "higher TMB than about 80% of tumours of this type". It is **not** mutations per Mb.
- **`xtmb_sd`**: how much the 50 models disagree. Smaller means more certain.
- **`weight_coverage_pct`**: how much of the model your data covers, weighted by gene importance. This matters more than the plain gene count.
- **`coverage_flag`**: `OK` (≥ 90%), `WARN` (70–90%: use with care), `FAIL` (< 70%: don't trust the score).

### Reading `myStudy_missing_genes.csv`

Model genes that were not found in the input, most important first. A long list usually means a filtered gene list or a gene ID mismatch.

### Reading `myStudy_vs_DNA_TMB.csv` (with DNA TMB)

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

---

## 7. Use it from R (without pixi)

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

## 8. Common problems

xTMB stops with a message when the input can't be scored (file missing or unknown type, non-numeric values, missing or duplicate sample IDs, sample sheet not matching). It warns but continues when more than 10% of values are missing, fewer than 1,000 genes are given, or fewer than half of the model genes are found.

| Message | What to do |
|---|---|
| `Sample IDs don't match the sample sheet` | Make the expression column names and `sampleid` identical |
| `The sample sheet has no sampleid column` | Rename your ID column to `sampleid`, as in the template |
| `To compare with DNA TMB the sample sheet needs cancer_type` | Add the column, spelled exactly as in the template |
| `Values appear log-transformed, but values is set to tpm` | Remove `--values`, or set it to the scale your data are in |
| `Fewer than half of the model genes were found` | Check that gene IDs are HGNC symbols |
| `coverage_flag = FAIL` | Your gene list is incomplete. Check `myStudy_missing_genes.csv` and re-export with all genes |
| `SummarizedExperiment is not installed` (Windows) | Run `BiocManager::install(c("SummarizedExperiment", "MultiAssayExperiment"))` |
| Installation check says `FAIL` | Run `pixi install` again. If it still fails, send the output of `pixi run check-install` to the contact below |

## 9. Not supported yet

| | Status |
|---|---|
| Blood cancers, normal tissue | Not supported (excluded from training) |
| Output in mutations per Mb | By design: the score is a rank within cancer type |
| Retraining on a new cohort | Planned for a later version |

**Contact:** Nasim Bondar Sahebi, [nasim.bondarsahebi@uhn.ca](mailto:nasim.bondarsahebi@uhn.ca)
