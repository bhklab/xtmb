# xTMB: the transcriptional footprint of tumour mutational burden

**Authors:** [Nasim Bondar Sahebi](https://github.com/sogolsahebi)

**Contact:** [nasim.bondarsahebi@uhn.ca](mailto:nasim.bondarsahebi@uhn.ca)

--------------------------------------

[![pixi-badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json&style=flat-square)](https://github.com/prefix-dev/pixi)
![GitHub last commit](https://img.shields.io/github/last-commit/bhklab/xtmb?style=flat-square)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/bhklab/xtmb?style=flat-square)

> **Status:** v0.1 in development.

Immune checkpoint inhibitors have changed cancer care, but only some patients benefit. Tumour mutational burden (TMB) is a clinically validated predictor of response and an FDA-recognized pan-cancer biomarker, yet it needs DNA sequencing. Gene expression reflects the downstream effects of somatic mutations, as well as tumour and immune biology.

xTMB predicts TMB from bulk tumour RNA-seq across cancer types. The predicted score can stand in for genomic TMB when only RNA-seq is available, and may capture information that established immune signatures miss. This package scores cohorts with the trained model, compares xTMB with DNA TMB, and tests it against immunotherapy response and survival next to published IO signatures.

**Scope.** This repository contains the validation component of xTMB. The pre-trained model (`xtmb_v1.0`, distributed in `inst/model/`) is applied to independent immune checkpoint blockade (ICB) cohorts and evaluated against DNA-based TMB, treatment response, overall and progression-free survival, and published immuno-oncology (IO) signatures. Model training is outside the scope of this repository. The full analysis runs from a single command with fixed settings, so results can be reproduced by other groups.

**Documentation:** [bhklab.github.io/xtmb](https://bhklab.github.io/xtmb) · **Paper:** coming soon

![xTMB pipeline: score each cohort from RNA-seq, compare with DNA TMB, test against immunotherapy response and survival, then pool all studies](images/pipeline.svg)

## Reproducing the analysis

The whole validation runs in four steps:

**install → add your ICB cohorts → check their columns → run one command**

You provide only the ICB cohorts. Everything else (R, all packages, the model and the PredictIO signatures) is installed or downloaded for you.

> **Before you start,** read these sections of the [documentation](https://bhklab.github.io/xtmb/). They define the input requirements and analysis settings that reproducibility depends on:
> [Prepare your files](https://bhklab.github.io/xtmb/#4-prepare-your-files) ·
> [Prepare outcome data](https://bhklab.github.io/xtmb/#9-prepare-outcome-data) ·
> [Analyses performed](https://bhklab.github.io/xtmb/#13-analyses-performed) ·
> [Outputs](https://bhklab.github.io/xtmb/#11-outputs)

### Step 1. Install

You need [pixi](https://pixi.sh/latest/#installation), which installs R and every package into this folder only, and an internet connection for the first run.

```bash
git clone https://github.com/bhklab/xtmb && cd xtmb
pixi install                 # R and all packages, once
pixi run check-install       # scores the bundled example data; should print PASS
```

### Step 2. Add your ICB cohorts

Put the cohorts in `data/rawdata/icb/`, one cohort per file (or per pair of files). If they are stored elsewhere, leave them there and give their folder when you run (Step 4).

Each cohort can be in either of two formats, and both can be mixed in the same folder:

| Format | Files per cohort | Clinical data is in |
|---|---|---|
| **A. Bioconductor object** | one [SummarizedExperiment](https://bioconductor.org/packages/SummarizedExperiment/) or [MultiAssayExperiment](https://bioconductor.org/packages/MultiAssayExperiment/), saved as `.rds` / `.rda` | `colData` |
| **B. Two CSV files** | `<cohort>_expr.csv` (expression) and `<cohort>_clin.csv` (clinical), with the same `<cohort>` prefix | `<cohort>_clin.csv` |

```
data/rawdata/icb/
├── ICB_Riaz.rds              format A
├── ICB_myStudy_expr.csv      format B: expression
└── ICB_myStudy_clin.csv      format B: clinical data
```

Curated ICB cohorts in format A are available from [ORCESTRA clinical ICB](https://www.orcestra.ca/clinical_icb).

### Step 3. Check the content and column names

Column names follow the [data harmonization standard](https://github.com/bhklab/mar40-data-harmonization).

**Expression** (the `expr` assay, or `<cohort>_expr.csv`)

- Genes as rows, named with HGNC symbols (e.g. `TP53`); one column per sample.
- **All** genes, not a filtered list.
- Values in log2(TPM + 1). TPM and raw counts are also accepted and converted automatically.
- In a MultiAssayExperiment, the RNA experiment must be named `expr`.

```
gene,S01,S02,S03
TP53,12.4,30.1,8.7
EGFR,5.2,0.9,44.0
```

**Clinical data** (`colData`, or `<cohort>_clin.csv`), one row per sample:

| Column | Needed for | Values |
|---|---|---|
| `sampleid` | **always required** | must match the expression column names exactly |
| `cancer_type` | DNA TMB comparison, splitting into studies | OncoTree level 1, e.g. `Melanoma` |
| `treatment` | splitting into studies | `PD-1/PD-L1`, `CTLA4`, `IO+combo`, ... |
| `dna_tmb` | xTMB vs DNA TMB | mut/Mb |
| `response` (or `recist`) | response | `R` / `NR` (or `CR`, `PR`, `SD`, `PD`) |
| `survival_time_os`, `event_occurred_os` | overall survival | months; `1` = death, `0` = censored |
| `survival_time_pfs`, `event_occurred_pfs` | progression-free survival | months; `1` = progression or death, `0` = censored |
| `patientid`, `sample_timing` | keeping one sample per patient | `P01`; `Pre`, `On`, `Post` |

```
sampleid,patientid,cancer_type,treatment,dna_tmb,response,survival_time_os,event_occurred_os
S01,P01,Melanoma,PD-1/PD-L1,12.3,R,24.5,0
S02,P02,Melanoma,PD-1/PD-L1,3.1,NR,8.2,1
```

Use `NA` for unknown values. Columns you do not have can be left out: only the outcomes present are tested. Each cancer type × treatment combination in a cohort is analysed as its own study. A blank template is in `inst/extdata/clin_template.csv`.

### Step 4. Run

```bash
pixi run xtmb_analysis                                            # every cohort in data/rawdata/icb/
pixi run xtmb_analysis --cohorts ICB_Riaz,ICB_Gide,ICB_Damrauer   # only the named cohorts
pixi run xtmb_analysis --input /path/to/your/cohorts              # cohorts stored elsewhere
```

The first run downloads the PredictIO signature set from [bhklab/SignatureSets](https://github.com/bhklab/SignatureSets), pinned to the version used for the validation. Each cohort is then scored, compared with DNA TMB and tested against response and survival, and all studies are pooled. The terminal ends with a summary table (samples, gene coverage, DNA TMB correlation and status per cohort). If one cohort fails, the others still run, and the table shows which one failed.

To use your own signature set instead, add `--sig_dir` and `--sig_info`.

### Results

| Folder | What it holds |
|---|---|
| `data/results/xtmb_score/<cohort>/<date-time>/` | xTMB score per sample, missing model genes, agreement with DNA TMB |
| `data/results/io_analysis/<cohort>__<cancer_type>__<treatment>/<date-time>/` | xTMB, DNA TMB and signatures vs response, OS and PFS; `run_info.json` records inputs, options and versions |
| `data/results/io_analysis/pooled/<date-time>/` | all studies pooled: ranking of xTMB among DNA TMB and signatures |

Each run writes to a new time-stamped folder, so earlier results are never overwritten. Every file and column is explained in [Outputs](https://bhklab.github.io/xtmb/#11-outputs).

## Scoring without outcome analysis

xTMB scores can be computed for any bulk tumour RNA-seq cohort, independently of the immunotherapy analysis, with `pixi run predict --input <file or folder>`. Accepted formats and the optional sample sheet are described in [Part 1. xTMB score](https://bhklab.github.io/xtmb/#part-1-xtmb-score).

## Model

**xtmb_v1.0** is an ensemble of 50 penalized regression models using 4,051 genes, trained on RNA-seq (log2(TPM+1)) from primary TCGA tumours. It predicts DNA TMB ranked within cancer type (0 to 1).
