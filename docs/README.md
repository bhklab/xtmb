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

**Scope.** This repository is the validation component of xTMB. It applies the pre-trained model (`xtmb_v1.0`, in `inst/model/`) to independent immune checkpoint blockade (ICB) cohorts and evaluates it against DNA TMB, response, survival and published immuno-oncology (IO) signatures. Model training is not included.

**Documentation:** [bhklab.github.io/xtmb](https://bhklab.github.io/xtmb) · **Paper:** coming soon

![xTMB validation pipeline: score each cohort from RNA-seq, compare with DNA TMB, test against immunotherapy response and survival, then pool all studies](images/pipeline.svg)

## Reproducing the analysis

**install → add your ICB cohorts → check their columns → run**

You only provide the ICB cohorts. Everything else is installed or downloaded for you. Full details are in the [documentation](https://bhklab.github.io/xtmb/).

### Step 1. Install

You need [pixi](https://pixi.sh/latest/#installation) and an internet connection.

```bash
git clone https://github.com/bhklab/xtmb && cd xtmb
pixi install
pixi run check-install       # should print PASS
```

### Try it on the example data

Two public ICB cohorts from [ORCESTRA](https://www.orcestra.ca/clinical_icb) come with xTMB, one in each input format:

```bash
pixi run xtmb_analysis --input inst/extdata/icb_example --cohorts ICB_Damrauer    # bladder, 90 patients, one .rds file
pixi run xtmb_analysis --input inst/extdata/icb_example --cohorts ICB_Cloughesy   # brain, 28 patients, two CSV files
pixi run xtmb_analysis --input inst/extdata/icb_example                          # both, then pooled
```

Each takes a few minutes and gives the same results as the full ORCESTRA files. The files in `inst/extdata/icb_example/` also show what your own cohorts should look like.

### Step 2. Add your ICB cohorts

Each cohort needs two things: **gene expression** and **clinical data**. Put them in `data/procdata/icb/`, in one of these two formats. Cohorts in different formats can sit in the same folder.

- **One file per cohort:** a SummarizedExperiment or a MultiAssayExperiment (`.rds` / `.rda`) that holds both. Example: `ICB_Damrauer.rds`
- **Two CSV files per cohort:** `<cohort>_expr.csv` for the expression and `<cohort>_clin.csv` for the clinical data. The expression file may be gzipped (`.csv.gz`). Example: `ICB_Cloughesy_expr.csv.gz` and `ICB_Cloughesy_clin.csv`

Ready-to-use cohorts are available from [ORCESTRA](https://www.orcestra.ca/clinical_icb).

### Step 3. Check the columns

**Expression:** genes as rows (gene symbols such as `TP53`, all genes), samples as columns, normalized as log2(TPM + 1). Please use this same normalization for every cohort, so that scores are comparable across cohorts and with ours.

In a SummarizedExperiment or MultiAssayExperiment, name the RNA-seq assay (or experiment) `expr`. The clinical data goes in `colData`.

**Clinical data:** one row per sample, with column names from the [data harmonization standard](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md). Please include all the columns below, with `NA` for unknown values.

| Column | Values | Used for | Standard |
|---|---|---|---|
| `sampleid` | sample ID; must match the expression column names exactly (**most important**) | matching samples | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `patientid` | patient ID, e.g. `P01` | keeping one sample per patient | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `sample_timing` | `Pre`, `On` or `Post` treatment | choosing that sample (pre-treatment first) | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `cancer_type` | OncoTree level 1, e.g. `Melanoma` | DNA TMB comparison, grouping into studies | [core variables](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#2-core-clinical-and-sample-variables) |
| `treatment` | `PD-1/PD-L1`, `CTLA4`, `IO+combo`, `IO+chemo` or `IO+targeted` | grouping into studies | [treatment categories](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#treatment-categories) |
| `dna_tmb` | DNA TMB in mut/Mb | DNA TMB comparison | not in the standard (xTMB addition) |
| `response` | `R` or `NR` (CR/PR → `R`; PD → `NR`; SD by 6-month progression-free survival) | response test | [binary response](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#binary-response) |
| `survival_time_os` | overall survival time, in months | OS test | [survival](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#survival) |
| `event_occurred_os` | `1` = death, `0` = censored | OS test | [survival](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#survival) |
| `survival_time_pfs` | progression-free survival time, in months | PFS test | [survival](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#survival) |
| `event_occurred_pfs` | `1` = progression or death, `0` = censored | PFS test | [survival](https://github.com/bhklab/mar40-data-harmonization/blob/main/docs/data_dictionary.md#survival) |

A template is in `inst/extdata/clin_template.csv`. See [Prepare your files](https://bhklab.github.io/xtmb/#4-prepare-your-files) and [Prepare outcome data](https://bhklab.github.io/xtmb/#9-prepare-outcome-data) for all rules.

### Step 4. Run

A cohort's name is its file name without the extension; for a CSV pair, it is the shared prefix.

```
data/procdata/icb/
├── ICB_Riaz.rds              cohort "ICB_Riaz"
├── ICB_myStudy_expr.csv      cohort "ICB_myStudy"
└── ICB_myStudy_clin.csv
```

**First, test one cohort.** This takes a minute or two and shows any problem with the files or columns before the full run:

```bash
pixi run xtmb_analysis --cohorts ICB_Riaz          # a cohort saved as one .rds file
pixi run xtmb_analysis --cohorts ICB_myStudy       # a cohort saved as two CSV files
```

Check that the summary table at the end shows `done` for the cohort.

**Then run every cohort**, which also pools all studies:

```bash
pixi run xtmb_analysis                             # every cohort in data/procdata/icb/
pixi run xtmb_analysis --cohorts ICB_Riaz,ICB_myStudy   # or only the cohorts you list
pixi run xtmb_analysis --input /path/to/cohorts    # cohorts stored in another folder
```

Results are saved in `data/results/`, with a new `<date-time>/` folder for each run:

```
data/results/
├── xtmb_score/<cohort>/<date-time>/                   one folder per cohort
│   ├── <cohort>_xTMB_score.csv                        xTMB score per sample
│   ├── <cohort>_vs_DNA_TMB.csv/.pdf                   agreement with DNA TMB (table, plot)
│   ├── <cohort>_missing_genes.csv                     model genes not in the data
│   └── run_info.json                                  settings and versions used
└── io_analysis/
    ├── <cohort>__<cancer>__<treatment>/<date-time>/   one folder per study
    │   ├── Response_association.csv                   response vs xTMB, DNA TMB, signatures
    │   ├── OS_association.csv                         overall survival, the same
    │   ├── PFS_association.csv                        progression-free survival, the same
    │   ├── IO_features.csv                            all scores and outcomes per patient
    │   └── signature_scores.csv                       signature scores per sample
    └── pooled/<date-time>/                            all studies together
        ├── ranking.csv                                xTMB's rank among all features
        ├── head_to_head.csv                           xTMB vs each signature
        ├── combination.csv                            AUC gain from adding xTMB to a signature
        ├── correlation.csv                            xTMB vs each signature, correlation
        ├── all_associations.csv                       every study's results in one table
        └── studies_used.txt                           the studies that were pooled
```

For example, the cohort file `ICB_Damrauer.rds` gives `xtmb_score/ICB_Damrauer/` and the study folder `io_analysis/ICB_Damrauer__Bladder__PD-1-PD-L1/`. A cohort with several cancer types or treatments gives one study folder for each.

See [Outputs](https://bhklab.github.io/xtmb/#11-outputs) for every file and column.

## Model

**xtmb_v1.0** is an ensemble of 50 penalized regression models using 4,051 genes, trained on RNA-seq (log2(TPM+1)) from primary TCGA tumours. It predicts DNA TMB ranked within cancer type (0 to 1).
