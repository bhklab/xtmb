# xTMB

**Authors:** [Nasim Bondar Sahebi](https://github.com/sogolsahebi)

**Contact:** [nasim.bondarsahebi@uhn.ca](mailto:nasim.bondarsahebi@uhn.ca)

--------------------------------------

[![pixi-badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json&style=flat-square)](https://github.com/prefix-dev/pixi)
![GitHub last commit](https://img.shields.io/github/last-commit/bhklab/xtmb?style=flat-square)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/bhklab/xtmb?style=flat-square)

> **Status:** v0.1 in development.

![xTMB pipeline: score every cohort, test outcomes per study, then pool](images/pipeline.svg)

## Quick start

```bash
git clone https://github.com/bhklab/xtmb && cd xtmb
pixi install                                   # once: R + all packages
pixi run check-install                         # installation check → PASS / FAIL
```

Try it on the example data (20 TCGA tumours with DNA TMB):

```bash
pixi run predict --input inst/extdata/xtmb_example_expr.csv.gz --clin inst/extdata/xtmb_example_clin.csv
```

Example with ICB data: put the ICB cohorts (one `.rds` per cohort) in `data/rawdata/icb/` and the signatures in `data/rawdata/signatures/` ([IO analysis](usage.md#10-run)), then run the full analysis (score, xTMB vs DNA TMB, response / OS / PFS, signatures, pooled):

```bash
pixi run xtmb_analysis --cohorts ICB_Riaz,ICB_Gide,ICB_Damrauer   # 3 cohorts, about 30 s
pixi run xtmb_analysis                                            # every cohort in data/rawdata/icb/
```

Then run xTMB on your data.

```bash
# CSV / TSV table + optional sample sheet
pixi run predict --input myStudy_expr.csv --clin myStudy_clin.csv

# SummarizedExperiment (.rds / .rda)
pixi run predict --input myStudy_SE.rds

# MultiAssayExperiment (.rds / .rda)
pixi run predict --input myStudy_MAE.rds
```

## Names xTMB expects

Prepare your data following the [data harmonization standard](https://github.com/bhklab/mar40-data-harmonization).

| | CSV / TSV | SummarizedExperiment | MultiAssayExperiment |
|---|---|---|---|
| Expression | genes × samples; first column = gene IDs | assay `expr` | experiment `expr`, assay `expr` |
| Values | log2(TPM + 1) | log2(TPM + 1) | log2(TPM + 1) |
| Sample sheet | separate file, `--clin` | `colData` | `colData` |
| Sample ID | `sampleid` column = expression column names | assay column names (must equal `colData$sampleid`, if present) | assay column names |

Sample-sheet columns (all inputs):

| Column | Needed for |
|---|---|
| `sampleid` | CSV sample sheet only; SE/MAE use the assay column names |
| `cancer_type`, `dna_tmb` (mut/Mb) | comparison with DNA TMB |
| `tmb_assay` | recommended with `dna_tmb` |

Full column list: [usage guide](usage.md#file-2-sample-sheet-optional-needed-to-compare-with-dna-tmb); template: `inst/extdata/clin_template.csv`.

Results go to `data/results/xtmb_score/<cohort>/<date-time>/` and, with outcomes, `data/results/io_analysis/<cohort>__<cancer>__<treatment>/<date-time>/`; a new folder for every run.

## All commands

```bash
pixi run predict --input <file>    # score your data; a folder runs every cohort (see --help)
pixi run xtmb_analysis             # xTMB score + IO on every ICB cohort in data/rawdata/icb/ (see IO analysis)
pixi run check-install             # installation check -> PASS / FAIL
pixi run compare-io                # IO: xTMB vs DNA TMB vs signatures across studies
```

## What's in the package

| Function | What it does |
|---|---|
| `xtmb_predict()` | Score RNA-seq with the frozen model; checks input format and gene coverage |
| `xtmb_vs_dna_tmb()` | Compare predicted xTMB with DNA-based TMB (Spearman ρ, and AUC / AUPR for TMB-high, per cancer type and assay) |
| `xtmb_io_association()` | Associate xTMB (and DNA TMB, signatures) with immunotherapy response, OS and PFS, as in PredictioR |
| `xtmb_signature_scores()` | Score IO signatures with PredictioR (needs PredictioR + GSVA) |
| `xtmb_compare_studies()` | Across studies: rank xTMB among DNA TMB and signatures, head-to-head models, correlation |
| `xtmb_train()` | Retrain xTMB on a new cohort (planned) |

## Model

**xtmb_v1.0** is an ensemble of 50 L1-regularized regression models using 4,051 unique genes. The model was trained on normalized RNA-seq data (log2(TPM+1)) from primary tumors in The Cancer Genome Atlas (TCGA). The prediction target is DNA-based tumor mutational burden (TMB), ranked within each cancer type and scaled from 0 to 1. The package reproduces predictions from the original trained models.

## Documentation

- [xTMB documentation](https://bhklab.github.io/xtmb), one guide in two parts:
  - [Part 1. xTMB score](https://bhklab.github.io/xtmb/#part-1-xtmb-score): install, input files, every way to run it, reading the output (common problems are at the end of the guide)
  - [Part 2. IO analysis](https://bhklab.github.io/xtmb/#part-2-io-analysis): association with immunotherapy response, OS and PFS, next to DNA TMB and IO signatures
