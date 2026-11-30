# xTMB

**Authors:** [Nasim Bondar Sahebi](https://github.com/sogolsahebi)

**Contact:** [nasim.bondarsahebi@uhn.ca](mailto:nasim.bondarsahebi@uhn.ca)

--------------------------------------

[![pixi-badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json&style=flat-square)](https://github.com/prefix-dev/pixi)
![GitHub last commit](https://img.shields.io/github/last-commit/bhklab/xtmb?style=flat-square)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/bhklab/xtmb?style=flat-square)

> **Status:** v0.1 in development.

## Quick start

```bash
git clone https://github.com/bhklab/xtmb && cd xtmb
pixi install                                   # once: R + all packages
pixi run check-install                         # installation check → PASS / FAIL
```

Then run xTMB on your data. Values can be TPM or raw counts.

```bash
# CSV / TSV table (+ optional sample sheet with dna_tmb → comparison with DNA TMB)
pixi run predict --input myStudy_expr.csv --clin myStudy_clin.csv

# SummarizedExperiment (.rds / .rda); clinical data are read from colData
pixi run predict --input ICB_myStudy.rda

# MultiAssayExperiment (name the experiment if it holds more than one)
pixi run predict --input myStudy_MAE.rds --experiment gene_expression
```

Results go to `data/results/<study>/<date-time>/`, a new folder for every run.

## All commands

```bash
pixi run predict --input <file>    # score your data (see --help for all options)
pixi run example                   # run on the bundled example data -> data/results/examples/
pixi run check-install             # installation check -> PASS / FAIL
```

## What's in the package

| Function | What it does |
|---|---|
| `xtmb_predict()` | Score RNA-seq with the frozen model; checks input format and gene coverage |
| `xtmb_compare_dna()` | Compare predicted xTMB with DNA-based TMB (Spearman ρ, and AUC / AUPR for TMB-high, per cancer type and assay) |
| `xtmb_train()` | Retrain xTMB on a new cohort (planned) |

## Model

**xtmb_v1.0** is an ensemble of 50 L1-regularized regression models using 4,051 unique genes. The model was trained on normalized RNA-seq data (log2(TPM+1)) from primary tumors in The Cancer Genome Atlas (TCGA). The prediction target is DNA-based tumor mutational burden (TMB), ranked within each cancer type and scaled from 0 to 1. The package reproduces predictions from the original trained models.

## Documentation

- [How to use xTMB](https://bhklab.github.io/xtmb): install, input files, every way to run it, reading the output, common problems