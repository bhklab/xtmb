# xTMB

**Authors:** [Nasim Bondar Sahebi](https://github.com/sogolsahebi)

**Contact:** [nasim.bondarsahebi@uhn.ca](mailto:nasim.bondarsahebi@uhn.ca)

--------------------------------------

[![pixi-badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json&style=flat-square)](https://github.com/prefix-dev/pixi)
![GitHub last commit](https://img.shields.io/github/last-commit/bhklab/xtmb?style=flat-square)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/bhklab/xtmb?style=flat-square)

> **Status:** v0.1 in development. See [Usage](usage.md) for which parts work yet.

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

Results go to `results/<study>/`. For all options and how to read the output, see [How to use xTMB](usage.md).

## All commands

```bash
pixi run predict --input <file>    # score your data (see --help for all options)
pixi run example                   # run on the bundled example data -> results/example_*
pixi run check-install             # installation check -> PASS / FAIL
```

## What's in the package

| Function | What it does |
|---|---|
| `xtmb_predict()` | Score RNA-seq with the frozen model; checks input format and gene coverage |
| `xtmb_compare_dna()` | Compare predicted xTMB with DNA-based TMB (Spearman ρ per cancer type and assay, pooled, TMB-high AUC) |
| `xtmb_train()` | Retrain xTMB on a new cohort (planned) |

## Model

**xtmb_v1.0** is an ensemble of 50 LASSO models (4,051 genes). It was trained on TCGA primary tumours (one sample per patient, protein-coding genes, log2(TPM+1)), excluding LAML, DLBC and CHOL. The target is the within-cancer rank of log TMB (MC3), scaled 0–1. The model files are checksum-protected, and the package reproduces the original glmnet predictions exactly.

## Documentation

- [How to use xTMB](usage.md): install, input files, every way to run it, reading the output, common problems

## Related

- [PredictIO](https://github.com/bhklab/PredictIO_Nextflow): xTMB will be available as a signature in the PredictIO pipeline.
- Paper analyses and figures are kept in a separate reproducibility repository.
