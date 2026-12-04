# xTMB: tumour mutational burden from RNA-seq

**Authors:** [Nasim Bondar Sahebi](https://github.com/sogolsahebi)

**Contact:** [nasim.bondarsahebi@uhn.ca](mailto:nasim.bondarsahebi@uhn.ca)

--------------------------------------

[![pixi-badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json&style=flat-square)](https://github.com/prefix-dev/pixi)
![GitHub last commit](https://img.shields.io/github/last-commit/bhklab/xtmb?style=flat-square)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/bhklab/xtmb?style=flat-square)

> **Status:** v0.1 in development.

Tumour mutational burden (TMB) is one of the main biomarkers for immune checkpoint blockade, but it is usually measured by DNA sequencing, and many cohorts only have RNA-seq. xTMB predicts TMB from bulk tumour RNA-seq with a model trained on TCGA, so TMB can be studied in these cohorts too.

On immunotherapy cohorts, xTMB then asks whether the predicted TMB is associated with response and survival, and how it compares with DNA TMB and published IO signatures.

**Documentation: [bhklab.github.io/xtmb](https://bhklab.github.io/xtmb)**

![xTMB pipeline: score every cohort, test outcomes per study, then pool](images/pipeline.svg)

## Quick start

```bash
git clone https://github.com/bhklab/xtmb && cd xtmb
pixi install                 # once: R + all packages
pixi run check-install       # installation check -> PASS / FAIL
```

## Run the full analysis

One command runs everything: xTMB score, xTMB vs DNA TMB, response / OS / PFS, IO signatures, and all studies pooled. It reads the ICB cohorts in `data/rawdata/icb/` and the signatures in `data/rawdata/signatures/`.

```bash
pixi run xtmb_analysis                                            # every cohort
pixi run xtmb_analysis --cohorts ICB_Riaz,ICB_Gide,ICB_Damrauer   # quick run: 3 cohorts, about 30 s
```

To score only your own file or folder: `pixi run predict --input <file or folder>`.

Inputs, options and outputs: [Part 1. xTMB score](https://bhklab.github.io/xtmb/#part-1-xtmb-score) · [Part 2. IO analysis](https://bhklab.github.io/xtmb/#part-2-io-analysis)

## Model

**xtmb_v1.0** is an ensemble of 50 L1-regularized regression models using 4,051 genes, trained on RNA-seq (log2(TPM+1)) from primary TCGA tumours. It predicts DNA TMB ranked within cancer type (0 to 1).
