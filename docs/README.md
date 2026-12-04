# xTMB: tumour mutational burden from RNA-seq

**Authors:** [Nasim Bondar Sahebi](https://github.com/sogolsahebi)

**Contact:** [nasim.bondarsahebi@uhn.ca](mailto:nasim.bondarsahebi@uhn.ca)

--------------------------------------

[![pixi-badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json&style=flat-square)](https://github.com/prefix-dev/pixi)
![GitHub last commit](https://img.shields.io/github/last-commit/bhklab/xtmb?style=flat-square)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/bhklab/xtmb?style=flat-square)

> **Status:** v0.1 in development.

Immune checkpoint inhibitors have changed cancer care, but only some patients benefit. Tumour mutational burden (TMB) is a clinically validated predictor of response and an FDA-recognized pan-cancer biomarker, yet it needs DNA sequencing. Gene expression reflects the downstream effects of somatic mutations, as well as tumour and immune biology.

xTMB predicts TMB from bulk tumour RNA-seq across cancer types. The predicted score can stand in for genomic TMB when only RNA-seq is available, and may capture information that established immune signatures miss. This package scores cohorts with the trained model, compares xTMB with DNA TMB, and tests it against immunotherapy response and survival next to published IO signatures.

**Documentation: [bhklab.github.io/xtmb](https://bhklab.github.io/xtmb)**

![xTMB pipeline: score each cohort from RNA-seq, compare with DNA TMB, test against immunotherapy response and survival, then pool all studies](images/pipeline.svg)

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
