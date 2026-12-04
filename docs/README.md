# xTMB

**Authors:** [Nasim Bondar Sahebi](https://github.com/sogolsahebi)

**Contact:** [nasim.bondarsahebi@uhn.ca](mailto:nasim.bondarsahebi@uhn.ca)

--------------------------------------

[![pixi-badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json&style=flat-square)](https://github.com/prefix-dev/pixi)
![GitHub last commit](https://img.shields.io/github/last-commit/bhklab/xtmb?style=flat-square)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/bhklab/xtmb?style=flat-square)

> **Status:** v0.1 in development.

xTMB estimates tumour mutational burden (TMB) from bulk tumour RNA-seq, and tests it against immunotherapy response and survival next to DNA TMB and IO signatures.

**Documentation: [bhklab.github.io/xtmb](https://bhklab.github.io/xtmb)**

![xTMB pipeline: score every cohort, test outcomes per study, then pool](images/pipeline.svg)

## Quick start

```bash
git clone https://github.com/bhklab/xtmb && cd xtmb
pixi install                 # once: R + all packages
pixi run check-install       # installation check -> PASS / FAIL
```

## Commands

```bash
pixi run predict --input <file or folder>   # xTMB score (+ IO analysis if the sample sheet has outcomes)
pixi run xtmb_analysis                      # xTMB score + IO analysis on every ICB cohort in data/rawdata/icb/
pixi run compare-io                         # pool studies: xTMB vs DNA TMB vs IO signatures
```

Inputs, options and outputs: [Part 1. xTMB score](https://bhklab.github.io/xtmb/#part-1-xtmb-score) · [Part 2. IO analysis](https://bhklab.github.io/xtmb/#part-2-io-analysis)

## Model

**xtmb_v1.0** is an ensemble of 50 L1-regularized regression models using 4,051 genes, trained on RNA-seq (log2(TPM+1)) from primary TCGA tumours. It predicts DNA TMB ranked within cancer type (0 to 1).
