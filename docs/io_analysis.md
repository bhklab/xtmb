# Immunotherapy (IO) analysis

!!! warning "In development (v0.1)"
    Commands and outputs may still change.

When the sample sheet has immunotherapy outcomes, `pixi run predict` also tests whether xTMB is associated with response and survival. Models, settings and output columns are the same as in [PredictioR](https://github.com/bhklab/PredictioR), so xTMB can be compared directly with DNA TMB and with published IO signatures.

## Overview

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

## 1. Prepare input data

Expression input is the same as for scoring; see the [usage guide](usage.md#4-prepare-your-files). Column names follow the [data harmonization standard](https://github.com/bhklab/mar40-data-harmonization), which uses the same outcome names as PredictioR.

### Outcome columns

| Column | Values | Used for |
|---|---|---|
| `cancer_type` | e.g. `Melanoma` | one per study |
| `treatment` | e.g. `PD-1/PD-L1`, `CTLA4` | one per study |
| `response` | `R` / `NR` | response |
| `recist` | `CR`, `PR`, `SD`, `PD`, `NE` | response, where `response` is missing |
| `survival_time_os`, `event_occurred_os` | months; `1` = death, `0` = censored | OS |
| `survival_time_pfs`, `event_occurred_pfs` | months; `1` = progression or death, `0` = censored | PFS |
| `dna_tmb` | mut/Mb (`TMB_perMb` is also read) | DNA TMB comparison |
| `patientid`, `sample_timing` | `P01`; `Pre`, `On`, `Post` | one sample per patient |

Only the outcomes you have are tested.

- **One cancer type and one treatment per study.** If a file holds several, each cancer type × treatment combination is analysed as its own study (`<study>__<cancer_type>__<treatment>`).
- **Binary response.** A given `response` is used as it is. Where it is missing, it is derived from `recist`: CR/PR → R; PD → NR; SD → NR if progression within 6 months, R if progression-free for at least 6 months; otherwise NA.
- **One sample per patient.** The pre-treatment sample (`sample_timing = Pre`) is kept if there is one, else the first.

### Signatures (step 3)

Signatures are in [PredictioR](https://github.com/bhklab/PredictioR) format; the curated set (50+ IO signatures) is linked from its README.

| Option | What |
|---|---|
| `--sig_dir` | folder with one `.rda` file per signature, holding a data frame `sig` (`signature_name`, `gene_name`, `weight`) |
| `--sig_info` | CSV with columns `signature` and `method` (`GSVA`, `ssGSEA`, `Weighted Mean`, `Specific Algorithm`) |

Signatures are scored on log2 TPM (TPM input is log2(TPM + 1)-transformed first; raw counts are not supported for signatures).

---

## 2. Run

```bash
# steps 1-2
pixi run predict --input ICB_myStudy.rda

# CSV input: outcomes in the sample sheet
pixi run predict --input myStudy_expr.csv --clin myStudy_clin.csv

# steps 1-3: also IO signatures
pixi run predict --input ICB_myStudy.rda --sig_dir signatures/ --sig_info signature_information.csv

# only some signatures
pixi run predict --input ICB_myStudy.rda --sig_dir signatures/ --sig_info signature_information.csv \
  --sigs CYT_Rooney,Teff_McDermott,IFN_Ayers
```

From R:

```r
res <- xtmb_predict("ICB_myStudy.rda")
sig <- xtmb_signature_scores(xtmb_read_input("ICB_myStudy.rda"), "signatures/", "signature_information.csv")  # optional
io  <- xtmb_io_association(res, study = "ICB_myStudy", sig_scores = sig)
io$os; io$pfs; io$response
```

### Try it on example data

PredictioR ships small example cohorts in its `data/` folder:

```bash
git clone --depth 1 https://github.com/bhklab/PredictioR ../PredictioR
pixi run predict --input ../PredictioR/data/ICB_small_Liu.rda
```

ICB_small_Liu (melanoma, PD-1/PD-L1, 74 patients with RNA) has response, OS, PFS and DNA TMB, so it runs steps 1 and 2.

!!! warning "The example cohorts test the pipeline, not xTMB"
    The `ICB_small_*` cohorts hold only about 1,700 genes, so most xTMB model genes are missing and every sample gets `coverage_flag = FAIL`. Use them to check that the analysis runs. For real results use the full cohorts ([ORCESTRA clinical ICB](https://www.orcestra.ca/clinical_icb)).

---

## 3. Outputs

One folder per study (cohort × cancer type × treatment), next to the Step 1 score folder:

```
data/results/io_analysis/<cohort>__<cancer_type>__<treatment>/<date-time>/
├── OS_association.csv        # association with overall survival, one row per score
├── PFS_association.csv       # association with progression-free survival
├── Response_association.csv  # association with response (R vs NR)
├── IO_features.csv           # one row per patient: outcomes and every score
├── signature_scores.csv      # signature scores per sample (with --sig_dir)
└── run_info.json             # input, options, model and package versions
```

Each association table has the PredictioR columns:

| Column | Meaning |
|---|---|
| `Outcome` | `OS`, `PFS` or `R vs NR` |
| `Gene` | the feature: `xTMB`, `DNA_TMB`, `xTMB_DNA_samples`, or a signature (PredictioR calls this column `Gene`) |
| `Study` | study name |
| `Coef` | log hazard ratio (OS, PFS) or log odds ratio of **non-response** (R vs NR), per 1 unit of the feature |
| `SE`, `Pval` | standard error and p-value |
| `N` | samples in the model |
| `Cancer_type`, `Treatment` | the study's group |
| `FDR` | Benjamini–Hochberg, within the study and outcome |

`NA` means too few samples or events (see the thresholds below).

**Reading `Coef`.** NR is coded 1 and R 0, so a biomarker of benefit has a **negative** `Coef` in all three tables: longer OS, longer PFS, more likely to respond.

**Scale.** xTMB runs from about 0 to 1. DNA TMB is ranked 0–1 within the study (one cancer type, so this is the rank within cancer type that xTMB was trained to predict); `DNA_TMB` and `xTMB` coefficients are on the same scale. Signatures have their own scales: for a fair comparison across features use `compare-io`, which standardizes everything.

**Same samples.** If only some samples have DNA TMB, xTMB is tested twice: on all samples (`xTMB`) and on the samples with DNA TMB (`xTMB_DNA_samples`). Compare `xTMB_DNA_samples` with `DNA_TMB`.

---

## 4. Compare studies: xTMB vs DNA TMB vs signatures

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
| `studies_used.txt` | – | which run of each study was pooled |

- **AUC** (response): probability that a responder has a higher value than a non-responder; 0.5 = no information, scale-free.
- If xTMB stays significant next to an immune signature in the head-to-head table and correlates only weakly with it, xTMB carries information the signature does not.

---

## 5. Analyses performed

Per study, the models copy PredictioR (`geneSigSurvCont`, `geneSigLogReg`); the test suite checks that the numbers are identical.

| Outcome | Model | Settings |
|---|---|---|
| OS | Cox proportional hazards, continuous feature | follow-up censored at 36 months; ≥ 15 samples with known OS status |
| PFS | Cox proportional hazards | censored at 24 months; ≥ 15 samples with known PFS status |
| R vs NR | logistic regression, NR = 1 | ≥ 10 samples, ≥ 3 R and ≥ 3 NR |

Signature scores (step 3) are computed by the PredictioR functions (`geneSigGSVA`, `geneSigssGSEA`, `geneSigMean`, and the signature-specific ones): genes missing in more than 50% of samples removed; at least 80% of a signature's genes present; at least 15 samples.

---

## Install for signatures

Step 3 needs PredictioR and GSVA. pixi sets up both:

| Package | How pixi installs it |
|---|---|
| PredictioR | Not on conda, so it is installed from GitHub (a pinned, tested commit) the first time you run `pixi run predict`, `example` or `compare-io`. |
| GSVA | Linux: installed with the environment (bioconda). macOS and Windows: installed with BiocManager on that same first run; tried once only. |

| Package | Needed for | Without it |
|---|---|---|
| PredictioR | all signatures | `--sig_dir` stops with a message; steps 1–2 still run |
| GSVA | GSVA / ssGSEA signatures and IPRES_Hugo, IPSOV_Shen, PassON_Du, PredictIO_Bareche | those are skipped with a warning; the others are scored |

!!! warning "GSVA on Apple Silicon Macs"
    Bioconda builds GSVA for Linux only, so on a Mac it is compiled from source, which can fail in the pixi environment. If it does, xTMB says so once and does not retry (delete `.pixi/envs/default/lib/R/library/.xtmb_gsva_install_failed` to retry). Run step 3 on Linux (for example a cluster), where conda builds exist.

## Reference

PredictioR: [github.com/bhklab/PredictioR](https://github.com/bhklab/PredictioR) · Leveraging big data of immune checkpoint blockade response identifies novel potential targets ([PMID 36055464](https://pubmed.ncbi.nlm.nih.gov/36055464/))
