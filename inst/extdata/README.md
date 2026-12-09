# Example data shipped with xtmb

20 public TCGA primary tumours (10 Melanoma, 10 Bladder), IDs de-identified to
P01-P20 / S01-S20. Names follow https://github.com/bhklab/mar40-data-harmonization. Built by `workflow/scripts/make_example_data.R`.
Expression is limited to the 4,051 model genes to keep the files small.

| File | What it is | Used for |
|---|---|---|
| `xtmb_example_expr.csv.gz` | Expression, genes x samples, TPM | Example input (CSV format) |
| `xtmb_example_se.rds` | Same data as a SummarizedExperiment: assay `expr`, log2(TPM + 1) | Example input (SE format) |
| `xtmb_example_mae.rds` | Same data as a MultiAssayExperiment: experiment `expr`, assay `expr`, one `colData` row per patient | Example input (MAE format) |
| `xtmb_example_clin.csv` | Sample sheet: `sampleid`, `cancer_type`, `dna_tmb`, `tmb_assay`, … | Example `--clin` file |
| `xtmb_example_reference.csv` | Expected scores from the original glmnet model | `xtmb_check_install()` compares against this |
| `clin_template.csv` | Empty sample-sheet layout, one filled row | Template for users' own sample sheets |
| `icb_example/` | Two public ICB cohorts with immunotherapy outcomes: ICB_Damrauer (MultiAssayExperiment `.rds`) and ICB_Cloughesy (CSV pair). Original values; Ensembl IDs the pipeline cannot map are left out. Built by `workflow/scripts/make_example_icb.R` | Example input for `pixi run xtmb_analysis --input inst/extdata/icb_example` |
| `icb_example_results/` | Output of that command, same layout as `data/results/` | Shows what the results look like |

Find a file from R with:

```r
system.file("extdata", "xtmb_example_expr.csv.gz", package = "xtmb")
```
