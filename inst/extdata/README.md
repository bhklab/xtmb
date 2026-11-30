# Example data shipped with xtmb

20 public TCGA primary tumours (10 SKCM melanoma, 10 BLCA bladder), IDs
de-identified to S01-S20. Built by `workflow/scripts/make_example_data.R`.
Expression is limited to the 4,051 model genes to keep the files small.

| File | What it is | Used for |
|---|---|---|
| `xtmb_example_expr.csv.gz` | Expression, genes x samples, TPM | Example input (CSV format) |
| `xtmb_example_se.rds` | Same data as a SummarizedExperiment | Example input (SE format) |
| `xtmb_example_mae.rds` | Same data as a MultiAssayExperiment | Example input (MAE format) |
| `xtmb_example_clin.csv` | Sample sheet: cancer type + DNA TMB | Example `--clin` file |
| `xtmb_example_reference.csv` | Expected scores from the original glmnet model | `xtmb_check_install()` compares against this |
| `clin_template.csv` | Empty sample-sheet layout, one filled row | Template for users' own sample sheets |

Find a file from R with:

```r
system.file("extdata", "xtmb_example_expr.csv.gz", package = "xtmb")
```
