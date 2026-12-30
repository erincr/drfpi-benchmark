# Code for "Individualized predictive uncertainty via distributional random forests"

Run every script **from this folder** (the repository root); the TCGA notebooks are knit from `tcga/`.

## What makes what

| In the paper | File | Made by |
|---|---|---|
| Figure 1 (motivating example) | `figures/motivating_example_grid.pdf` | `intro_example/01_running_example.R` |
| Figure 2 (Step 2 widening) | `figures/widening.pdf` | `intro_example/01_running_example.R` |
| Figure 4 (cluster summaries) | `figures/clusters_example.pdf` | `intro_example/01_running_example.R` |
| Numbers in Sections 1–2 | `numbers/section2.txt` | `intro_example/01_running_example.R` |
| Figure 3 (why not conformalize) | `figures/conf_examples.pdf` | `intro_example/02_why_not_conformalize.R` (needs the results of 03 and 04) |
| Figure 5 (simulations) | `figures/sim_binned_bases.pdf` | `simulations/03_simulations.R` |
| Figure 6 (OpenML, six datasets) | `figures/openml_main.pdf` | `openml/04_openml.R` (figures via `openml/make_openml_outputs.R`) |
| Appendix figures (OpenML, the rest) | `figures/openml_appendix.pdf` (pages 1–3) | `openml/04_openml.R` |
| Figure 7 (TCGA, by cancer type) | `figures/mlh1_by_type.pdf` | `tcga/05_tcga.Rmd` |
| Figure 8 (TCGA, DRF weights) | `figures/mlh1_heatmap.pdf` | `tcga/05_tcga.Rmd` |
| Table 1 (TCGA codes) | `tables/tcga_codes.tex` | `tcga/05_tcga.Rmd` |
| Numbers in Section 5 | `numbers/tcga_single.txt` | `tcga/05_tcga.Rmd` |
| Figure 9 (TCGA, XGBoost base) | `figures/mlh1_by_type_xgb.pdf` | `tcga/05_tcga_xgb.Rmd` |
| Numbers in the XGBoost appendix | `numbers/tcga_xgb.txt` | `tcga/05_tcga_xgb.Rmd` |
| Appendix: DRF on residuals vs. on y | `tables/resid_vs_y.tex` (+ `.csv`) | `appendix/A1_resid_vs_y.R` |
| Appendix: comparison with DCP | `figures/conf_examples_appendix.pdf` | `intro_example/02_appendix_why_not_conformalize.R` |

## Setup

R packages:

```r
install.packages(c("data.table", "devtools", "drf", "foreign", "ggplot2", "ggtext", "glmnet", "grf",
                   "jsonlite", "kernlab", "knitr", "matrixStats", "mvtnorm", "patchwork", "reticulate",
                   "rmarkdown", "rpart", "scales", "showtext", "sysfonts", "xgboost"))
```

Python environment for TabPFN, and a folder for the RLCP code (downloaded by `R/methods.R`):

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
mkdir -p external
```

TabPFN is set to run on Apple silicon (`"mps"`). On other machines, change this to `"cuda"` or `"cpu"`
in `R/config.R` and in the `tabpfn_device` parameter of the TCGA notebooks.

## Run order

```sh
# data (once)
Rscript openml/get_data.R                    # data/ctr23/
Rscript tcga/prep_tcga_pancan.R MLH1 all     # data/tcga_pancan/pancan_MLH1_pall.rds

# paper
Rscript intro_example/01_running_example.R
Rscript simulations/03_simulations.R         # results/sim_paper_grf_n300.Rdata (+ per-run files) - slow!
Rscript openml/04_openml.R                   # results/openml_paper_grf.Rdata - slow!
Rscript intro_example/02_why_not_conformalize.R   # reads the results of 03 and 04
(cd tcga && Rscript -e 'rmarkdown::render("05_tcga.Rmd")')
(cd tcga && Rscript -e 'rmarkdown::render("05_tcga_xgb.Rmd")')
Rscript appendix/A1_resid_vs_y.R             # about 2 hours
```

`03`, `04` and the TCGA notebooks use TabPFN through `reticulate` (Python in `.venv`, or set
`TABPFN_PYTHON`; see `R/config.R`). Results are cached in `results/`; re-running scripts will reuse
what is already there.

## Shared code

| File | What it is |
|---|---|
| `R/config.R` | settings and packages shared by 03 and 04 (alpha, forest settings, TabPFN) |
| `R/methods.R` | every interval method (Split, Local, CQR, TabPFN, DRF-PI and variants) |
| `R/sims.R` | simulation designs |
| `R/palette.R` | method colors and labels used in every figure |
| `R/load_drfpi.R` | loads the `drfpi` package from `drfpi/` |
| `drfpi/` | the DRF-PI package used herein (`drf_pi()`), included for completeness. The real package may diverge from this over time. |

