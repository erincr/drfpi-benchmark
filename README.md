# Code for "Individualized predictive uncertainty via distributional random forests"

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

TabPFN is set to run on Apple silicon (`"mps"`). You may wish to change this to `"cuda"` or `"cpu"`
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
| `R/config.R` | settings and packages shared by simulations and OpenML examples (alpha, forest settings, TabPFN) |
| `R/methods.R` | every interval method (Split, Local, CQR, TabPFN, DRF-PI and variants) |
| `R/sims.R` | simulation designs |
| `R/palette.R` | method colors and labels used |
| `R/load_drfpi.R` | loads the `drfpi` package from `drfpi/` |
| `drfpi/` | the DRF-PI package used herein (`drf_pi()`), included for completeness. The real package may diverge from this over time. |

