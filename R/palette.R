########################################
# Method names, colours and labels shared by every figure in the paper.
# Every script stores its results under these names, colours its figures with method_cols,
# and labels legends with method_labels. Change a colour or a label here and it changes everywhere.
#
# Used by intro_example/01_running_example.R, simulations/03_simulations.R, intro_example/02_why_not_conformalize.R,
# openml/make_openml_outputs.R and the TCGA notebooks (which source ../R/palette.R).
########################################

# Inspired by Van Gogh's Irises: teal, gold, lavender and plum, with rose, periwinkle and steel blue.
# Checked for colour blindness (deuteranopia, protanopia, tritanopia): every pair of methods that
# appears together in a figure stays distinguishable.
method_cols <- c(
  "Split"        = "#21908C",   # teal
  "CQR"          = "#D4A93C",   # gold
  "Local"        = "#D1708A",   # dusty rose
  "Mondrian"     = "#31688E",   # steel blue (TCGA only; given the cancer type)
  "TabPFN"       = "#7A8FDB",   # periwinkle
  "DRF-PI"       = "#A77BD6",   # lavender
  "DRF-PI+"      = "#5B2A86",   # plum: the paper's method (drawn with a slightly heavier line)
  "DRF-PI-conf"  = "#C8553D",   # terracotta: DRF-PI conformalized on half of the calibration set
  "DRF-PI-oob"   = "#35B779",   # emerald: DRF-PI conformalized with out-of-bag scores (not in the paper)
  "DRF-PI-conf2" = "#31688E",   # steel blue: DRF-PI conformalized on n extra points (not in the paper)
  "RLCP"         = "#5B8C2A"    # green: randomly-localized conformal (Hore and Barber 2025)
)

# line widths in the line figures: DRF-PI+ slightly heavier than the other methods
lw_focus <- 0.85
lw_other <- 0.6

# names shown in legends and tables, where they differ from the names above
method_labels <- c(
  "Split"        = "Split conformal",
  "DRF-PI-conf"  = "DRF-PI, conformalized on half of the calibration set",
  "DRF-PI-oob"   = "DRF-PI, conformalized with out-of-bag scores",
  "DRF-PI-conf2" = "DRF-PI, conformalized on n extra points"
)

# label of each method: method_label(c("Split", "CQR")) gives c("Split conformal", "CQR")
method_label <- function(x) {
  x <- as.character(x)
  unname(ifelse(x %in% names(method_labels), method_labels[x], x))
}
