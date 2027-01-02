########################################
# Figures and tables for the paper, from the OpenML benchmark results.
# Standalone: needs data.table and ggplot2 (plus showtext and sysfonts for the font), the
# file written by openml/04_openml.R (results/openml_paper_grf.Rdata: metrics, pointwise, ...),
# and the dataset files in data/ctr23 (for the spread of each response).
#
# Usage, from the repository root:
#   Rscript openml/make_openml_outputs.R
#
# Output
#   figures/openml_summary.pdf          one row per dataset: marginal coverage, coverage in the
#                                       lowest group, and width relative to the spread of the response
#   figures/openml_main.pdf             six chosen datasets: coverage and width across groups, in blocks
#                                       of three (coverage row, width row, coverage row, width row)
#   figures/openml_appendix.pdf         the remaining datasets in the same format, six per page
#   figures/openml_binned_coverage.pdf  one panel per dataset: coverage across groups (appendix)
#   figures/openml_binned_width.pdf     one panel per dataset: width across groups (appendix)
#   tables/openml_summary.csv           the numbers behind openml_summary.pdf, per dataset and method
#   tables/openml_aggregate.csv         one row per method, averaged over datasets
#
# The truth is unknown, so coverage is observed: the share of test responses inside their
# intervals. To look across the feature space, the test points of each split are sorted by the
# lasso prediction and cut into equal groups (ten, or fewer so that each has at least
# min_per_bin test points, as in run_openml.R). Coverage of a group is pooled over splits.
#   coverage    marginal coverage
#   lowest      coverage of the group with the lowest coverage
#   shortfall   mean over groups of max(target - coverage, 0)
#   width_rel   mean width / spread of the response on the same dataset, where the spread is the
#               distance between the 5th and 95th percentiles of the response (for a 90% target):
#               the width of the interval one would give without looking at the features. A value
#               of 1 is no better than ignoring the features. No method is used as a reference.
# With few test points per group, `lowest` and `shortfall` are pessimistic for every method (a
# minimum over noisy estimates), so compare methods within a dataset rather than reading levels.
########################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
source("R/palette.R", local = TRUE)   # method names, colours and labels shared by every figure

# The paper has one method, DRF-PI. The results still use the old keys: "DRF-PI" is the initial
# interval (Step 1 only) and "DRF-PI+" is DRF-PI as the paper defines it (Steps 1 and 2).
# The keys are never shown; these are the names shown in the figures and written to the tables.
shown_as <- c("DRF-PI"      = "Initial interval",
              "DRF-PI+"     = "DRF-PI",
              "DRF-PI-conf" = "Initial, conformalized (half split)",
              "DRF-PI-oob"  = "Initial, conformalized (out-of-bag)")

# ---- settings ----
# results_file, fig_base and out_tag can be set by a calling script (openml/04_openml.R);
# run on its own, this script reads results/openml_paper_grf.Rdata.
if (!exists("results_file", inherits = FALSE)) results_file <- "results/openml_paper_grf.Rdata"
if (!exists("fig_base", inherits = FALSE)) fig_base <- "lasso"   # base model drawn, if the results have several
if (!exists("out_tag", inherits = FALSE))  out_tag  <- ""        # appended to every output file name
if (!exists("extra_layouts", inherits = FALSE)) extra_layouts <- FALSE   # TRUE: also the figures not in the paper (summary, binned grids)
data_dir     <- "data/ctr23"
fig_dir      <- "figures"
tab_dir      <- "tables"
target       <- 0.90
max_bins     <- 10
min_per_bin  <- 1                   # 1: ten groups (deciles) on every dataset; 20: fewer groups on small datasets
low_cuts     <- c(0.85, 0.80)       # the aggregate table counts datasets whose lowest group is below these
# methods to show (names in the results, as in R/palette.R). Also in the results:
#   Split, DRF-PI, DRF-PI-conf, DRF-PI-oob
# methods: name in the results -> label in the figures (method_label, R/palette.R)
if (!exists("methods", inherits = FALSE)) {
  methods <- c("Local", "CQR", "TabPFN", "RLCP", "DRF-PI+")
  methods <- setNames(method_label(methods), methods)
}
# names shown for the DRF-PI variants (applied here so it also holds when a calling script set `methods`)
renamed <- intersect(names(methods), names(shown_as))
methods[renamed] <- shown_as[renamed]
if (!exists("focus_method", inherits = FALSE)) focus_method <- "DRF-PI+"    # the method the figures are about: thicker line
# binned coverage figure: the y-axis has a break at axis_break. Above it the scale is as usual;
# below it the scale is squeezed (a step of 0.10 takes the room of 0.10 * squeeze), and that part
# of each panel is shaded. Set axis_break <- NULL for an ordinary axis.
# An open circle marks a group whose coverage is clearly below the target: the whole interval of
# +/- 1.96 standard errors over splits lies under it. Set mark_below <- FALSE to turn this off.
mark_below <- TRUE
# main figure (openml_main.pdf): candidates are matched by pattern against the dataset names in the
# results; n_main of them are shown. main_datasets <- NULL picks them automatically: if there are more
# candidates than n_main, those where the focus method gains least in its lowest group over the
# non-DRF methods are dropped. The script prints that gain for the candidates when it runs.
# Chosen by hand: datasets where DRF-PI (key "DRF-PI+") clearly improves the worst group (grid stability, concrete,
# energy, cars) and two with smaller gains (socmob, space ga). The others are in the appendix.
main_candidates <- c("^cars", "concrete", "energy", "grid_stab", "socmob", "space_ga")
n_main       <- 6
if (!exists("main_datasets", inherits = FALSE)) main_datasets <- NULL
appendix_drop <- NULL       # pattern(s) for datasets left out of the appendix figure (NULL: none); was "white.*wine|wine.*white"
appendix_squish <- 0.85            # page height of the appendix relative to the main figure formula (smaller = flatter panels)
block_gap    <- 0                   # space between the coverage+width pairs, relative to a row height of 1 (you set 0)
width_bg     <- "#F7F4EC"           # background of the width panels in the main figure (as in the simulation figures); NULL for none
main_width   <- "raw"               # "rel": width / spread of the response; "raw": width in response units
width_pt     <- 1                   # filled dots in the width panels are this fraction of the coverage-panel size
# (1, as in the simulation figure; open circles always keep their full size)
axis_break <- 0.85
inf_strip  <- TRUE                  # under each block: % of RLCP intervals that are infinite, per group
inf_h      <- 0.35                   # its height, relative to a coverage row of 1
squeeze    <- 0.10#0.20
dir.create(fig_dir, showWarnings = FALSE)
dir.create(tab_dir, showWarnings = FALSE)

sem <- function(x) sd(x) / sqrt(length(x))

# ============================================================
# Read the results; group test points by the lasso prediction
# ============================================================
if (!file.exists(results_file)) stop("Missing ", results_file, " (written by openml/04_openml.R)")
e <- new.env(); load(results_file, envir = e)
pw <- as.data.table(e$pointwise)
if ("base" %in% names(pw)) pw <- pw[base == fig_base]           # results with several base models
stopifnot(all(c("dataset", "dataset_id", "run", "method", "covered", "width", "mu") %in% names(pw)))
absent <- setdiff(names(methods), unique(pw$method))
if (length(absent)) message("Not in the results (left out): ", paste(absent, collapse = ", "))
methods <- methods[names(methods) %in% unique(pw$method)]
stopifnot(length(methods) > 0)
pw <- pw[method %in% names(methods)]
message(sprintf("Read %s: %d datasets, up to %d splits each, %d methods shown", results_file,
                uniqueN(pw$dataset), max(pw$run), length(methods)))

# equal groups of the lasso prediction within each split; the same groups for every method,
# because every method's rows are the same test points in the same order
pw[, n_test := .N, by = .(dataset, run, method)]
pw[, n_bins := pmax(1L, pmin(as.integer(max_bins), n_test %/% as.integer(min_per_bin)))]
pw[, bin := ceiling(frank(mu, ties.method = "first") * n_bins[1] / .N), by = .(dataset, run, method)]

# coverage and width of each group, pooled over splits
binned <- pw[, .(cov = mean(covered), width = mean(width[is.finite(width)]), points = .N,
                 pinf = 100 * mean(!is.finite(width))),          # % infinite intervals (RLCP can return them)
             by = .(dataset, method, bin)]
# uncertainty over splits: the standard error of a group's coverage across the splits
binned_se <- pw[, .(cov = mean(covered), width = mean(width[is.finite(width)])), by = .(dataset, method, run, bin)][
  , .(cov_se = sem(cov), width_se = sem(width), splits = .N), by = .(dataset, method, bin)]
binned <- merge(binned, binned_se, by = c("dataset", "method", "bin"))
binned[, below := !is.na(cov_se) & cov + 1.96 * cov_se < target]

# ============================================================
# Spread of each response: the distance between its lower and upper percentiles at the target
# level (5th and 95th for 90%), over the whole dataset. This is the width of the interval one
# would give without looking at the features, and it is the same for every split and method.
# ============================================================
spread_probs <- c((1 - target) / 2, (1 + target) / 2)
ids <- unique(pw[, .(dataset, dataset_id)])
# sample size and number of features of each dataset (whole dataset; features after encoding),
# shown under the dataset name in the binned figures
info <- fread(file.path(data_dir, "datasets.csv"))
ids  <- merge(ids, info[, .(dataset_id = id, n_all = n, p_all = p)], by = "dataset_id", all.x = TRUE)
size_lab <- setNames(sprintf("n = %s, p = %s", trimws(format(ids$n_all, big.mark = ",")), ids$p_all),
                     ids$dataset)
ref <- ids[, {
  f <- file.path(data_dir, sprintf("dataset_%d.csv", as.integer(dataset_id[1])))
  if (!file.exists(f)) stop("Missing ", f, " (needed for the spread of the response)")
  .(ref_width = unname(diff(quantile(fread(f)$y, spread_probs, na.rm = TRUE))))
}, by = dataset]
if (any(!is.finite(ref$ref_width) | ref$ref_width <= 0))
  warning("The response has no spread between its percentiles on: ",
          paste(ref[!is.finite(ref_width) | ref_width <= 0, dataset], collapse = ", "), call. = FALSE)

# ============================================================
# One row per dataset and method
# ============================================================
per_run <- pw[, .(coverage = mean(covered), width = mean(width[is.finite(width)]),
                  unbounded = mean(!is.finite(width)), n_test = .N), by = .(dataset, method, run)]
summ <- per_run[, .(splits = .N, n_test = round(mean(n_test)),
                    coverage = mean(coverage), coverage_se = sem(coverage),
                    width = mean(width[is.finite(width)]), width_se = sem(width[is.finite(width)]),
                    unbounded = mean(unbounded)),
                by = .(dataset, method)]
summ[, pct_infinite := 100 * unbounded]      # % infinite intervals (RLCP; 0 for the other methods)
cond <- binned[, .(groups = .N, lowest = min(cov), highest = max(cov),
                   shortfall = mean(pmax(target - cov, 0))), by = .(dataset, method)]
summ <- merge(summ, cond, by = c("dataset", "method"))
summ <- merge(summ, ref, by = "dataset", all.x = TRUE)
summ[, width_rel := width / ref_width]
summ[, label := methods[method]]
fwrite(summ[order(dataset, match(method, names(methods)))], file.path(tab_dir, paste0("openml_summary", out_tag, ".csv")))

if (any(summ$unbounded > 0))
  message("Note: some intervals are unbounded; see the `unbounded` column of openml_summary.csv.")

# one row per method, averaged over datasets (widths: geometric mean of the ratio)
agg <- summ[, .(datasets = .N, coverage = mean(coverage), lowest = mean(lowest),
                worst = min(lowest), below_a = sum(lowest < low_cuts[1]), below_b = sum(lowest < low_cuts[2]),
                shortfall = mean(shortfall), width_rel = exp(mean(log(width_rel))),
                pct_infinite = 100 * mean(unbounded)), by = method]
agg <- agg[match(names(methods), method)]
agg[, label := methods[method]]
fwrite(agg, file.path(tab_dir, paste0("openml_aggregate", out_tag, ".csv")))

# ============================================================
# Figures. The styling block matches the one in simulations/03_simulations.R; keep the two in step
# when you change fonts, sizes or colours.
# ============================================================
body_font <- "Source Sans 3"         # NULL for the default font
fam_body  <- "sans"
if (!is.null(body_font)) {
  font_ok <- tryCatch({ sysfonts::font_add_google(body_font, "body"); TRUE },
                      error = function(e) {
                        message("Could not load ", body_font, " (", conditionMessage(e), "); using the default font.")
                        FALSE
                      })
  if (font_ok) {
    showtext::showtext_auto()
    showtext::showtext_opts(dpi = 300)
    fam_body <- "body"
  }
}
ink   <- "#2B2B2B"
fig_w <- 8
base_pt <- 11.5
baseline_alpha <- 0.7                # opacity of the non-DRF methods
focus_lw <- lw_focus; other_lw <- lw_other   # line width of the focus method and of the others (R/palette.R)

# Colours of the methods: R/palette.R, shared by every figure in the paper.
pal <- method_cols
if (!focus_method %in% names(methods))
  warning("focus_method = '", focus_method, "' is not among the methods shown.", call. = FALSE)
if (exists("pal_extra", inherits = FALSE)) pal[names(pal_extra)] <- pal_extra   # colours set by a calling script
if (anyDuplicated(pal[names(methods)]))
  warning("Two of the methods shown share a colour (or have none); give them distinct entries in `pal`.", call. = FALSE)
is_drf <- function(m) grepl("^DRF", as.character(m))
# dataset names as shown: underscores to spaces, long names on two lines
# display names: dataset name in the results (left) = name shown in the figures (right); others just
# get underscores turned into spaces
display_names <- c("student_performance_por" = "student performance")
show_name <- function(x) {
  x <- as.character(x)
  i <- match(x, names(display_names))
  x[!is.na(i)] <- display_names[i[!is.na(i)]]
  gsub("_", " ", x)
}
wrap_name <- function(x) vapply(show_name(as.character(x)),
                                function(s) paste(strwrap(s, width = 32), collapse = "\n"), "", USE.NAMES = FALSE)

theme_paper <- theme_minimal(base_size = base_pt, base_family = fam_body) +
  theme(text            = element_text(colour = ink),
        axis.text       = element_text(colour = "grey30"),
        panel.grid      = element_blank(),
        panel.border    = element_rect(colour = "grey55", fill = NA, linewidth = 0.4),
        plot.background = element_rect(fill = "white", colour = NA),
        strip.text.x    = element_text(face = "bold", size = base_pt + 1, hjust = 0, colour = ink,
                                       margin = margin(t = 2, b = 6)),
        plot.margin     = margin(8, 10, 8, 8),
        legend.position = "bottom",
        legend.key.width = unit(24, "pt"),     # as in the simulation figure
        legend.title    = element_blank())
target_lab <- sprintf("%d%%", round(100 * target))
colour_scale <- scale_colour_manual(values = pal, labels = function(x) unname(methods[x]), na.value = "grey50")
alpha_scale  <- scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = baseline_alpha), guide = "none")
key_alpha    <- ifelse(is_drf(names(methods)), 1, baseline_alpha)
key_lw       <- ifelse(names(methods) == focus_method, focus_lw, other_lw)
lw_scale     <- scale_linewidth_manual(values = c("TRUE" = focus_lw, "FALSE" = other_lw), guide = "none")

# ---- Figure: one row per dataset ----
# datasets in alphabetical order (first at the top of the summary figure, top left in the grids)
ord <- sort(unique(summ$dataset))
panels <- c("Marginal coverage", "Coverage in the lowest group",
            "Width / spread of the response")
long <- rbind(summ[, .(dataset, method, panel = panels[1], value = coverage)],
              summ[, .(dataset, method, panel = panels[2], value = lowest)],
              summ[, .(dataset, method, panel = panels[3], value = width_rel)])
long[, `:=`(panel = factor(panel, levels = panels), dataset = factor(dataset, levels = rev(ord)),   # rev: ggplot puts the first level at the bottom
            method = factor(method, levels = names(methods)))]
long[, drf := is_drf(method)]
long[, focus := method == focus_method]
setorder(long, focus, method)        # DRF rows are drawn last, the focus method on top
# the two coverage panels share their x-axis; reference lines at the target and at a width equal
# to the spread of the response (an interval that ignores the features)
cov_range <- range(long[panel != panels[3], value], target, na.rm = TRUE)
blank <- data.table(panel = factor(rep(panels[1:2], each = 2), levels = panels), value = rep(cov_range, 2))
vref  <- data.table(panel = factor(panels, levels = panels), x = c(target, target, 1))

p_sum <- ggplot(long, aes(value, dataset, colour = method)) +
  geom_blank(data = blank, aes(x = value), inherit.aes = FALSE) +
  geom_vline(data = vref, aes(xintercept = x), linetype = 2, colour = "grey40") +
  geom_point(aes(alpha = drf, size = focus)) +
  scale_size_manual(values = c("TRUE" = 2.6, "FALSE" = 1.8), guide = "none") +
  facet_grid(. ~ panel, scales = "free_x") +
  scale_y_discrete(labels = show_name) +
  colour_scale + alpha_scale +
  guides(colour = guide_legend(override.aes = list(alpha = key_alpha))) +
  labs(x = NULL, y = NULL) +
  theme_paper +
  theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3))
if (extra_layouts) ggsave(file.path(fig_dir, paste0("openml_summary", out_tag, ".pdf")), p_sum, width = fig_w,
       height = 1.5 + 0.24 * length(ord), bg = "white")

# ---- Figures: one panel per dataset, across groups of the lasso prediction (appendix) ----
bl <- merge(binned, ref, by = "dataset", all.x = TRUE)
bl[, `:=`(width_rel = width / ref_width, dataset = factor(dataset, levels = ord),
          method = factor(method, levels = names(methods)))]
bl[, width_rel_se := width_se / ref_width]
bl[, drf := is_drf(method)]
n_col <- 4
grid_h <- 1.6 + 1.62 * ceiling(length(ord) / n_col) + if (mark_below) 0.25 else 0

# facet headings: the dataset name in bold with "n = ..., p = ..." under it. With the ggtext
# package the second line is in regular weight; without it both lines are bold.
use_md <- requireNamespace("ggtext", quietly = TRUE)
facet_lab <- function(x) {
  x <- as.character(x)
  if (use_md) sprintf("**%s**<br>%s", gsub("\n", "<br>", wrap_name(x)), size_lab[x])
  else paste0(wrap_name(x), "\n", size_lab[x])
}
strip_style <- if (use_md) {
  ggtext::element_markdown(size = base_pt - 1, face = "plain", hjust = 0, colour = ink,
                           lineheight = 1.15, margin = margin(t = 2, b = 3))
} else element_text(size = base_pt - 1, margin = margin(t = 2, b = 3))

# y-axis with a break: identity above `at`, squeezed by `by` below it
broken_trans <- function(at, by) scales::trans_new(
  "broken",
  transform = function(y) ifelse(y >= at, y, at - (at - y) * by),
  inverse   = function(z) ifelse(z >= at, z, at - (at - z) / by))
# Tick marks of a coverage axis broken at `at`: every 0.05 from the break up to 1, plus the bottom
# of the axis (floor_y) only if its label has room, i.e. after squeezing it lands at least
# `min_gap` of a regular tick step below the break. Otherwise the two labels print on top of each other.
cov_breaks <- function(floor_y, at, by = squeeze, step = 0.05, min_gap = 0.6) {
  reg <- seq(at, 1, by = step)
  if ((at - floor_y) * by >= min_gap * step) c(floor_y, reg) else reg
}

# hline: dashed reference line, if any; brk: where the y-axis breaks, if anywhere
# mark: open circles on groups clearly below the target
binned_grid <- function(file, y, ylab, free_y, subtitle = NULL, hline = NULL, brk = NULL, mark = FALSE, title = NULL,
                        pt_mult = 1) {
  d <- copy(bl)
  d[, value := get(y)]
  low <- min(d$value, na.rm = TRUE)
  if (!is.null(brk) && low >= brk) brk <- NULL              # nothing below the break: ordinary axis
  y_scale <- NULL; shade <- NULL
  if (!is.null(brk)) {
    floor_y <- floor(low * 10) / 10
    y_scale <- scale_y_continuous(trans = broken_trans(brk, squeeze),
                                  breaks = cov_breaks(floor_y, brk),
                                  limits = c(floor_y, NA))
    shade <- list(annotate("rect", xmin = -Inf, xmax = Inf, ymin = floor_y, ymax = brk,
                           fill = "grey93", colour = NA),
                  geom_hline(yintercept = brk, colour = "white", linewidth = 0.9))
  }
  fig <- ggplot(d, aes(bin, value, colour = method)) +
    shade +
    (if (!is.null(hline)) geom_hline(yintercept = hline, linetype = 2, colour = "grey40")) +
    # lines and points of the other methods first, then the focus method's, so it is always on top
    lapply(list(d[method != focus_method], d[method == focus_method]), function(dd) list(
      geom_line(data = dd, aes(alpha = drf, linewidth = method == focus_method)),
      (if (mark) geom_point(data = dd, aes(alpha = drf, shape = "other"), size = 0.8 * pt_mult)
       else geom_point(data = dd, aes(alpha = drf), size = 0.8 * pt_mult)),
      (if (mark && any(d$below)) geom_point(data = dd[below == TRUE], aes(shape = "below"), fill = "white",
                                            size = 1.5, stroke = 0.6,   # open circles: full size in every row, so they stay visible
                                            show.legend = c(colour = FALSE, shape = TRUE))))) + lw_scale +
    (if (mark) scale_shape_manual(
      name = NULL, values = c(other = 19, below = 21), breaks = c("below", "other"),
      labels = c(below = sprintf("coverage below %s", target_lab),
                 other = "otherwise"),
      guide = guide_legend(order = 2, override.aes = list(size = 1.8, colour = "grey25", fill = "white",
                                                          alpha = 1, stroke = 0.6)))) +
    facet_wrap(~ dataset, ncol = n_col, scales = if (free_y) "free" else "free_x",
               labeller = as_labeller(facet_lab)) +
    scale_x_continuous(breaks = function(l) seq(1, floor(l[2]), by = max(1, floor(l[2] / 5)))) +``
    colour_scale + alpha_scale +
    guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(alpha = key_alpha, linewidth = key_lw))) +
    y_scale +
    labs(x = "Lasso prediction (decile)", y = ylab, subtitle = subtitle, title = title) +
    theme_paper +
    theme(strip.text.x = strip_style,
          plot.title = element_text(face = "bold", size = base_pt + 2, margin = margin(b = 8)),
          plot.title.position = "plot",
          legend.box = "vertical", legend.spacing.y = unit(0, "pt")) 
  ggsave(file.path(fig_dir, file), fig, width = fig_w, height = grid_h, bg = "white")
}
if (extra_layouts) binned_grid(paste0("openml_binned_coverage", out_tag, ".pdf"), "cov", "Observed coverage", free_y = FALSE, hline = target,
            brk = axis_break, mark = mark_below,
            title = "OpenML: coverage across deciles of the lasso prediction",
            subtitle = sprintf("Across %d train/cal/test splits (40/40/20)", max(pw$run)))

if (extra_layouts) binned_grid(paste0("openml_binned_width", out_tag, ".pdf"), "width", "Mean interval width (units of the response)", free_y = TRUE,
            mark = mark_below, pt_mult = width_pt,
            title = "Interval width across deciles of the lasso prediction")

# ---- Figure: main text, six datasets (coverage and width across groups of the lasso prediction) ----
all_ds <- unique(as.character(summ$dataset))
cand <- vapply(main_candidates, function(p) {
  hit <- all_ds[grepl(p, tolower(all_ds))]
  if (length(hit) != 1) stop("Pattern '", p, "' matches ", length(hit), " datasets (", paste(hit, collapse = ", "),
                             "). Available: ", paste(all_ds, collapse = ", "))
  hit
}, "")
if (is.null(main_datasets)) {
  f <- summ[method == focus_method, .(dataset, focus_low = lowest)]
  b <- summ[!is_drf(method), .(base_low = mean(lowest)), by = dataset]
  gain <- merge(f, b, by = "dataset")[dataset %in% cand][, gain := focus_low - base_low][order(-gain)]
  message("Gain of ", methods[focus_method], " in the lowest group over the other non-DRF methods (mean):")
  print(gain[, .(dataset, gain = round(gain, 3))])
  main_datasets <- cand[cand %in% gain$dataset[seq_len(min(n_main, nrow(gain)))]]
  message("Dropped from the main figure: ", paste(setdiff(cand, main_datasets), collapse = ", "))
}
wid_col <- if (main_width == "raw") "width" else "width_rel"
# one row of three panels: coverage ("cov") or width ("wid") of three datasets. The rows are stacked
# with patchwork: each coverage row sits close to its width row, with more room between the pairs.
if (!requireNamespace("patchwork", quietly = TRUE)) stop("The main figure needs the patchwork package.")
suppressPackageStartupMessages(library(patchwork))

# Builds one figure for the datasets `ds`: blocks of three datasets, each a coverage row over a width
# row. The y-ranges of the coverage panels are shared within the figure. n_blocks pads the figure with
# empty space so that the pages of the appendix keep the same panel size.
build_fig <- function(ds, n_blocks = ceiling(length(ds) / 3)) {
  dm <- bl[as.character(dataset) %in% ds]
  # the coverage panels share one y-range, over curves and their +-1.96 SE bands (as in the simulation figure)
  cov_range <- range(c(dm$cov, dm$cov - 1.96 * dm$cov_se, dm$cov + 1.96 * dm$cov_se, target), na.rm = TRUE)
  # broken y-axis for the coverage rows (same floor for all coverage panels), only if something lies below the break
  cov_brk <- axis_break
  if (!is.null(cov_brk) && cov_range[1] >= cov_brk) cov_brk <- NULL
  cov_floor <- floor(cov_range[1] * 10) / 10
  wid_title <- if (main_width == "raw") "Width" else "Width / spread"
  main_row <- function(ds, kind, last) {
    d <- copy(dm[as.character(dataset) %in% ds])
    col <- if (kind == "cov") "cov" else wid_col
    d[, value := get(col)]
    d[, se := get(paste0(col, "_se"))]                      # for the +-1.96 SE bands, as in the simulation figure
    pm <- if (kind == "cov") 1 else width_pt               # smaller dots in the width rows
    d[, dataset := factor(as.character(dataset), levels = ds)]
    g <- ggplot(d, aes(bin, value, colour = method))
    if (kind == "cov")
      g <- g +
      (if (!is.null(cov_brk)) annotate("rect", xmin = -Inf, xmax = Inf, ymin = cov_floor, ymax = cov_brk,
                                       fill = "grey93", colour = NA)) +
      (if (!is.null(cov_brk)) geom_hline(yintercept = cov_brk, colour = "white", linewidth = 0.9)) +
      geom_blank(data = data.table(dataset = factor(rep(ds, each = 2), levels = ds), bin = 1,
                                   value = rep(cov_range, length(ds))),
                 inherit.aes = FALSE, aes(bin, value)) +
      geom_hline(yintercept = target, linetype = 2, colour = "grey40")
    g +
      geom_ribbon(aes(ymin = value - 1.96 * se, ymax = value + 1.96 * se, fill = method),
                  alpha = 0.12, colour = NA, show.legend = FALSE) +
      scale_fill_manual(values = pal, na.value = "grey50") +
      # lines and points of the other methods first, then the focus method's, so it is always on top
      lapply(list(d[method != focus_method], d[method == focus_method]), function(dd) list(
        geom_line(data = dd, aes(alpha = drf, linewidth = method == focus_method)),
        geom_point(data = dd, aes(alpha = drf, shape = "other"), size = 0.8 * pm),
        (if (mark_below && any(dm$below))
          geom_point(data = dd[below == TRUE], aes(shape = "below"), fill = "white",
                     size = 1.5, stroke = 0.6, show.legend = c(colour = FALSE, shape = TRUE))))) + lw_scale +
      scale_shape_manual(
        name = NULL, values = c(other = 19, below = 21), breaks = "below",
        labels = c(below = sprintf("coverage below %s", target_lab)),
        guide = guide_legend(order = 2, override.aes = list(size = 1.8, colour = "grey25", fill = "white",
                                                            alpha = 1, stroke = 0.6))) +
      (if (kind == "cov" && !is.null(cov_brk))
        scale_y_continuous(trans = broken_trans(cov_brk, squeeze),
                           breaks = c(cov_floor, target, 1),   # was cov_breaks(cov_floor, cov_brk)
                           limits = c(cov_floor, NA))) +
      (if (kind == "wid") scale_y_continuous(breaks = scales::breaks_extended(3))) +
      facet_wrap(~ dataset, nrow = 1, scales = "free", labeller = as_labeller(facet_lab)) +
      scale_x_continuous(breaks = function(l) seq(1, floor(l[2]), by = max(1, floor(l[2] / 5)))) +
      colour_scale + alpha_scale +
      # fixed key size, so the coverage and width rows give identical legends that patchwork merges
      guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(alpha = key_alpha, linewidth = key_lw, size = 0.8))) +
      labs(x = if (last) "Lasso prediction (decile)" else NULL,
           y = if (kind == "cov") "Coverage" else wid_title) +
      theme_paper +
      theme(strip.text.x = if (kind == "cov") strip_style else element_blank(),
            plot.title = element_text(size = base_pt + 2, face = "bold", colour = ink, margin = margin(b = 6)),
            plot.title.position = "plot",
            panel.background = if (kind == "wid" && !is.null(width_bg)) element_rect(fill = width_bg, colour = NA) else element_blank(),
            plot.margin = if (kind == "cov") margin(8, 10, 3, 8) else margin(3, 10, 8, 8),
            legend.box = "vertical", legend.spacing.y = unit(0, "pt"), strip.clip = "off") +
      (if (kind == "cov" || has_inf) theme(axis.text.x = element_blank()))
  }
  # under each block: % of RLCP intervals that are infinite in each group (pooled over splits)
  has_inf <- inf_strip && "RLCP" %in% dm$method
  inf_max <- if (has_inf) max(dm[method == "RLCP", pinf], na.rm = TRUE) else 0
  inf_row <- function(ds, last) {
    d <- dm[method == "RLCP" & as.character(dataset) %in% ds]
    d[, dataset := factor(as.character(dataset), levels = ds)]
    ggplot(d, aes(bin, pinf)) +
      geom_segment(aes(xend = bin, y = 0, yend = pinf), colour = pal[["RLCP"]], linewidth = 1.6, lineend = "butt") +
      scale_y_continuous(limits = c(0, max(inf_max, 1e-9)), breaks = function(l) { p <- pretty(c(0, l[2]), n = 3); c(0, max(p[p <= l[2]])) },
                         labels = function(v) paste0(v, "%"), expand = expansion(mult = c(0, 0.12))) +
      facet_wrap(~ dataset, nrow = 1, scales = "free") +
      scale_x_continuous(breaks = function(l) seq(1, floor(l[2]), by = max(1, floor(l[2] / 5)))) +
      labs(x = if (last) "Lasso prediction (decile)" else NULL, y = "RLCP\ninfinite") +
      theme_paper +
      theme(strip.text.x = element_blank(), plot.margin = margin(2, 10, 8, 8),
            axis.text.y = element_text(size = base_pt - 4))
  }
  # blocks <- split(ds, ceiling(seq_along(ds) / 3))
  # nb <- length(blocks)
  # parts <- list(); hts <- numeric()
  # for (b in seq_len(nb)) {
  #   if (b > 1 && block_gap > 0) { parts <- c(parts, list(plot_spacer())); hts <- c(hts, block_gap) }   # room between the pairs
  #   k <- length(blocks[[b]])
  #   rows <- list(main_row(blocks[[b]], "cov", FALSE), main_row(blocks[[b]], "wid", b == nb && !has_inf))
  #   if (has_inf) rows <- c(rows, list(inf_row(blocks[[b]], b == nb)))
  #   if (k < 3)   # an incomplete last block: leave the empty slots blank
  #     rows <- lapply(rows, function(p) wrap_plots(list(p, plot_spacer()), nrow = 1, widths = c(k, 3 - k)))
  #   parts <- c(parts, rows)
  #   hts <- c(hts, 1, 0.85, if (has_inf) inf_h)
  # }
  # if (n_blocks > nb) {                       # padding for missing blocks
  #   parts <- c(parts, list(plot_spacer())); hts <- c(hts, (n_blocks - nb) * (1.85 + (if (has_inf) inf_h else 0) + block_gap))
  # }
  # list(plot = wrap_plots(parts, ncol = 1, heights = hts, guides = "collect") &
  blocks <- split(ds, ceiling(seq_along(ds) / 3))
  nb <- length(blocks)
  # one plot per dataset in a single 3-column patchwork, so panels line up in every row
  one_row <- function(ds, f, last) lapply(1:3, function(i) {
    if (i > length(ds)) return(plot_spacer())
    p <- f(ds[i], last)
    if (i > 1) p <- p + labs(y = NULL)                     # y title: first column only
    if (i != min(2, length(ds))) p <- p + labs(x = NULL)   # x title: middle column only
    p
  })
  gap_row <- list(plot_spacer(), plot_spacer(), plot_spacer())
  parts <- list(); hts <- numeric()
  for (b in seq_len(nb)) {
    if (b > 1 && block_gap > 0) { parts <- c(parts, gap_row); hts <- c(hts, block_gap) }
    parts <- c(parts,
               one_row(blocks[[b]], function(d, last) main_row(d, "cov", last), FALSE),
               one_row(blocks[[b]], function(d, last) main_row(d, "wid", last), b == nb && !has_inf),
               if (has_inf) one_row(blocks[[b]], inf_row, b == nb))
    hts <- c(hts, 1, 0.85, if (has_inf) inf_h)
  }
  if (n_blocks > nb) {
    parts <- c(parts, gap_row)
    hts <- c(hts, (n_blocks - nb) * (1.85 + (if (has_inf) inf_h else 0) + block_gap))
  }
  list(plot = wrap_plots(parts, ncol = 3, heights = hts, guides = "collect") &
         theme(legend.position = "bottom", legend.box = "horizontal",
               legend.spacing.y = unit(0, "pt")),
       height = 1.3 + 3.4 * n_blocks + 0.4 * (n_blocks - 1) + (if (has_inf) 0.4 * n_blocks else 0),
       has_inf = has_inf, nb = nb)
}

# main text figure
fig <- build_fig(main_datasets)
# ggsave(file.path(fig_dir, paste0("openml_main", out_tag, ".pdf")), fig$plot, width = fig_w, height = fig$height, bg = "white")
ggsave(file.path(fig_dir, paste0("openml_main", out_tag, ".pdf")), fig$plot, width = fig_w,
       height = 4.7 + (if (fig$has_inf) 0.4 * fig$nb else 0), bg = "white")

# appendix: the remaining datasets in alphabetical order, same format, one PDF with several pages
rest <- ord[!ord %in% main_datasets]
if (!is.null(appendix_drop)) {
  drop <- rest[Reduce(`|`, lapply(appendix_drop, function(p) grepl(p, tolower(rest))))]
  if (length(drop) == 0) warning("appendix_drop matched no dataset", call. = FALSE)
  else message("Left out of the appendix figure: ", paste(drop, collapse = ", "))
  rest <- setdiff(rest, drop)
}
if (length(rest) > 0) {
  per_page <- 6                               # at most this many datasets per page (two blocks of three)
  # spread the datasets evenly over the pages (e.g. 13 datasets: 5 + 4 + 4, not 6 + 6 + 1)
  n_pages <- ceiling(length(rest) / per_page)
  sizes <- length(rest) %/% n_pages + (seq_len(n_pages) <= length(rest) %% n_pages)
  pages <- split(rest, rep(seq_len(n_pages), times = sizes))
  figs <- lapply(pages, build_fig, n_blocks = ceiling(per_page / 3))
  pdf(file.path(fig_dir, paste0("openml_appendix", out_tag, ".pdf")), width = fig_w, height = figs[[1]]$height * appendix_squish, onefile = TRUE)
  for (f in figs) print(f$plot)
  invisible(dev.off())
  message(sprintf("Appendix: %d datasets on %d pages", length(rest), length(pages)))
}

cat("Wrote figures to", fig_dir, "and tables to", tab_dir, "\n")