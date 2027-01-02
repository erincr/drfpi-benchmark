########################################
# Figures conf_examples.pdf (main text) and conf_examples_appendix_<i>.pdf (the other datasets):
# why not conformalize the initial interval instead of recalibrating it locally (DRF-PI)?
# Paper output: figures/conf_examples.pdf (Figure 3).
# Reads results/sim_paper_grf_n300.Rdata and results/openml_paper_grf.Rdata, so run
# simulations/03_simulations.R and openml/04_openml.R first. 
########################################

library(data.table)
library(ggplot2)
library(patchwork)

target     <- 0.90
main_n     <- 300
axis_break <- 0.85
squeeze    <- 0.10
sem <- function(x) sd(x) / sqrt(length(x))

# ---- which columns to draw in the main figure ----
show_sim      <- TRUE      
make_appendix <- FALSE     
openml_sets <- c("Auction verification" = "auction.verification",
                 "Grid stability"       = "grid.stability",
                 "Red wine"             = "red.wine")

# ---- common method names used in the figure ----
# The keys in `meth` are internal: they follow the names in the results files and are never shown.
#   "DRF-PI"           the initial interval (Step 1 only)
#   "DRF-PI-CF-half"   the initial interval, conformalized on half of the calibration set
#   "DRF-PI+"          DRF-PI as the paper defines it (Steps 1 and 2)
# The names shown in the legend are in `meth_lab`; the paper has one method, DRF-PI.
meth <- c(drf  = "DRF-PI",
          half = "DRF-PI-CF-half",
          full = "DRF-PI-CF-2n",
          plus = "DRF-PI+")
meth_lab <- c("Initial interval",
              "Conformalized (half split)",
              "Conformalized (n extra)",
              "DRF-PI")
names(meth_lab) <- meth
# conformalized variants in reds; avoid teal (split conformal) and orange/gold (Local, CQR)
c_conf  <- "#D1345B"
c_conf2 <- "#F28CA6"   # lighter red: same idea, more data
pal <- setNames(c("#A14DCB", c_conf, c_conf2, "#4B1D72"), meth)

# Names in each results file -> the common names above.
# Both files use the same method names (checked against the files on 2026-12-08).
# The simulation file also has "DRF-PI-conf2" and both have "DRF-PI-oob"; neither is drawn here.
# "DRF-PI-conf" is the half-split variant of the caption (DRF on half of D_cal, CQR step on the
# other half; method_drf_conf in R/methods.R), not "DRF-PI-conf2" (n extra points).
ox_map  <- c("DRF-PI" = "DRF-PI", "DRF-PI-conf" = "DRF-PI-CF-half", "DRF-PI+" = "DRF-PI+")
sim_map <- c("DRF-PI" = "DRF-PI", "DRF-PI-conf" = "DRF-PI-CF-half",
             "DRF-PI-conf2" = "DRF-PI-CF-2n", "DRF-PI+" = "DRF-PI+")

# ---- two-group data: one row per method x run x bin; columns method, run, bin, mid, cov, width ----
load_sim <- function() {
  f <- sprintf("results/sim_paper_grf_n%d.Rdata", main_n)
  e <- new.env(); load(f, envir = e)
  pw <- as.data.table(e$pointwise); rm(e)
  avail <- sort(unique(pw[simulation == "Two-Group" & base == "lasso", method]))
  miss  <- setdiff(names(sim_map), avail)
  if (length(miss)) stop("sim_map names not in the sim results: ", paste(miss, collapse = ", "),
                         "\nAvailable: ", paste(avail, collapse = ", "))
  pw <- pw[simulation == "Two-Group" & base == "lasso" & method %in% names(sim_map),
           .(method, run, X1, cond_cov, width)]
  pw[, method := sim_map[method]]
  pw[, w_fin := fifelse(is.finite(width), width, NA_real_)]
  x1_breaks <- c(-Inf, qnorm(seq(0.1, 0.8, 0.1)), 1, 1.5, Inf)   # as in make_sim_bases_figure.R
  pw[, bin := cut(X1, x1_breaks, labels = FALSE)]
  pw[!is.na(bin), .(cov = mean(cond_cov), width = mean(w_fin, na.rm = TRUE), mid = mean(X1)),
     by = .(method, run, bin)]
}

# ---- OpenML data from results/openml_paper_grf.Rdata ----
# Test points are grouped into deciles of the lasso prediction `mu`, within each split's test set.
ox_cache <- new.env()
openml_pointwise <- function() {
  if (is.null(ox_cache$pw)) {
    e <- new.env(); load("results/openml_paper_grf.Rdata", envir = e)
    ox_cache$pw <- as.data.table(e$pointwise)[base == "lasso" & method %in% names(ox_map)]
    rm(e)
  }
  ox_cache$pw
}
all_datasets <- function() sort(unique(openml_pointwise()$dataset))
resolve_dataset <- function(pattern) {          # a regular expression -> exactly one dataset name
  nm <- grep(pattern, all_datasets(), ignore.case = TRUE, value = TRUE)
  if (length(nm) != 1)
    stop("'", pattern, "' matches ", length(nm), " datasets (need 1). Datasets in the results: ",
         paste(all_datasets(), collapse = ", "))
  nm
}
load_openml <- function(ds) {                   # ds: exact dataset name
  pw <- copy(openml_pointwise()[dataset == ds])
  pw[, method := ox_map[method]]
  pw[, bin := cut(mu, quantile(mu, 0:10 / 10), include.lowest = TRUE, labels = FALSE), by = .(run, method)]
  pw[, w_fin := fifelse(is.finite(width), width, NA_real_)]
  pw[, .(cov = mean(covered), width = mean(w_fin, na.rm = TRUE), mid = mean(bin)),
     by = .(method, run, bin)]
}
openml_spec <- function(ds)
  list(data = local({ d <- ds; function() load_openml(d) }), minority = FALSE,
       xlab = "Lasso decile", xbreaks = c(1, 3, 5, 7, 9))
pretty_name <- function(x) { x <- gsub("[_]+", " ", x); paste0(toupper(substring(x, 1, 1)), substring(x, 2)) }

# ---- summarise over runs / splits ----
summarise_runs <- function(b) {
  b[method %in% meth, .(mid = mean(mid), cov = mean(cov), cov_se = sem(cov),
                        width = mean(width), width_se = sem(width)),
    by = .(method, bin)]
}
to_long <- function(s, panel) {
  s[, below := !is.na(cov_se) & cov + 1.96 * cov_se < target]   # coverage clearly below the target
  l <- rbind(s[, .(panel = panel, method, mid, meas = "cov",   value = cov,   se = cov_se,   below)],
             s[, .(panel = panel, method, mid, meas = "width", value = width, se = width_se, below)])
  l[, method := factor(method, levels = meth)]
  l
}

# ---- styling ----
body_font <- "Source Sans 3"; fam_body <- "sans"
ok <- tryCatch({ sysfonts::font_add_google(body_font, "body"); showtext::showtext_auto(); TRUE },
               error = function(e) FALSE)
if (ok) fam_body <- "body"
ink <- "#2B2B2B"; base_pt <- 12.5; width_bg <- "#F7F4EC"
fig_w <- 8      # inches, as in the other figures, so the text is the same size once scaled to the page
broken_trans <- function(at, by) scales::trans_new(
  "broken",
  transform = function(y) ifelse(y >= at, y, at - (at - y) * by),
  inverse   = function(z) ifelse(z >= at, z, at - (at - z) / by))
theme_paper <- theme_minimal(base_size = base_pt, base_family = fam_body) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = "grey30"),
        panel.grid = element_blank(), panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.4),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(size = base_pt + 1, face = "bold", hjust = 0, colour = ink, margin = margin(t = 2, b = 6)),
        plot.title.position = "plot", legend.position = "bottom", legend.title = element_blank(),
        legend.key.width = unit(18, "pt"), plot.margin = margin(8, 10, 8, 8))

# ---- one figure: `specs` is a named list (name = panel title) of list(data, minority, xlab, xbreaks) ----
# per_block columns per block; each block is a coverage row over a width row.
make_figure <- function(specs, file, per_block, height) {
  long <- rbindlist(lapply(names(specs), function(id) to_long(summarise_runs(specs[[id]]$data()), id)))
  # coverage rows share one y-range (and one broken axis) across the panels of this figure
  cv  <- long[meas == "cov"]
  lo  <- min(cv$value - 1.96 * cv$se, na.rm = TRUE)
  hi  <- max(cv$value + 1.96 * cv$se, na.rm = TRUE)
  brk <- if (lo < axis_break) axis_break else NULL
  floor_y <- floor(lo * 10) / 10
  cov_ylim <- c(floor_y, min(1, hi))
  
  panel <- function(pn, m, title = NULL, xlab = NULL, ylab = NULL, minority = FALSE,
                    xbreaks = waiver(), show_legend = FALSE) {
    d <- long[panel == pn & meas == m]
    g <- ggplot(d, aes(mid, value, colour = method))
    if (m == "cov" && !is.null(brk))
      g <- g + annotate("rect", xmin = -Inf, xmax = Inf, ymin = floor_y, ymax = brk, fill = "grey93") +
      geom_hline(yintercept = brk, colour = "white", linewidth = 0.9)
    if (minority)
      g <- g + annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey93") +
      geom_vline(xintercept = 1, colour = "#666666", linetype = "dashed")
    if (m == "cov") g <- g + geom_hline(yintercept = target, linetype = 2, colour = "grey40")
    
    g <- g +
      geom_ribbon(aes(ymin = value - 1.96 * se, ymax = value + 1.96 * se, fill = method),
                  alpha = 0.12, colour = NA, show.legend = FALSE) +
      geom_line(aes(linewidth = method == "DRF-PI+")) +   # internal key: DRF-PI (Steps 1 and 2) is drawn thicker
      scale_linewidth_manual(values = c("TRUE" = 1.1, "FALSE" = 0.55), guide = "none") +
      geom_point(aes(shape = "other"), size = 0.8) +
      geom_point(data = d[below == TRUE], aes(shape = "below"), fill = "white", size = 1.5, stroke = 0.6,
                 show.legend = c(colour = FALSE, shape = TRUE)) +
      scale_shape_manual(NULL, values = c(other = 19, below = 21), breaks = c("below", "other"),
                         limits = c("below", "other"), drop = FALSE,
                         labels = c(below = "coverage below 90% (by more than 1.96 standard errors over runs)",
                                    other = "otherwise"),
                         # guide = guide_legend(order = 2, override.aes = list(size = 1.8, colour = "grey25",
                         #                                                     fill = "white", stroke = 0.6))
                         guide = "none"
                         ) +
      scale_colour_manual(values = pal, labels = meth_lab, limits = meth, drop = FALSE,
                          breaks = meth[c("drf", "plus", "half", "full")]) +
      scale_fill_manual(values = pal) +
      guides(colour = guide_legend(order = 1, nrow = 1, byrow = TRUE,
                                   override.aes = list(linewidth = c(0.55, 1.1, 0.55, 0.55)))) +
      scale_x_continuous(breaks = xbreaks) +
      labs(title = title, x = xlab, y = ylab) + theme_paper +
      theme(plot.margin = if (m == "cov") margin(8, 10, 3, 8) else margin(3, 10, 8, 8),   # as in make_sim_bases_figure.R
            legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
    if (m == "cov") {
      g <- g + theme(axis.text.x = element_blank())
      g <- g + (if (!is.null(brk))
        scale_y_continuous(trans = broken_trans(brk, squeeze), limits = cov_ylim,
                           breaks = seq(brk, 1, by = 0.05))
        else scale_y_continuous(limits = cov_ylim))
    } else {
      g <- g + theme(panel.background = element_rect(fill = width_bg, colour = NA))
    }
    
    if (!show_legend) g <- g + guides(colour = "none", shape = "none")
    g
  }
  
  ids <- names(specs)
  parts <- list(); hts <- numeric()
  for (grp in split(ids, ceiling(seq_along(ids) / per_block))) {
    pad <- rep(list(plot_spacer()), per_block - length(grp))
    cov_p <- lapply(seq_along(grp), function(i)
      panel(grp[i], "cov", title = grp[i], ylab = if (i == 1) "Coverage" else NULL,
            minority = specs[[grp[i]]]$minority, xbreaks = specs[[grp[i]]]$xbreaks,
            show_legend = grp[i] == ids[1]))
    wid_p <- lapply(seq_along(grp), function(i)
      panel(grp[i], "width", xlab = specs[[grp[i]]]$xlab, ylab = if (i == 1) "Width" else NULL,
            minority = specs[[grp[i]]]$minority, xbreaks = specs[[grp[i]]]$xbreaks))
    parts <- c(parts, cov_p, pad, wid_p, pad)
    hts <- c(hts, 1, 0.85)
  }
  fig <- wrap_plots(parts, ncol = per_block, heights = hts, guides = "collect") &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(4, "pt"))
  dir.create("figures", showWarnings = FALSE)
  ggsave(file.path("figures", file), fig, width = fig_w, height = height, bg = "white")
  cat("Wrote", file.path("figures", file), "\n")
  invisible(fig)
}

# ---- main figure ----
main_ds <- vapply(openml_sets, resolve_dataset, character(1))
specs <- list()
if (show_sim)
  specs[["Two-group example"]] <- list(data = load_sim, minority = TRUE,
                                       xlab = expression("Bin of " * X[1] * " (midpoint)"), xbreaks = waiver())
for (nm in names(main_ds)) specs[[nm]] <- openml_spec(main_ds[[nm]])
make_figure(specs, "conf_examples.pdf", per_block = length(specs), height = 3.6)

# ---- appendix: every other dataset, six per figure ----
if (make_appendix) {
  rest <- setdiff(all_datasets(), main_ds)
  chunks <- split(rest, ceiling(seq_along(rest) / 6))
  for (i in seq_along(chunks)) {
    sp <- setNames(lapply(chunks[[i]], openml_spec), pretty_name(chunks[[i]]))
    make_figure(sp, sprintf("conf_examples_appendix_%d.pdf", i), per_block = 3,
                height = if (length(chunks[[i]]) > 3) 8 else 4.6)
  }
}