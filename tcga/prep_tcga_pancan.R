########################################
# TCGA pan-cancer data for 05_tcga.Rmd (run once).
#
# Input (UCSC Xena, TCGA Pan-Cancer Atlas hub), downloaded into data/tcga_pancan/
# on the first run:
#   expression.xena.gz  EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz:
#                       batch-corrected RSEM, log2(x + 1); genes x samples
#   phenotype.tsv.gz    TCGA_phenotype_denseDataOnlyDownload.tsv.gz: sample type
#                       and primary disease per sample
#
# Output: data/tcga_pancan/pancan_<TARGET>_p<N>.rds, a list with
#   y        expression of the target gene
#   X        the N_GENES most variable other genes (chosen without looking at y),
#            or ALL other genes with no missing values if N_GENES is "all"
#            or >= the number of available genes
#   cancer   primary disease of each sample
#   sample   TCGA sample barcode
#
# Usage, from the repository root:  Rscript tcga/prep_tcga_pancan.R [TARGET] [N_GENES|all]
#   e.g. Rscript tcga/prep_tcga_pancan.R BRCA1 all
########################################

suppressPackageStartupMessages(library(data.table))

args    <- commandArgs(trailingOnly = TRUE)
target  <- if (length(args) >= 1) args[1] else "MLH1"
n_arg   <- if (length(args) >= 2) args[2] else "2000"
use_all <- tolower(n_arg) == "all"
n_genes <- if (use_all) Inf else as.numeric(n_arg)
dir     <- "data/tcga_pancan"

# ---- download once (about 330 MB) ----
hub <- "https://tcga-pancan-atlas-hub.s3.us-east-1.amazonaws.com/download/"
files <- c("expression.xena.gz" = "EB%2B%2BAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz",
           "phenotype.tsv.gz"   = "TCGA_phenotype_denseDataOnlyDownload.tsv.gz")
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = 3600)
for (f in names(files)) if (!file.exists(file.path(dir, f)))
  download.file(paste0(hub, files[[f]]), file.path(dir, f), mode = "wb")

# ---- phenotype: primary tumours only (one sample per tumour) ----
# (9,701 of the 10,593 primary tumours in the phenotype file have expression data)
ph <- fread(file.path(dir, "phenotype.tsv.gz"))
setnames(ph, c("sample", "sample_type_id", "sample_type", "cancer"))
ph <- ph[sample_type == "Primary Tumor" & cancer != ""]

# ---- expression: genes x samples -> samples x genes ----
ex <- fread(file.path(dir, "expression.xena.gz"))
genes <- ex$sample
keep_s <- intersect(names(ex)[-1], ph$sample)
X <- t(as.matrix(ex[, ..keep_s]))
colnames(X) <- genes
rm(ex); invisible(gc())
cat(sprintf("%d primary tumours x %d genes\n", nrow(X), ncol(X)))

# genes with missing values (not measured on every platform) are dropped
X <- X[, colSums(is.na(X)) == 0]
cat(sprintf("%d genes with no missing values\n", ncol(X)))
stopifnot(target %in% colnames(X))
y <- X[, target]

# other genes: all of them, or the n_genes most variable (y is not used to choose them)
others <- colnames(X)[colnames(X) != target]
if (n_genes < length(others)) {
  v   <- apply(X[, others], 2, var)
  top <- names(sort(v, decreasing = TRUE))[seq_len(n_genes)]
} else {
  top <- others
}
X <- X[, top, drop = FALSE]

cancer <- ph[match(rownames(X), sample), cancer]
out <- list(y = y, X = X, cancer = cancer, sample = rownames(X),
            target = target, source = "UCSC Xena TCGA Pan-Cancer Atlas, EB++AdjustPANCAN RNASeqV2 log2(x+1)")
tag <- if (n_genes >= length(others)) "all" else as.character(ncol(X))
f <- file.path(dir, sprintf("pancan_%s_p%s.rds", target, tag))
saveRDS(out, f)
cat(sprintf("saved %s: n = %d, p = %d, %d cancer types\n", f, nrow(X), ncol(X), uniqueN(cancer)))
print(sort(table(cancer), decreasing = TRUE))