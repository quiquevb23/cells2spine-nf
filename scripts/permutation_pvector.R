#!/usr/bin/env Rscript
# Permutation calibration of the maSigPro p.vector step (expression).
#
# Why: maSigPro with counts = TRUE fits a negative-binomial GLM with a FIXED theta (default 10)
# and tests it with a likelihood-ratio chi-square against an intercept-only model. Nothing in
# the test estimates gene-wise dispersion, so it need not be calibrated. In the sensitivity
# analysis the 12-sample runs return more significant genes than the 15-sample run. Shuffling
# the time / group labels destroys every real effect, so any gene called after a shuffle is a
# false positive by construction. Comparing the number of such calls between the 15-sample set
# and the 12-sample sets shows whether the calibration depends on the sample set.
#
# Only p.vector is run (no T.fit / get.siggenes), on the tmm_cpm.tsv that the corresponding
# maSigPro run already wrote (rounded exactly as the pipeline does), so each run takes about as
# long as the p.vector step of the real analysis.
#
# Per sample set (one call; sets are meant to be array tasks):
#   Rscript scripts/permutation_pvector.R --name full \
#       --tmm_dir results/singleinput_full/timecourse/masigpro_expression \
#       --sample_metadata assets/configs/samplesheet_l3_full.csv \
#       --baseline_group healthy --group_order SCI,bPAC \
#       --nperm 10 --cores 4 --outdir results/permutation_pvector
# --variant nb_fixed (default, = pipeline) | nb_est (theta from edgeR common dispersion) |
# gaussian (log2(CPM+1), F test). Use a different --outdir per variant: the summary pools
# every CSV in a folder.
# Then summarise all sets:
#   Rscript scripts/permutation_pvector.R --summarize results/permutation_pvector
#
# Output <outdir>/<name>.csv: set, area, perm (0 = real labels), n_genes, n_fdr (genes with
# BH-adjusted p < Q), frac_p05 (share of genes with raw p < 0.05; 0.05 if calibrated, and
# under permutation every excess is false positive signal).

suppressPackageStartupMessages({
  library(optparse)
  library(parallel)
})

.this_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})

option_list <- list(
  make_option("--name", type = "character", default = "", help = "label of this sample set"),
  make_option("--tmm_dir", type = "character", default = "",
              help = "masigpro_expression folder of that run (has <area>/tmm_cpm.tsv)"),
  make_option("--sample_metadata", type = "character", default = "",
              help = "CSV with sample, condition, time, group (the samplesheet works)"),
  make_option("--baseline_group", type = "character", default = ""),
  make_option("--group_order", type = "character", default = ""),
  make_option("--areas", type = "character", default = "Dorsal_gm,Medial_gm,Ventral_gm"),
  make_option("--degree", type = "integer", default = 2),
  make_option("--Q", type = "double", default = 0.05),
  make_option("--variant", type = "character", default = "nb_fixed",
              help = paste("nb_fixed: NB GLM, theta fixed (--theta, pipeline default 10);",
                           "nb_est: NB GLM, theta = 1/common dispersion estimated by edgeR on the",
                           "real labels; gaussian: log2(CPM+1), F test (counts = FALSE)")),
  make_option("--theta", type = "double", default = 10, help = "theta for nb_fixed"),
  make_option("--nperm", type = "integer", default = 10),
  make_option("--seed", type = "integer", default = 1),
  make_option("--cores", type = "integer", default = 1),
  make_option("--outdir", type = "character", default = "results/permutation_pvector"),
  make_option("--summarize", type = "character", default = "",
              help = "folder with the per-set CSVs: print the comparison and exit")
)
opt <- parse_args(OptionParser(option_list = option_list))

# ---------------------------------------------------------------- summary mode
if (nzchar(opt$summarize)) {
  files <- list.files(opt$summarize, pattern = "\\.csv$", full.names = TRUE)
  files <- files[basename(files) != "summary.csv"]
  if (!length(files)) stop("no CSV files in ", opt$summarize)
  df <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  df$type <- ifelse(grepl("^draw_", df$set), "random_draws", df$set)
  obs <- df[df$perm == 0, ]
  per <- df[df$perm > 0, ]
  cat("\nObserved (real labels) vs permuted (labels shuffled; every call is a false positive)\n")
  cat("n_fdr = genes with BH-adjusted p < Q; frac_p05 = share of genes with raw p < 0.05 (0.05 if calibrated)\n\n")
  agg <- function(d) data.frame(
    n_sets = length(unique(d$set)),
    obs_n_fdr = round(mean(d$n_fdr[d$perm == 0]), 1),
    perm_n_fdr_mean = round(mean(d$n_fdr[d$perm > 0]), 1),
    perm_n_fdr_min = min(d$n_fdr[d$perm > 0]),
    perm_n_fdr_max = max(d$n_fdr[d$perm > 0]),
    obs_frac_p05 = round(mean(d$frac_p05[d$perm == 0]), 3),
    perm_frac_p05 = round(mean(d$frac_p05[d$perm > 0]), 3))
  keys <- unique(df[, c("type", "area")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    d <- df[df$type == keys$type[i] & df$area == keys$area[i], ]
    cbind(type = keys$type[i], area = keys$area[i], agg(d))
  }))
  out <- out[order(out$area, out$type), ]
  print(out, row.names = FALSE)
  write.csv(out, file.path(opt$summarize, "summary.csv"), row.names = FALSE)
  cat("\nwritten", file.path(opt$summarize, "summary.csv"), "\n")
  quit(save = "no", status = 0)
}

# ---------------------------------------------------------------- run mode
if (!nzchar(opt$name) || !nzchar(opt$tmm_dir) || !nzchar(opt$sample_metadata))
  stop("--name, --tmm_dir and --sample_metadata are required")

suppressPackageStartupMessages(library(maSigPro))
source(file.path(.this_dir, "..", "bin", "masigpro_utils.R"))   # read_meta, build_design

meta <- read_meta(opt$sample_metadata)
group_order <- split_arg(opt$group_order)
areas <- split_arg(opt$areas)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

read_tmm <- function(path) {
  x <- read.table(path, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                  stringsAsFactors = FALSE)
  as.matrix(x)
}

# theta for the nb_est variant: 1 / edgeR common dispersion, fitted ONCE per area on the real
# labels (this is what a pipeline fix would do) and reused for every permutation
estimate_theta <- function(mat, m) {
  suppressPackageStartupMessages(library(edgeR))
  d <- build_design(m, opt$baseline_group, group_order, opt$degree)
  if (!is.null(d$skip)) stop("cannot build the real design for the dispersion estimate")
  mm <- mat[, rownames(d$design$dis), drop = FALSE]
  X <- cbind(`(Intercept)` = 1, as.matrix(d$design$dis))
  y <- DGEList(counts = mm)                      # input is already TMM-normalised CPM
  y <- estimateGLMCommonDisp(y, X)
  max(0.5, min(1000, 1 / y$common.dispersion))
}

# one p.vector run; labels = data.frame(time, group) assigned to the columns of mat
one_run <- function(mat, m, theta) {
  d <- build_design(m, opt$baseline_group, group_order, opt$degree)
  if (!is.null(d$skip)) return(c(n_fdr = NA_real_, frac_p05 = NA_real_))
  mm <- mat[, rownames(d$design$dis), drop = FALSE]
  fit <- tryCatch(
    if (opt$variant == "gaussian")
      p.vector(mm, d$design, Q = opt$Q, MT.adjust = "BH", counts = FALSE, min.obs = min(6, ncol(mm)))
    else
      p.vector(mm, d$design, Q = opt$Q, MT.adjust = "BH", counts = TRUE, theta = theta,
               min.obs = min(6, ncol(mm))),
    error = function(e) NULL)
  if (is.null(fit)) return(c(n_fdr = NA_real_, frac_p05 = NA_real_))
  pv <- as.numeric(fit$p.vector)
  c(n_fdr = as.numeric(fit$i), frac_p05 = mean(pv < 0.05, na.rm = TRUE))
}

if (!opt$variant %in% c("nb_fixed", "nb_est", "gaussian"))
  stop("--variant must be nb_fixed, nb_est or gaussian")
set.seed(opt$seed)
rows <- list()
for (a in areas) {
  f <- file.path(opt$tmm_dir, a, "tmm_cpm.tsv")
  if (!file.exists(f)) { message("[skip] ", a, ": no ", f); next }
  raw <- read_tmm(f)
  mat <- round(raw)                              # same rounding as the pipeline (NB variants)
  if (opt$variant == "gaussian") mat <- log2(raw + 1)
  m <- meta[match(colnames(mat), meta$sample), ]
  if (anyNA(m$sample)) stop(a, ": columns of tmm_cpm.tsv not in the sample metadata: ",
                            paste(colnames(mat)[is.na(m$sample)], collapse = ", "))
  theta <- switch(opt$variant, nb_fixed = opt$theta,
                  nb_est = estimate_theta(round(raw), m), gaussian = NA_real_)
  cat(sprintf("[%s | %s | %s] %d genes x %d samples; theta = %s; %d permutations\n",
              opt$name, a, opt$variant, nrow(mat), ncol(mat), format(theta), opt$nperm))

  # permutations are drawn first (reproducible), then run in parallel
  perms <- c(list(seq_len(nrow(m))), replicate(opt$nperm, sample(nrow(m)), simplify = FALSE))
  res <- mclapply(seq_along(perms), function(i) {
    mp <- m
    mp$time  <- m$time[perms[[i]]]
    mp$group <- m$group[perms[[i]]]
    one_run(mat, mp, theta)
  }, mc.cores = opt$cores)
  for (i in seq_along(res)) {
    r <- res[[i]]
    if (inherits(r, "try-error") || is.null(r)) r <- c(n_fdr = NA_real_, frac_p05 = NA_real_)
    rows[[length(rows) + 1]] <- data.frame(set = opt$name, area = a, perm = i - 1,
                                           variant = opt$variant, theta = theta,
                                           n_genes = nrow(mat), n_fdr = r[["n_fdr"]],
                                           frac_p05 = r[["frac_p05"]])
  }
}
out <- do.call(rbind, rows)
write.csv(out, file.path(opt$outdir, paste0(opt$name, ".csv")), row.names = FALSE)
print(out, row.names = FALSE)
