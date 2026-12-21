#!/usr/bin/env Rscript
# Permutation calibration (and spike-in power check) of the maSigPro p.vector step (expression).
#
# Why: maSigPro with counts = TRUE fits a negative-binomial GLM with a FIXED theta (default 10)
# and tests it with a likelihood-ratio chi-square against an intercept-only model. Nothing in
# the test estimates gene-wise dispersion, so it need not be calibrated. In the sensitivity
# analysis the 12-sample runs return more significant genes than the 15-sample run. Shuffling
# the time / group labels destroys every real effect, so any gene called after a shuffle is a
# false positive by construction. Comparing the number of such calls between the 15-sample set
# and the 12-sample sets shows whether the calibration depends on the sample set.
#
# Only the global test is run (no T.fit / get.siggenes, i.e. no alfa / R2 filters), on the
# tmm_cpm.tsv (and pseudobulk_counts.tsv for the edgeR variants) that the corresponding
# maSigPro run already wrote.
#
# Variants (--variant):
#   nb_fixed  maSigPro p.vector, NB GLM, theta fixed (--theta, pipeline default 10), chi-square LRT
#   nb_est    same, theta = 1/common dispersion estimated by edgeR on the real labels
#   nb_f      same fit as nb_fixed; the chi-square p-value is converted to the F-test p-value
#             pf(stat / k, k, n - k - 1) (k = tested coefficients), i.e. the deviance difference scaled by
#             the Pearson dispersion (est. on n - k - 1 residual df) is compared to an F, not a chi-square
#   gaussian  maSigPro p.vector on log2(CPM+1), F test (counts = FALSE)
#   edger_lrt edgeR glmFit + glmLRT on raw pseudobulk counts (TMM), trended dispersion, chi-square LRT
#   edger_ql  edgeR glmQLFit(robust) + glmQLFTest, same counts / design / dispersion, F test with
#             gene-wise quasi-likelihood dispersion
# edger_lrt vs edger_ql isolates the test statistic (asymptotic chi-square vs small-sample F);
# everything else (counts, normalisation, design matrix, trended dispersion) is identical.
#
# Direct tests of the question the time course is used for (bPAC vs SCI, no filter step): a
# JOINT test that the series-difference coefficients (columns "TimexbPAC", "Time2xbPAC", i.e. the
# non-reference series) are all zero, 2 df with 3 timepoints (bPAC = SCI at every timepoint), BH across genes:
#   diff_edger_ql  edgeR glmQLFit(robust) + glmQLFTest on the difference coefficients only
#   diff_nb_f      maSigPro's NB GLM (theta fixed, as p.vector) full vs reduced (difference terms dropped),
#                  F = (deviance difference / q) / Pearson dispersion of the full model, F(q, n - rank)
# The matching null is --shuffle within_time (group labels shuffled only among the non-baseline samples
# of the same time point; time and baseline fixed), because a joint shuffle also destroys the shared
# injury effect. perm 0 (real labels) n_fdr = number of genes called bPAC vs SCI by that test.
# Power: --spike_type diff multiplies the spiked genes by 2^--spike_lfc in the (post-shuffle) non-reference
# series samples after the baseline, i.e. a known bPAC-vs-SCI difference at every timepoint.
#
# Spike-in power control (--spike_n > 0, permuted labels only): after each shuffle a random set
# of --spike_n genes (mean CPM >= --spike_min_cpm) gets a known monotone time effect of
# --spike_lfc log2 fold change at the last timepoint (linear in time, same in every non-baseline
# series). On top of the shuffled data this is the only real signal, so the share of spiked genes
# called (power) and the number of non-spiked genes called (false positives) are known exactly.
#
# Per sample set (one call; sets are meant to be array tasks):
#   Rscript scripts/permutation_pvector.R --name full \
#       --tmm_dir results/singleinput_full/timecourse/masigpro_expression \
#       --sample_metadata assets/configs/samplesheet_l3_full.csv \
#       --baseline_group healthy --group_order SCI,bPAC \
#       --nperm 10 --cores 4 --outdir results/permutation_pvector
# Use a different --outdir per variant / spike setting: the summary pools every CSV in a folder.
# Then summarise all sets:
#   Rscript scripts/permutation_pvector.R --summarize results/permutation_pvector
#
# Tail of the null: use many shuffles for the edgeR variants (fast), e.g. --nperm 1000. The summary
# prints perm_frac_any_hit (should be <= Q) and writes outlier_shuffles.csv (shuffled labels of the
# shuffles with >= --outlier_min hits) so they can be traced to sample structure.
# Output <outdir>/<name>.csv: set, area, perm (0 = real labels), variant, theta, n_genes, n_fdr
# (genes with BH-adjusted p < Q), frac_p05 (share of genes with raw p < 0.05; 0.05 if calibrated),
# spike_n, spike_lfc, n_spiked_called, n_fdr_nonspiked (spike columns only filled when spiking), n_overlap (samples that kept their real group+time),
# assign (shuffled sample:group:time labels).

suppressPackageStartupMessages({
  library(optparse)
  library(parallel)
})

.this_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})

VARIANTS <- c("nb_fixed", "nb_est", "nb_f", "gaussian", "edger_lrt", "edger_ql", "diff_edger_ql", "diff_nb_f")

option_list <- list(
  make_option("--name", type = "character", default = "", help = "label of this sample set"),
  make_option("--tmm_dir", type = "character", default = "",
              help = "masigpro_expression folder of that run (has <area>/tmm_cpm.tsv, pseudobulk_counts.tsv)"),
  make_option("--sample_metadata", type = "character", default = "",
              help = "CSV with sample, condition, time, group (the samplesheet works)"),
  make_option("--baseline_group", type = "character", default = ""),
  make_option("--group_order", type = "character", default = ""),
  make_option("--areas", type = "character", default = "Dorsal_gm,Medial_gm,Ventral_gm"),
  make_option("--degree", type = "integer", default = 2),
  make_option("--Q", type = "double", default = 0.05),
  make_option("--variant", type = "character", default = "nb_fixed",
              help = paste(VARIANTS, collapse = " | ")),
  make_option("--theta", type = "double", default = 10, help = "theta for nb_fixed"),
  make_option("--spike_n", type = "integer", default = 0,
              help = "number of genes given a known time effect after each shuffle (0 = off)"),
  make_option("--spike_lfc", type = "double", default = 1,
              help = "log2 fold change of the spiked genes at the last timepoint"),
  make_option("--spike_min_cpm", type = "double", default = 5,
              help = "only genes with mean CPM >= this can be spiked"),
  make_option("--nperm", type = "integer", default = 10),
  make_option("--shuffle", type = "character", default = "joint",
              help = paste("joint = time and group shuffled together (null for every term) |",
                           "within_time = group labels shuffled among the non-baseline samples of the same time",
                           "(null for the series-difference terms; use with the diff_* variants)")),
  make_option("--spike_type", type = "character", default = "time",
              help = "time = monotone time effect in every non-baseline series | diff = bPAC-vs-SCI difference only"),
  make_option("--seed", type = "integer", default = 1),
  make_option("--cores", type = "integer", default = 1),
  make_option("--outdir", type = "character", default = "results/permutation_pvector"),
  make_option("--outlier_min", type = "integer", default = 100,
              help = "summary mode: list shuffles with at least this many FDR hits"),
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
  spiked <- "spike_n" %in% names(df) && any(df$spike_n > 0, na.rm = TRUE)
  cat("\nObserved (real labels) vs permuted (labels shuffled; every call is a false positive)\n")
  cat("n_fdr = genes with BH-adjusted p < Q; frac_p05 = share of genes with raw p < 0.05 (0.05 if calibrated)\n")
  if (spiked)
    cat("Spike-in: perm_n_fdr counts spiked + non-spiked calls; power = share of spiked genes called;",
        "fp_nonspiked = non-spiked genes called (false positives)\n")
  cat("\n")
  agg <- function(d) {
    o <- data.frame(
      n_sets = length(unique(d$set)),
      obs_n_fdr = round(mean(d$n_fdr[d$perm == 0]), 1),
      perm_n_fdr_mean = round(mean(d$n_fdr[d$perm > 0]), 1),
      perm_n_fdr_min = min(d$n_fdr[d$perm > 0]),
      perm_n_fdr_median = median(d$n_fdr[d$perm > 0]),
      perm_n_fdr_q95 = unname(quantile(d$n_fdr[d$perm > 0], 0.95, na.rm = TRUE)),
      perm_n_fdr_max = max(d$n_fdr[d$perm > 0]),
      n_perm = sum(d$perm > 0 & !is.na(d$n_fdr)),
      # under a calibrated BH, P(>= 1 FDR hit) on a complete null should be <= Q (0.05)
      perm_frac_any_hit = round(mean(d$n_fdr[d$perm > 0] >= 1, na.rm = TRUE), 3),
      perm_frac_ge100 = round(mean(d$n_fdr[d$perm > 0] >= 100, na.rm = TRUE), 3),
      obs_frac_p05 = round(mean(d$frac_p05[d$perm == 0]), 3),
      perm_frac_p05 = round(mean(d$frac_p05[d$perm > 0]), 3))
    if (spiked) {
      p <- d[d$perm > 0, ]
      o$power <- round(mean(p$n_spiked_called / p$spike_n), 3)
      o$fp_nonspiked_mean <- round(mean(p$n_fdr_nonspiked), 1)
    }
    o
  }
  keys <- unique(df[, c("type", "area")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    d <- df[df$type == keys$type[i] & df$area == keys$area[i], ]
    cbind(type = keys$type[i], area = keys$area[i], agg(d))
  }))
  out <- out[order(out$area, out$type), ]
  print(out, row.names = FALSE)
  write.csv(out, file.path(opt$summarize, "summary.csv"), row.names = FALSE)
  cat("\nwritten", file.path(opt$summarize, "summary.csv"), "\n")
  # outlier shuffles (>= --outlier_min FDR hits): who is in which shuffled group, and how many
  # samples kept their real label. n_overlap near 15 would mean real signal leaked in.
  if ("assign" %in% names(df)) {
    ol <- df[df$perm > 0 & !is.na(df$n_fdr) & df$n_fdr >= opt$outlier_min, ]
    if (nrow(ol)) {
      ol <- ol[order(-ol$n_fdr), c("set", "area", "variant", "perm", "n_fdr", "n_overlap", "assign")]
      cat(sprintf("\nOutlier shuffles (n_fdr >= %d): %d\n", opt$outlier_min, nrow(ol)))
      write.csv(ol, file.path(opt$summarize, "outlier_shuffles.csv"), row.names = FALSE)
      print(ol[, c("set", "area", "variant", "perm", "n_fdr", "n_overlap")], row.names = FALSE)
      cat("written", file.path(opt$summarize, "outlier_shuffles.csv"), "(has the full assignment)\n")
    } else cat(sprintf("\nNo shuffle with >= %d FDR hits.\n", opt$outlier_min))
  }
  quit(save = "no", status = 0)
}

# ---------------------------------------------------------------- run mode
if (!nzchar(opt$name) || !nzchar(opt$tmm_dir) || !nzchar(opt$sample_metadata))
  stop("--name, --tmm_dir and --sample_metadata are required")
if (!opt$variant %in% VARIANTS)
  stop("--variant must be one of: ", paste(VARIANTS, collapse = ", "))

is_edger <- opt$variant %in% c("edger_lrt", "edger_ql", "diff_edger_ql")
if (!opt$shuffle %in% c("joint", "within_time")) stop("--shuffle must be joint or within_time")
if (!opt$spike_type %in% c("time", "diff")) stop("--spike_type must be time or diff")
suppressPackageStartupMessages(library(maSigPro))
if (opt$variant == "nb_est" || is_edger) suppressPackageStartupMessages(library(edgeR))
source(file.path(.this_dir, "..", "bin", "masigpro_utils.R"))   # read_meta, build_design

meta <- read_meta(opt$sample_metadata)
group_order <- split_arg(opt$group_order)
areas <- trimws(strsplit(opt$areas, ",")[[1]])   # literal folder names (split_arg() would drop ALL_SPOTS)
if (!length(areas) || !all(nzchar(areas))) stop("--areas is empty")
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

read_tab <- function(path) {
  x <- read.table(path, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                  stringsAsFactors = FALSE)
  as.matrix(x)
}

# theta for the nb_est variant: 1 / edgeR common dispersion, fitted ONCE per area on the real
# labels (this is what a pipeline fix would do) and reused for every permutation
estimate_theta <- function(mat, m) {
  d <- build_design(m, opt$baseline_group, group_order, opt$degree)
  if (!is.null(d$skip)) stop("cannot build the real design for the dispersion estimate")
  mm <- mat[, rownames(d$design$dis), drop = FALSE]
  X <- cbind(`(Intercept)` = 1, as.matrix(d$design$dis))
  y <- DGEList(counts = mm)                      # input is already TMM-normalised CPM
  y <- estimateGLMCommonDisp(y, X)
  max(0.5, min(1000, 1 / y$common.dispersion))
}

# known monotone time effect: multiply the spiked rows by 2^(lfc * scaled time), time of the
# (permuted) labels scaled to 0 (first timepoint) .. 1 (last)
spike_matrix <- function(M, genes, time, lfc) {
  ts <- (time - min(time)) / (max(time) - min(time))
  M[genes, ] <- sweep(M[genes, , drop = FALSE], 2, 2^(lfc * ts), `*`)
  M
}

# Columns of the maSigPro design that belong to the non-reference series (the difference terms)
diff_cols <- function(d) {
  oth <- d$series[-1]
  cn <- colnames(d$design$dis)
  out <- cn[vapply(cn, function(x) any(endsWith(x, oth)), logical(1))]
  if (!length(out)) stop("no series-difference columns in the design (need >= 2 non-baseline series)")
  out
}

# Known bPAC-vs-SCI difference: spiked genes x 2^lfc in the samples of the non-reference series
# (labels of the possibly permuted metadata m; baseline samples untouched)
apply_spike <- function(M, genes, m) {
  if (!length(genes)) return(M)
  if (opt$spike_type == "diff") {
    oth <- setdiff(unique(m$group), c(opt$baseline_group, group_order[1]))
    cols <- which(m$group %in% oth)
    M[genes, cols] <- M[genes, cols, drop = FALSE] * 2^opt$spike_lfc
    M
  } else spike_matrix(M, genes, m$time, opt$spike_lfc)
}

# Shuffle: index vector idx; sample i gets the (time, group) labels of sample idx[i]
shuffle_idx <- function(m) {
  if (opt$shuffle == "joint") return(sample(nrow(m)))
  idx <- seq_len(nrow(m))
  for (tt in unique(m$time)) {
    s <- which(m$time == tt & m$group != opt$baseline_group)
    if (length(s) > 1) idx[s] <- s[sample.int(length(s))]
  }
  idx
}

# diff_nb_f: per-gene NB GLM (theta fixed) full vs reduced, F test with the Pearson dispersion of the full model
nb_diff_F <- function(mm, d, theta) {
  Xf <- cbind(1, as.matrix(d$design$dis))
  dcn <- diff_cols(d)
  keep <- !(colnames(d$design$dis) %in% dcn)
  Xr <- Xf[, c(TRUE, keep), drop = FALSE]
  q <- qr(Xf)$rank - qr(Xr)$rank
  fam <- MASS::negative.binomial(theta)
  p <- apply(mm, 1, function(y) {
    f1 <- suppressWarnings(try(glm.fit(Xf, y, family = fam), silent = TRUE))
    f0 <- suppressWarnings(try(glm.fit(Xr, y, family = fam), silent = TRUE))
    if (inherits(f1, "try-error") || inherits(f0, "try-error") || !f1$converged || !f0$converged) return(NA_real_)
    phi <- sum(f1$weights * f1$residuals^2) / f1$df.residual
    if (!is.finite(phi) || phi <= 0) return(NA_real_)
    pf(max(f0$deviance - f1$deviance, 0) / q / phi, q, f1$df.residual, lower.tail = FALSE)
  })
  names(p) <- rownames(mm)
  p
}

# One test run. `src` is a list: cpm (genes x samples, TMM-CPM, unrounded), counts (raw pseudobulk
# counts, same genes/samples; edgeR variants) and normf (TMM factors); m carries the (possibly
# permuted) time / group labels; spike is NULL or a character vector of spiked gene names.
one_run <- function(src, m, theta, spike) {
  na <- c(n_fdr = NA_real_, frac_p05 = NA_real_, n_spiked_called = NA_real_,
          n_fdr_nonspiked = NA_real_)
  d <- build_design(m, opt$baseline_group, group_order, opt$degree)
  if (!is.null(d$skip)) return(na)
  smp <- rownames(d$design$dis)
  lfc <- opt$spike_lfc

  if (is_edger) {
    cnt <- src$counts
    cnt <- apply_spike(cnt, spike, m)
    cnt <- cnt[, smp, drop = FALSE]
    X <- cbind(`(Intercept)` = 1, as.matrix(d$design$dis))
    y <- DGEList(counts = cnt, norm.factors = src$normf[smp])
    y <- estimateDisp(y, X)
    p <- tryCatch({
      if (opt$variant == "diff_edger_ql") {
        fit <- glmQLFit(y, X, robust = TRUE)
        glmQLFTest(fit, coef = which(colnames(X) %in% diff_cols(d)))$table$PValue
      } else if (opt$variant == "edger_ql") {
        fit <- glmQLFit(y, X, robust = TRUE)
        glmQLFTest(fit, coef = 2:ncol(X))$table$PValue
      } else {
        fit <- glmFit(y, X, dispersion = y$trended.dispersion)
        glmLRT(fit, coef = 2:ncol(X))$table$PValue
      }
    }, error = function(e) { message("[edgeR error] ", conditionMessage(e)); NULL })
    if (is.null(p)) return(na)
    names(p) <- rownames(cnt)
    padj <- p.adjust(p, "BH")
    called <- names(p)[!is.na(padj) & padj < opt$Q]
    pv <- p
    n_fdr <- length(called)
  } else {
    M <- apply_spike(src$cpm, spike, m)
    mm <- if (opt$variant == "gaussian") log2(M + 1) else round(M)
    mm <- mm[, smp, drop = FALSE]
    if (opt$variant == "diff_nb_f") {
      pv <- nb_diff_F(mm, d, theta)
      padj <- p.adjust(pv, "BH")
      called <- names(pv)[!is.na(padj) & padj < opt$Q]
      return(c(n_fdr = length(called), frac_p05 = mean(pv < 0.05, na.rm = TRUE),
               n_spiked_called = if (length(spike)) sum(called %in% spike) else NA_real_,
               n_fdr_nonspiked = if (length(spike)) sum(!called %in% spike) else NA_real_))
    }
    fit <- tryCatch(
      if (opt$variant == "gaussian")
        p.vector(mm, d$design, Q = opt$Q, MT.adjust = "BH", counts = FALSE,
                 min.obs = min(6, ncol(mm)))
      else
        p.vector(mm, d$design, Q = opt$Q, MT.adjust = "BH", counts = TRUE, theta = theta,
                 min.obs = min(6, ncol(mm))),
      error = function(e) NULL)
    if (is.null(fit)) return(na)
    pv <- as.numeric(fit$p.vector)
    called <- rownames(fit$SELEC)
    if (is.null(called)) called <- character(0)
    n_fdr <- as.numeric(fit$i)      # maSigPro's own count of BH-significant genes
    if (opt$variant == "nb_f") {
      # anova(..., test = "Chisq") scaled the deviance difference by the Pearson dispersion
      # and compared it to chi-square(k). Same statistic, F reference distribution instead.
      k <- qr(cbind(1, as.matrix(d$design$dis)))$rank - 1   # tested df (design can be rank deficient)
      stat <- qchisq(pv, df = k, lower.tail = FALSE)
      pv <- pf(stat / k, k, ncol(mm) - k - 1, lower.tail = FALSE)
      names(pv) <- rownames(mm)
      padj <- p.adjust(pv, "BH")
      called <- names(pv)[!is.na(padj) & padj < opt$Q]
      n_fdr <- length(called)
    }
  }
  c(n_fdr = n_fdr, frac_p05 = mean(pv < 0.05, na.rm = TRUE),
    n_spiked_called = if (length(spike)) sum(called %in% spike) else NA_real_,
    n_fdr_nonspiked = if (length(spike)) sum(!called %in% spike) else NA_real_)
}

set.seed(opt$seed)
rows <- list()
for (a in areas) {
  f <- file.path(opt$tmm_dir, a, "tmm_cpm.tsv")
  if (!file.exists(f)) { message("[skip] ", a, ": no ", f); next }
  cpm <- read_tab(f)
  m <- meta[match(colnames(cpm), meta$sample), ]
  if (anyNA(m$sample)) stop(a, ": columns of tmm_cpm.tsv not in the sample metadata: ",
                            paste(colnames(cpm)[is.na(m$sample)], collapse = ", "))
  src <- list(cpm = cpm)
  if (is_edger) {
    fc <- file.path(opt$tmm_dir, a, "pseudobulk_counts.tsv")
    if (!file.exists(fc)) { message("[skip] ", a, ": no ", fc); next }
    cnt <- read_tab(fc)
    if (!all(rownames(cpm) %in% rownames(cnt)) || !all(colnames(cpm) %in% colnames(cnt)))
      stop(a, ": pseudobulk_counts.tsv does not cover the genes / samples of tmm_cpm.tsv")
    cnt <- cnt[rownames(cpm), colnames(cpm)]
    # TMM factors on the same filtered gene set the pipeline used
    src$counts <- cnt
    src$normf <- setNames(calcNormFactors(DGEList(counts = cnt))$samples$norm.factors, colnames(cnt))
  }
  theta <- switch(opt$variant, nb_fixed = opt$theta,
                  nb_est = estimate_theta(round(cpm), m), nb_f = opt$theta, diff_nb_f = opt$theta, NA_real_)
  cat(sprintf("[%s | %s | %s] %d genes x %d samples; theta = %s; %d permutations; spike_n = %d (lfc %g)\n",
              opt$name, a, opt$variant, nrow(cpm), ncol(cpm), format(theta), opt$nperm,
              opt$spike_n, opt$spike_lfc))

  # permutations (and spike sets) are drawn first (reproducible), then run in parallel
  perms <- c(list(seq_len(nrow(m))), replicate(opt$nperm, shuffle_idx(m), simplify = FALSE))
  eligible <- rownames(cpm)[rowMeans(cpm) >= opt$spike_min_cpm]
  spikes <- lapply(seq_along(perms), function(i) {
    if (opt$spike_n > 0 && i > 1) sample(eligible, min(opt$spike_n, length(eligible))) else NULL
  })
  res <- mclapply(seq_along(perms), function(i) {
    mp <- m
    mp$time  <- m$time[perms[[i]]]
    mp$group <- m$group[perms[[i]]]
    tryCatch(one_run(src, mp, theta, spikes[[i]]),
             error = function(e) { message("[one_run error, perm ", i - 1, "] ", conditionMessage(e)); NULL })
  }, mc.cores = opt$cores)
  for (i in seq_along(res)) {
    r <- res[[i]]
    if (inherits(r, "try-error") || is.null(r))
      r <- c(n_fdr = NA_real_, frac_p05 = NA_real_, n_spiked_called = NA_real_,
             n_fdr_nonspiked = NA_real_)
    pg <- m$group[perms[[i]]]; pt <- m$time[perms[[i]]]
    rows[[length(rows) + 1]] <- data.frame(
      set = opt$name, area = a, perm = i - 1, variant = opt$variant, theta = theta,
      n_genes = nrow(cpm), n_fdr = r[["n_fdr"]], frac_p05 = r[["frac_p05"]],
      spike_n = length(spikes[[i]]), spike_lfc = opt$spike_lfc,
      n_spiked_called = r[["n_spiked_called"]], n_fdr_nonspiked = r[["n_fdr_nonspiked"]],
      # shuffled label of every sample (sample:group:time) and how many samples kept their real
      # (group, time): lets outlier shuffles be traced to sample structure (flagged samples, batch)
      n_overlap = sum(pg == m$group & pt == m$time),
      assign = paste(sprintf("%s:%s:%s", m$sample, pg, pt), collapse = ";"))
  }
}
out <- do.call(rbind, rows)
write.csv(out, file.path(opt$outdir, paste0(opt$name, ".csv")), row.names = FALSE)
print(out, row.names = FALSE)
