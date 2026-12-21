#!/usr/bin/env Rscript
# Leave-one-sample-out robustness of the maSigPro bPACvsSCI list.
#
# For each area the pipeline's maSigPro (same design and settings, default test nb) is run on all
# samples and then 15 more times, each time with one sample left out. For every gene of the full
# list it records in how many of the leave-one-out runs it is still in the bPACvsSCI list, and which
# samples it depends on. A gene that disappears when one particular sample is dropped rests on that
# sample. The same is done for --n_shuffles within-time shuffles of the bPAC / SCI labels, so the
# robustness of the real list can be compared with that of lists produced by chance: if shuffled
# lists are as robust as the real one, surviving every drop is not evidence by itself.
#
# Also per gene: bPAC - SCI difference of mean log2(CPM + 1) at each time point, and for the time point
# with the larger difference the smallest |difference| and the number of sign flips over the drops.
#
# Usage (from the clone that has results/singleinput_full; 16 maSigPro runs per label set and area):
#   Rscript scripts/loo_check.R \
#     --tmm_dir results/singleinput_full/timecourse/masigpro_expression \
#     --sample_metadata assets/configs/samplesheet_l3_full.csv \
#     --baseline_group healthy --group_order SCI,bPAC \
#     --universe_dir ~/old_masigpro/MaSigPro_areas_caudal --n_shuffles 2 --cores 8 \
#     --outdir results/loo_check
# Output: <outdir>/<area>_real_genes.tsv (per gene), <outdir>/<area>_sample_impact.tsv (genes lost per
# dropped sample, real and shuffled), <outdir>/summary.csv (real vs shuffled robustness)

suppressPackageStartupMessages({
  library(optparse)
  library(parallel)
})

.this_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})

option_list <- list(
  make_option("--tmm_dir", type = "character", default = ""),
  make_option("--sample_metadata", type = "character", default = ""),
  make_option("--baseline_group", type = "character", default = "healthy"),
  make_option("--group_order", type = "character", default = "SCI,bPAC"),
  make_option("--areas", type = "character", default = "Dorsal_gm,Medial_gm,Ventral_gm"),
  make_option("--universe_dir", type = "character", default = ""),
  make_option("--degree", type = "integer", default = 2),
  make_option("--Q", type = "double", default = 0.05),
  make_option("--alfa", type = "double", default = 0.05),
  make_option("--rsq", type = "double", default = 0.4),
  make_option("--test", type = "character", default = "nb"),
  make_option("--n_shuffles", type = "integer", default = 2),
  make_option("--seed", type = "integer", default = 1),
  make_option("--cores", type = "integer", default = 1),
  make_option("--outdir", type = "character", default = "results/loo_check")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (!nzchar(opt$tmm_dir) || !nzchar(opt$sample_metadata))
  stop("--tmm_dir and --sample_metadata are required")

suppressPackageStartupMessages(library(maSigPro))
source(file.path(.this_dir, "..", "bin", "masigpro_utils.R"))   # read_meta, build_design, run_masigpro, n_sig

meta <- read_meta(opt$sample_metadata)
group_order <- split_arg(opt$group_order)
if (length(group_order) < 2) stop("--group_order needs the reference series and one other, e.g. SCI,bPAC")
ref <- group_order[1]
oth <- group_order[2]
areas <- trimws(strsplit(opt$areas, ",")[[1]])
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(opt$seed)

read_tab <- function(path) {
  as.matrix(read.table(path, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                       stringsAsFactors = FALSE))
}

within_time_groups <- function(m) {
  g <- m$group
  for (tt in unique(m$time)) {
    s <- which(m$time == tt & m$group != opt$baseline_group)
    if (length(s) > 1) g[s] <- m$group[s][sample.int(length(s))]
  }
  g
}

# genes of the difference-series list(s) for samples `cols` with group labels `groups`
diff_genes <- function(expr, m, groups, cols) {
  mp <- m[cols, ]
  mp$group <- groups[cols]
  d <- build_design(mp, opt$baseline_group, group_order, opt$degree)
  if (!is.null(d$skip)) return(NULL)
  args <- list(expr[, cols, drop = FALSE], d, counts = TRUE, Q = opt$Q, alfa = opt$alfa, rsq = opt$rsq)
  if ("test" %in% names(formals(run_masigpro))) {
    args$test <- opt$test
  } else if (opt$test != "nb") {
    stop("this bin/masigpro_utils.R has no nb_f option; use --test nb")
  }
  res <- NULL
  invisible(capture.output(res <- suppressMessages(do.call(run_masigpro, args))))
  out <- character(0)
  if (!is.null(res$sigs)) {
    for (cn in grep("vs", names(res$sigs$sig.genes), value = TRUE)) {
      ct <- res$sigs$sig.genes[[cn]]
      if (n_sig(ct) > 0) out <- c(out, rownames(ct$sig.profiles))
    }
  }
  unique(out)
}

# bPAC - SCI difference of mean log2(CPM + 1) per non-baseline time point, samples `cols`
diffs <- function(logx, groups, time, cols) {
  times <- sort(unique(time[groups != opt$baseline_group]))
  sapply(times, function(tt) {
    a <- cols[groups[cols] == oth & time[cols] == tt]
    b <- cols[groups[cols] == ref & time[cols] == tt]
    if (!length(a) || !length(b)) return(rep(NA_real_, nrow(logx)))
    rowMeans(logx[, a, drop = FALSE]) - rowMeans(logx[, b, drop = FALSE])
  })
}

summ <- list()
for (a in areas) {
  f <- file.path(opt$tmm_dir, a, "tmm_cpm.tsv")
  if (!file.exists(f)) { message("[skip] ", a, ": no ", f); next }
  cpm <- read_tab(f)
  m <- meta[match(colnames(cpm), meta$sample), ]
  if (anyNA(m$sample)) stop(a, ": samples of tmm_cpm.tsv not in the sample metadata")
  tested <- rownames(cpm)
  if (nzchar(opt$universe_dir)) {
    uf <- file.path(opt$universe_dir, paste0("roi_", a), paste0("initial_filtered_genes_", a, ".txt"))
    if (!file.exists(uf)) stop("universe file not found: ", uf)
    tested <- intersect(tested, scan(uf, what = "", quiet = TRUE))
  }
  expr <- round(cpm[tested, , drop = FALSE])
  logx <- log2(cpm[tested, , drop = FALSE] + 1)
  n <- ncol(expr)
  times <- sort(unique(m$time[m$group != opt$baseline_group]))

  labsets <- list(real = m$group)
  seen <- paste(m$group, collapse = ",")
  tries <- 0
  while (length(labsets) < opt$n_shuffles + 1 && tries < 1000) {
    tries <- tries + 1
    g <- within_time_groups(m)
    k <- paste(g, collapse = ",")
    if (k %in% seen) next
    seen <- c(seen, k)
    labsets[[sprintf("shuffle_%d", length(labsets))]] <- g
  }

  impact <- list()
  for (ls in names(labsets)) {
    groups <- labsets[[ls]]
    cat(sprintf("[%s | %s] full run + %d leave-one-out runs ...\n", a, ls, n))
    runs <- mclapply(c(0, seq_len(n)), function(j) {
      cols <- if (j == 0) seq_len(n) else setdiff(seq_len(n), j)
      tryCatch(diff_genes(expr, m, groups, cols), error = function(e) {
        message("[", a, " | ", ls, " | drop ", j, "] ", conditionMessage(e)); NULL })
    }, mc.cores = opt$cores)
    full <- runs[[1]]
    if (is.null(full) || !length(full)) {
      cat(sprintf("  no genes in the full-sample list\n"))
      summ[[length(summ) + 1]] <- data.frame(area = a, labels = ls, n_list = 0, frac_all_drops = NA,
                                             frac_ge_n_minus_2 = NA, median_retained = NA)
      next
    }
    loo <- runs[-1]
    ok <- !vapply(loo, is.null, logical(1))
    R <- sapply(loo, function(g) if (is.null(g)) rep(NA, length(full)) else full %in% g)
    R <- matrix(R, nrow = length(full), dimnames = list(full, m$sample))
    nret <- rowSums(R, na.rm = TRUE)
    nrun <- sum(ok)
    summ[[length(summ) + 1]] <- data.frame(
      area = a, labels = ls, n_list = length(full), n_loo_runs = nrun,
      frac_all_drops = round(mean(nret == nrun), 3),
      frac_ge_n_minus_2 = round(mean(nret >= nrun - 2), 3),
      median_retained = median(nret))
    impact[[ls]] <- colSums(!R, na.rm = TRUE)          # list genes lost when this sample is dropped

    if (ls == "real") {
      D <- diffs(logx, groups, m$time, seq_len(n))[full, , drop = FALSE]
      colnames(D) <- paste0("lfc_", oth, "_vs_", ref, "_t", times)
      main <- apply(abs(D), 1, which.max)
      loo_d <- lapply(seq_len(n), function(j) diffs(logx, groups, m$time, setdiff(seq_len(n), j))[full, , drop = FALSE])
      main_d <- sapply(loo_d, function(x) x[cbind(seq_along(full), main)])
      main_d <- matrix(main_d, nrow = length(full))
      d0 <- D[cbind(seq_along(full), main)]
      tab <- data.frame(
        gene = full, n_retained = nret, of_runs = nrun, retained_all = nret == nrun,
        lost_when_dropping = apply(R, 1, function(r) paste(colnames(R)[which(!r)], collapse = ",")),
        D, main_time = times[main], lfc_main = round(d0, 3),
        loo_min_abs_lfc_main = round(apply(abs(main_d), 1, min, na.rm = TRUE), 3),
        loo_sign_flips_main = rowSums(sign(main_d) != sign(d0), na.rm = TRUE),
        check.names = FALSE)
      tab <- tab[order(-tab$n_retained, -abs(tab$lfc_main)), ]
      write.table(tab, file.path(opt$outdir, paste0(a, "_real_genes.tsv")), sep = "\t", quote = FALSE,
                  row.names = FALSE)
    }
  }
  if (length(impact)) {
    imp <- do.call(cbind, impact)
    imp <- cbind(sample = rownames(imp),
                 group = m$group, time = m$time, as.data.frame(imp))
    write.table(imp, file.path(opt$outdir, paste0(a, "_sample_impact.tsv")), sep = "\t", quote = FALSE,
                row.names = FALSE)
    cat(sprintf("[%s] list genes lost when each sample is dropped (real labels):\n", a))
    if ("real" %in% colnames(imp)) print(imp[order(-imp$real), c("sample", "group", "time", "real")], row.names = FALSE)
  }
}

if (length(summ)) {
  s <- do.call(rbind, lapply(summ, function(x) { x[setdiff(c("area", "labels", "n_list", "n_loo_runs",
    "frac_all_drops", "frac_ge_n_minus_2", "median_retained"), names(x))] <- NA; x[c("area", "labels",
    "n_list", "n_loo_runs", "frac_all_drops", "frac_ge_n_minus_2", "median_retained")] }))
  write.csv(s, file.path(opt$outdir, "summary.csv"), row.names = FALSE)
  cat("\nRobustness of the bPACvsSCI list to leaving one sample out (real vs within-time shuffled labels)\n")
  cat("frac_all_drops = share of list genes still called in every leave-one-out run\n\n")
  print(s, row.names = FALSE)
  cat("\nwritten", file.path(opt$outdir, "summary.csv"), "\n")
}
