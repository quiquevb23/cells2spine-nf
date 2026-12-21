#!/usr/bin/env Rscript
# Shuffled-label plotting check for the maSigPro bPACvsSCI list (selection-bias check).
#
# Question: do the genes that maSigPro puts in the "bPACvsSCI" list look clearly different between
# bPAC and SCI because they are, or because they were SELECTED for looking different? Genes picked
# for a difference will show one when plotted, whatever the labels. This script runs the pipeline's
# maSigPro (same design, same settings, default test nb) on the real labels and on a few shuffles in
# which the bPAC / SCI labels are swapped at random among the samples of the same time point (time and
# the healthy baseline stay fixed, so the injury effect is kept; only bPAC vs SCI is randomised).
# For each run it plots genes of its own bPACvsSCI list, coloured by the labels THAT run used.
#
# Blind mode (default): the real set and the shuffled sets get random letters (Set A, B, ...), so you
# can look at the plots without knowing which page is real. The key is written to
# <outdir>/<area>/KEY_open_after_guessing.txt. The gene list of every set is written too, so the same
# enrichment analysis can be run on the shuffled lists ("do they also make biological sense?").
#
# Usage (from the clone that has results/singleinput_full; light, run on a compute node):
#   Rscript scripts/shuffled_plot_check.R \
#     --tmm_dir results/singleinput_full/timecourse/masigpro_expression \
#     --sample_metadata assets/configs/samplesheet_l3_full.csv \
#     --baseline_group healthy --group_order SCI,bPAC \
#     --universe_dir ~/old_masigpro/MaSigPro_areas_caudal \
#     --areas Dorsal_gm,Medial_gm,Ventral_gm --n_shuffles 3 --n_genes 16 \
#     --outdir results/shuffled_plot_check
# --universe_dir restricts the tested genes to <dir>/roi_<area>/initial_filtered_genes_<area>.txt
# (the neuronal gene list of the first paper; with it the real lists are 147 / 63 / 140).
#
# Output per area: <outdir>/<area>_sets.pdf (one page per set, 16 genes each),
# <outdir>/<area>/set_<letter>_genes.txt, <outdir>/<area>/KEY_open_after_guessing.txt

suppressPackageStartupMessages({
  library(optparse)
})

.this_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})

option_list <- list(
  make_option("--tmm_dir", type = "character", default = "",
              help = "masigpro_expression folder of the run (has <area>/tmm_cpm.tsv)"),
  make_option("--sample_metadata", type = "character", default = "",
              help = "CSV with sample, condition, time, group (the samplesheet works)"),
  make_option("--baseline_group", type = "character", default = "healthy"),
  make_option("--group_order", type = "character", default = "SCI,bPAC",
              help = "reference series first, then the series compared with it"),
  make_option("--areas", type = "character", default = "Dorsal_gm,Medial_gm,Ventral_gm"),
  make_option("--universe_dir", type = "character", default = "",
              help = "optional: folder with roi_<area>/initial_filtered_genes_<area>.txt"),
  make_option("--degree", type = "integer", default = 2),
  make_option("--Q", type = "double", default = 0.05),
  make_option("--alfa", type = "double", default = 0.05),
  make_option("--rsq", type = "double", default = 0.4),
  make_option("--test", type = "character", default = "nb", help = "nb (pipeline default) or nb_f"),
  make_option("--n_shuffles", type = "integer", default = 3),
  make_option("--n_genes", type = "integer", default = 16, help = "genes plotted per set (max 16 per page)"),
  make_option("--pick", type = "character", default = "random",
              help = "random = random genes of each list | top = smallest maSigPro p-values"),
  make_option("--no_blind", action = "store_true", default = FALSE,
              help = "label the pages real / shuffle_N instead of random letters"),
  make_option("--seed", type = "integer", default = 1),
  make_option("--outdir", type = "character", default = "results/shuffled_plot_check")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (!nzchar(opt$tmm_dir) || !nzchar(opt$sample_metadata))
  stop("--tmm_dir and --sample_metadata are required")
if (!opt$pick %in% c("random", "top")) stop("--pick must be random or top")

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

COL <- c(base = "grey45", ref = "#1f77b4", oth = "#d62728")

read_tab <- function(path) {
  as.matrix(read.table(path, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                       stringsAsFactors = FALSE))
}

# bPAC / SCI labels shuffled among the non-baseline samples of the same time point
within_time_groups <- function(m) {
  g <- m$group
  for (tt in unique(m$time)) {
    s <- which(m$time == tt & m$group != opt$baseline_group)
    if (length(s) > 1) g[s] <- m$group[s][sample.int(length(s))]
  }
  g
}

# genes of the difference-series list(s) ("<other>vs<ref>") with their maSigPro p-values
diff_list <- function(expr, mp) {
  d <- build_design(mp, opt$baseline_group, group_order, opt$degree)
  if (!is.null(d$skip)) stop("design skipped: ", d$skip)
  args <- list(expr, d, counts = TRUE, Q = opt$Q, alfa = opt$alfa, rsq = opt$rsq)
  # older masigpro_utils.R (committed version) has no `test` argument and always runs maSigPro's nb test
  if ("test" %in% names(formals(run_masigpro))) {
    args$test <- opt$test
  } else if (opt$test != "nb") {
    stop("this bin/masigpro_utils.R has no nb_f option; use --test nb")
  }
  res <- do.call(run_masigpro, args)
  genes <- character(0); p <- numeric(0)
  if (!is.null(res$sigs)) {
    for (cn in grep("vs", names(res$sigs$sig.genes), value = TRUE)) {
      ct <- res$sigs$sig.genes[[cn]]
      if (n_sig(ct) == 0) next
      g <- rownames(ct$sig.profiles)
      pv <- tryCatch(as.numeric(ct$sig.pvalues[g, "p-value"]), error = function(e) rep(NA_real_, length(g)))
      genes <- c(genes, g); p <- c(p, pv)
    }
  }
  keep <- !duplicated(genes)
  list(genes = genes[keep], p = p[keep], n_pvector = if (is.null(res$fit$i)) 0L else as.integer(res$fit$i))
}

pick_genes <- function(l, n) {
  if (!length(l$genes)) return(character(0))
  n <- min(n, length(l$genes), 16)
  if (opt$pick == "top" && any(!is.na(l$p))) return(l$genes[order(l$p)][seq_len(n)])
  sample(l$genes, n)
}

plot_page <- function(logx, genes, groups, time, title) {
  par(mfrow = c(4, 4), mar = c(2.4, 2.4, 1.8, 0.4), mgp = c(1.3, 0.35, 0), tcl = -0.25,
      oma = c(0, 0, 3, 0))
  times <- sort(unique(time))
  t0 <- min(times)
  off <- diff(range(times)) * 0.02
  is_b <- groups == opt$baseline_group
  is_r <- groups == ref
  is_o <- groups == oth
  pcol <- ifelse(is_b, COL["base"], ifelse(is_r, COL["ref"], COL["oth"]))
  if (!length(genes)) {
    plot.new(); text(0.5, 0.5, "no genes in this set's bPACvsSCI list")
  }
  for (g in genes) {
    y <- logx[g, ]
    x <- time + ifelse(is_r, -off, ifelse(is_o, off, 0))
    plot(x, y, col = pcol, pch = 16, cex = 0.9, xaxt = "n", xlab = "time", ylab = "log2(CPM + 1)",
         main = g, cex.main = 0.9, cex.lab = 0.8, cex.axis = 0.75)
    axis(1, at = times, cex.axis = 0.75)
    b <- mean(y[is_b])
    for (s in c("ref", "oth")) {
      sel <- if (s == "ref") is_r else is_o
      ts <- sort(unique(time[sel]))
      mu <- vapply(ts, function(t) mean(y[sel & time == t]), numeric(1))
      lines(c(t0, ts), c(b, mu), col = COL[s], lwd = 2)
    }
  }
  mtext(title, outer = TRUE, line = 1.4, cex = 0.95, font = 2)
  mtext(sprintf("blue = %s, red = %s, grey = %s (labels used in THIS set); lines join the group means",
                ref, oth, opt$baseline_group), outer = TRUE, line = 0.2, cex = 0.7)
}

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
  logx <- log2(cpm + 1)
  cat(sprintf("[%s] %d genes tested, %d samples\n", a, nrow(expr), ncol(expr)))

  # real labels + distinct within-time shuffles (never the real assignment)
  sets <- list(real = m$group)
  seen <- paste(m$group, collapse = ",")
  tries <- 0
  while (length(sets) < opt$n_shuffles + 1 && tries < 1000) {
    tries <- tries + 1
    g <- within_time_groups(m)
    k <- paste(g, collapse = ",")
    if (k %in% seen) next
    seen <- c(seen, k)
    sets[[sprintf("shuffle_%d", length(sets))]] <- g
  }

  res <- lapply(names(sets), function(nm) {
    mp <- m
    mp$group <- sets[[nm]]
    cat(sprintf("  running maSigPro on %s ...\n", nm))
    diff_list(expr, mp)
  })
  names(res) <- names(sets)

  letters_ <- if (opt$no_blind) names(sets) else sample(LETTERS[seq_along(sets)])
  names(letters_) <- names(sets)
  adir <- file.path(opt$outdir, a)
  dir.create(adir, recursive = TRUE, showWarnings = FALSE)

  key <- data.frame(set = letters_, run = names(sets),
                    n_pvector = vapply(res, `[[`, integer(1), "n_pvector"),
                    n_bPACvsSCI = vapply(res, function(r) length(r$genes), integer(1)),
                    labels = vapply(names(sets), function(nm)
                      paste(sprintf("%s:%s", m$sample, sets[[nm]]), collapse = ";"), character(1)),
                    row.names = NULL)
  write.table(key[order(key$set), ], file.path(adir, "KEY_open_after_guessing.txt"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  pdf(file.path(opt$outdir, paste0(a, "_sets.pdf")), width = 11, height = 8.5)
  for (nm in names(sets)[order(letters_)]) {
    writeLines(res[[nm]]$genes, file.path(adir, sprintf("set_%s_genes.txt", letters_[[nm]])))
    genes <- pick_genes(res[[nm]], opt$n_genes)
    title <- if (opt$no_blind)
      sprintf("%s | %s | %d genes in its bPACvsSCI list", a, nm, length(res[[nm]]$genes))
    else sprintf("%s | Set %s | %d genes plotted (%s)", a, letters_[[nm]], length(genes), opt$pick)
    plot_page(logx, genes, sets[[nm]], m$time, title)
  }
  invisible(dev.off())
  cat(sprintf("[%s] written %s and %s/ (gene lists; key in KEY_open_after_guessing.txt)\n",
              a, file.path(opt$outdir, paste0(a, "_sets.pdf")), adir))
}
