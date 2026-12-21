#!/usr/bin/env Rscript
# End-to-end permutation null on a restricted gene universe (e.g. the neuronal gene list used in
# the first paper): how many genes land in the final maSigPro lists by chance?
#
# Shuffling (time, group) jointly among the samples destroys every real effect, so each gene in a
# final list after a shuffle is a false positive by construction. Per area, per permutation
# (perm 0 = real labels) and per method, on the SAME universe (--universe_dir; genes tested =
# universe ∩ filterByExpr-retained genes, normalisation from the full filtered set exactly as in
# bin/masigpro_expression.R):
#   masigpro_nb   pipeline as published: p.vector (NB, chi-square) -> T.fit (alfa) -> get.siggenes (rsq)
#   masigpro_nbf  same, but the p.vector chi-square p-values are first converted to the F-test
#                 p-values (pf(stat/k, k, n-k-1)) and the BH selection is redone; T.fit and
#                 get.siggenes then run on that selection (the minimal fix)
#   edger_ql      edgeR quasi-likelihood F tests on the raw pseudobulk counts (TMM, same design),
#                 BH within the universe: global, reference-series terms ("SCI") and the
#                 series-difference terms ("bPACvsSCI"); no R2 / alfa filters
# Concordance benchmark (masigpro_nb rows only, bm_* columns): the paper-style check that the
# bPACvsSCI list is enriched in small raw p-values of the pairwise edgeR exactTest contrasts
# (as in the pipeline: estimateDisp + exactTest, other series vs reference series per timepoint =
# "vsref", every series vs baseline per timepoint = "vsbase"). The list is selected and tested on
# the same labels, so some enrichment is expected from selection alone; running the identical
# computation on each shuffle (list selected on shuffled labels, edgeR on the same shuffled
# labels) shows how much. Compare perm 0 with perm > 0:
#   bm_p05_list_* / bm_p05_univ_*  share of list / universe genes with raw p < 0.05 (mean over contrasts)
#   bm_fdr_any_list / _univ        genes with BH-adjusted p < 0.05 in at least one contrast
# Output columns n_SCI / n_diff are the sizes of the reference-series list and of the
# difference-series list (the "bPACvsSCI" list of the first paper); n_any their union.
#
# Run (one area per call; the sbatch makes it an array over areas):
#   Rscript scripts/permutation_endtoend.R --name full --areas Dorsal_gm \
#     --tmm_dir results/singleinput_full/timecourse/masigpro_expression \
#     --sample_metadata assets/configs/samplesheet_l3_full.csv \
#     --baseline_group healthy --group_order SCI,bPAC \
#     --universe_dir ~/old_masigpro/MaSigPro_areas_caudal --nperm 20 --cores 8 \
#     --outdir results/permutation_endtoend
# Summary (paper list sizes optional; prints how often a shuffle gives a list >= the paper's):
#   Rscript scripts/permutation_endtoend.R --summarize results/permutation_endtoend \
#     --paper_n Dorsal_gm=147,Medial_gm=63,Ventral_gm=139
#
# The universe file per area is <universe_dir>/roi_<area>/initial_filtered_genes_<area>.txt
# (whitespace separated gene symbols). Real-label gene lists (perm 0) are written to
# <outdir>/real_lists/.

suppressPackageStartupMessages({
  library(optparse)
  library(parallel)
})

.this_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})

option_list <- list(
  make_option("--name", type = "character", default = "full"),
  make_option("--tmm_dir", type = "character", default = ""),
  make_option("--sample_metadata", type = "character", default = ""),
  make_option("--baseline_group", type = "character", default = ""),
  make_option("--group_order", type = "character", default = ""),
  make_option("--areas", type = "character", default = "Dorsal_gm"),
  make_option("--universe_dir", type = "character", default = "",
              help = "folder with roi_<area>/initial_filtered_genes_<area>.txt; empty = all filtered genes"),
  make_option("--degree", type = "integer", default = 2),
  make_option("--Q", type = "double", default = 0.05),
  make_option("--alfa", type = "double", default = 0.05),
  make_option("--rsq", type = "double", default = 0.4),
  make_option("--nperm", type = "integer", default = 20),
  make_option("--shuffle", type = "character", default = "joint",
              help = paste("joint = time and group shuffled together over all samples (null for every term);",
                           "within_time = group labels shuffled only among the non-baseline samples of the same",
                           "time point, time and baseline fixed (null for the series-difference terms only: the",
                           "n_diff list is then the false-positive count for bPAC vs SCI; n_SCI and n_pvector keep",
                           "their real time effects and are NOT null)")),
  make_option("--seed", type = "integer", default = 1),
  make_option("--save_perm_lists", action = "store_true", default = FALSE,
              help = "write the masigpro_nb gene lists of every permutation to <outdir>/perm_lists/"),
  make_option("--cores", type = "integer", default = 1),
  make_option("--outdir", type = "character", default = "results/permutation_endtoend"),
  make_option("--summarize", type = "character", default = "",
              help = "folder with the per-area CSVs: print the comparison and exit"),
  make_option("--paper_n", type = "character", default = "",
              help = "summary only: Area=N,... size of the paper's bPACvsSCI list per area")
)
opt <- parse_args(OptionParser(option_list = option_list))

# ---------------------------------------------------------------- summary mode
if (nzchar(opt$summarize)) {
  files <- list.files(opt$summarize, pattern = "\\.csv$", full.names = TRUE)
  files <- files[!grepl("^summary", basename(files))]
  if (!length(files)) stop("no CSV files in ", opt$summarize)
  df <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  paper <- numeric(0)
  if (nzchar(opt$paper_n)) {
    kv <- strsplit(strsplit(opt$paper_n, ",")[[1]], "=")
    paper <- setNames(as.numeric(sapply(kv, `[`, 2)), sapply(kv, `[`, 1))
  }
  keys <- unique(df[, c("area", "method")])
  out <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    d <- df[df$area == keys$area[i] & df$method == keys$method[i], ]
    o <- d[d$perm == 0, ]
    p <- d[d$perm > 0, ]
    pn <- if (keys$area[i] %in% names(paper)) paper[[keys$area[i]]] else NA_real_
    data.frame(area = keys$area[i], method = keys$method[i], n_universe = o$n_universe[1],
               n_perm = nrow(p),
               obs_global = o$n_pvector[1], obs_SCI = o$n_SCI[1], obs_diff = o$n_diff[1],
               perm_diff_mean = round(mean(p$n_diff), 1), perm_diff_min = min(p$n_diff),
               perm_diff_max = max(p$n_diff),
               perm_any_mean = round(mean(p$n_any), 1), perm_any_max = max(p$n_any),
               paper_n = pn,
               perm_ge_paper = if (is.na(pn)) NA_real_ else round(mean(p$n_diff >= pn), 2))
  }))
  out <- out[order(out$area, out$method), ]
  cat("\nEnd-to-end null on the universe. obs = real labels; perm_* = shuffled labels (every gene is a false positive).\n",
      "diff = size of the difference-series (bPACvsSCI) list; perm_ge_paper = share of shuffles whose list is >= the paper's.\n\n",
      sep = "")
  print(out, row.names = FALSE)
  write.csv(out, file.path(opt$summarize, "summary.csv"), row.names = FALSE)
  cat("\nwritten", file.path(opt$summarize, "summary.csv"), "\n")
  if ("bm_p05_list_vsref" %in% names(df)) {
    ma <- df[df$method == "masigpro_nb" & !is.na(df$bm_p05_list_vsref), ]
    bk <- do.call(rbind, lapply(unique(ma$area), function(ar) {
      d <- ma[ma$area == ar, ]; o <- d[d$perm == 0, ]; p <- d[d$perm > 0, ]
      data.frame(area = ar, n_perm = nrow(p),
                 obs_n_diff = o$n_diff[1], perm_n_diff_mean = round(mean(p$n_diff), 1),
                 obs_p05_list_vsref = round(o$bm_p05_list_vsref[1], 3),
                 perm_p05_list_vsref_mean = round(mean(p$bm_p05_list_vsref), 3),
                 perm_p05_list_vsref_max = round(max(p$bm_p05_list_vsref), 3),
                 p05_univ_vsref_obs = round(o$bm_p05_univ_vsref[1], 3),
                 perm_p05_univ_vsref_mean = round(mean(p$bm_p05_univ_vsref), 3),
                 obs_p05_list_vsbase = round(o$bm_p05_list_vsbase[1], 3),
                 perm_p05_list_vsbase_mean = round(mean(p$bm_p05_list_vsbase), 3),
                 obs_fdr_any_list = o$bm_fdr_any_list[1],
                 perm_fdr_any_list_mean = round(mean(p$bm_fdr_any_list), 1),
                 perm_fdr_any_list_max = max(p$bm_fdr_any_list),
                 obs_fdr_any_univ = o$bm_fdr_any_univ[1],
                 perm_fdr_any_univ_mean = round(mean(p$bm_fdr_any_univ), 1))
    }))
    cat("\nConcordance benchmark (masigpro_nb bPACvsSCI list vs pairwise edgeR exactTest on the same labels).\n",
        "Real labels (obs_) against shuffled labels (perm_): how much enrichment selection alone gives.\n\n", sep = "")
    print(bk, row.names = FALSE)
    write.csv(bk, file.path(opt$summarize, "summary_benchmark.csv"), row.names = FALSE)
  }
  quit(save = "no", status = 0)
}

# ---------------------------------------------------------------- run mode
if (!nzchar(opt$tmm_dir) || !nzchar(opt$sample_metadata))
  stop("--tmm_dir and --sample_metadata are required")

suppressPackageStartupMessages({
  library(maSigPro)
  library(edgeR)
})
source(file.path(.this_dir, "..", "bin", "masigpro_utils.R"))   # read_meta, build_design, n_sig

meta <- read_meta(opt$sample_metadata)
group_order <- split_arg(opt$group_order)
areas <- split_arg(opt$areas)
dir.create(file.path(opt$outdir, "real_lists"), recursive = TRUE, showWarnings = FALSE)

read_tab <- function(path) {
  as.matrix(read.table(path, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                       stringsAsFactors = FALSE))
}

list_sizes <- function(lst) {
  is_diff <- grepl("vs", names(lst))
  c(n_SCI = sum(lengths(lst[!is_diff])), n_diff = sum(lengths(lst[is_diff])),
    n_any = length(unique(unlist(lst))))
}

write_list <- function(g, a, method, cn) {
  writeLines(g, file.path(opt$outdir, "real_lists",
                          sprintf("%s_%s_%s_%s.txt", opt$name, a, method, cn)))
}

# maSigPro as the pipeline runs it; f_test = TRUE replaces the p.vector chi-square p-values by the
# F-test p-values (same statistic, F reference with n - k - 1 denominator df) before selection
run_ma <- function(expr, d, f_test) {
  mat <- as.matrix(expr[, rownames(d$design$dis), drop = FALSE])
  fit <- p.vector(mat, d$design, Q = opt$Q, MT.adjust = "BH", counts = TRUE,
                  min.obs = min(6, ncol(mat)))
  if (f_test) {
    pv <- as.numeric(fit$p.vector)
    if (is.null(fit$dat) || nrow(fit$dat) != length(pv))
      stop("p.vector output has no 'dat' aligned with p.vector (fields: ",
           paste(names(fit), collapse = ","), ")")
    k <- qr(cbind(1, as.matrix(d$design$dis)))$rank - 1; n <- ncol(mat)   # tested df
    pF <- pf(qchisq(pv, df = k, lower.tail = FALSE) / k, k, n - k - 1, lower.tail = FALSE)
    padj <- p.adjust(pF, "BH")
    sel <- which(padj <= opt$Q)
    fit$p.vector <- pF; fit$p.adjusted <- padj
    fit$SELEC <- fit$dat[sel, , drop = FALSE]
    fit$i <- length(sel)
  }
  n_pv <- if (is.null(fit$i)) 0L else as.integer(fit$i)
  lst <- list()
  if (n_pv > 0) {
    sigs <- tryCatch({
      tfit <- T.fit(fit, step.method = "backward", alfa = opt$alfa)
      get.siggenes(tfit, rsq = opt$rsq, vars = "groups")
    }, error = function(e) { message("[T.fit/get.siggenes] ", conditionMessage(e)); NULL })
    if (!is.null(sigs))
      for (cn in names(sigs$sig.genes)) {
        ct <- sigs$sig.genes[[cn]]
        lst[[cn]] <- if (n_sig(ct) > 0) rownames(ct$sig.profiles) else character(0)
      }
  }
  list(n_pvector = n_pv, lists = lst)
}

# edgeR quasi-likelihood tests on universe genes; lib sizes / TMM factors from the FULL filtered set
run_edger <- function(cnt_u, normf, libsize, d) {
  smp <- rownames(d$design$dis)
  X <- cbind(`(Intercept)` = 1, as.matrix(d$design$dis))
  y <- DGEList(counts = cnt_u[, smp, drop = FALSE], lib.size = libsize[smp], norm.factors = normf[smp])
  y <- estimateDisp(y, X)
  fit <- glmQLFit(y, X, robust = TRUE)
  diff_idx <- which(grepl(paste(d$series[-1], collapse = "|"), colnames(X)))
  sci_idx <- setdiff(2:ncol(X), diff_idx)
  hits <- function(idx) {
    if (!length(idx)) return(character(0))
    p <- glmQLFTest(fit, coef = idx)$table$PValue
    names(p) <- rownames(cnt_u)
    padj <- p.adjust(p, "BH")
    names(padj)[!is.na(padj) & padj < opt$Q]
  }
  list(n_pvector = length(hits(2:ncol(X))),
       lists = list(SCI = hits(sci_idx), bPACvsSCI = hits(diff_idx)))
}

na_row <- function() list(n_pvector = NA_real_, lists = list())

BM_NAMES <- c("bm_p05_list_vsref", "bm_p05_univ_vsref", "bm_p05_list_vsbase", "bm_p05_univ_vsbase",
              "bm_fdr_any_list", "bm_fdr_any_univ")

# pairwise edgeR exactTest contrasts on the (possibly shuffled) labels; uses cnt_u / normf / libsize
# of the current area (globals set in the area loop)
benchmark <- function(diff_genes, mp) {
  base <- opt$baseline_group
  cond <- ifelse(mp$group == base, base, paste(mp$group, mp$time, sep = "_"))
  dge <- DGEList(counts = cnt_u[, mp$sample, drop = FALSE], group = factor(cond),
                 lib.size = libsize[mp$sample], norm.factors = normf[mp$sample])
  dge <- estimateDisp(dge)
  lv <- levels(dge$samples$group)
  series <- unique(mp$group[mp$group != base])
  ref <- intersect(group_order, series)[1]
  if (is.na(ref)) ref <- series[1]
  times <- sort(unique(mp$time[mp$group != base]))
  pairs_base <- list(); pairs_ref <- list()
  for (s in series) for (t in times) {
    l2 <- paste(s, t, sep = "_")
    if (base %in% lv && l2 %in% lv) pairs_base[[length(pairs_base) + 1]] <- c(base, l2)
  }
  for (s in setdiff(series, ref)) for (t in times) {
    l1 <- paste(ref, t, sep = "_"); l2 <- paste(s, t, sep = "_")
    if (l1 %in% lv && l2 %in% lv) pairs_ref[[length(pairs_ref) + 1]] <- c(l1, l2)
  }
  pfun <- function(pr) { p <- exactTest(dge, pair = pr)$table$PValue; names(p) <- rownames(dge); p }
  P_base <- lapply(pairs_base, pfun)
  P_ref <- lapply(pairs_ref, pfun)
  genes <- intersect(diff_genes, rownames(dge))
  share <- function(P, g) {
    if (!length(P) || !length(g)) return(NA_real_)
    mean(vapply(P, function(p) mean(p[g] < 0.05, na.rm = TRUE), numeric(1)))
  }
  allP <- c(P_base, P_ref)
  fdr_any <- function(g) {
    if (!length(allP) || !length(g)) return(NA_real_)
    hit <- Reduce(`|`, lapply(allP, function(p) p.adjust(p, "BH")[g] < 0.05))
    sum(hit, na.rm = TRUE)
  }
  c(bm_p05_list_vsref = share(P_ref, genes), bm_p05_univ_vsref = share(P_ref, rownames(dge)),
    bm_p05_list_vsbase = share(P_base, genes), bm_p05_univ_vsbase = share(P_base, rownames(dge)),
    bm_fdr_any_list = fdr_any(genes), bm_fdr_any_univ = fdr_any(rownames(dge)))
}

set.seed(opt$seed)
for (a in areas) {
  cpm <- read_tab(file.path(opt$tmm_dir, a, "tmm_cpm.tsv"))
  cnt <- read_tab(file.path(opt$tmm_dir, a, "pseudobulk_counts.tsv"))
  if (!all(rownames(cpm) %in% rownames(cnt)) || !all(colnames(cpm) %in% colnames(cnt)))
    stop(a, ": pseudobulk_counts.tsv does not cover the genes / samples of tmm_cpm.tsv")
  cnt <- cnt[rownames(cpm), colnames(cpm)]
  m <- meta[match(colnames(cpm), meta$sample), ]
  if (anyNA(m$sample)) stop(a, ": samples of tmm_cpm.tsv not in the sample metadata")

  tested <- rownames(cpm)
  if (nzchar(opt$universe_dir)) {
    uf <- file.path(opt$universe_dir, paste0("roi_", a), paste0("initial_filtered_genes_", a, ".txt"))
    if (!file.exists(uf)) stop("universe file not found: ", uf)
    u <- scan(uf, what = "", quiet = TRUE)
    tested <- intersect(rownames(cpm), u)
    cat(sprintf("[%s] universe file %d genes; %d of them pass filterByExpr (tested)\n",
                a, length(unique(u)), length(tested)))
  } else {
    cat(sprintf("[%s] no universe file: all %d filtered genes tested\n", a, length(tested)))
  }

  expr <- round(cpm[tested, , drop = FALSE])                  # as in the pipeline
  normf <- setNames(calcNormFactors(DGEList(counts = cnt))$samples$norm.factors, colnames(cnt))
  libsize <- colSums(cnt)
  cnt_u <- cnt[tested, , drop = FALSE]

  if (!opt$shuffle %in% c("joint", "within_time")) stop("--shuffle must be joint or within_time")
  shuffle_idx <- function() {
    if (opt$shuffle == "joint") return(sample(nrow(m)))
    idx <- seq_len(nrow(m))
    for (tt in unique(m$time)) {
      s <- which(m$time == tt & m$group != opt$baseline_group)
      if (length(s) > 1) idx[s] <- s[sample.int(length(s))]
    }
    idx
  }
  perms <- c(list(seq_len(nrow(m))), replicate(opt$nperm, shuffle_idx(), simplify = FALSE))
  res <- mclapply(seq_along(perms), function(i) {
    mp <- m
    mp$time <- m$time[perms[[i]]]
    mp$group <- m$group[perms[[i]]]
    d <- build_design(mp, opt$baseline_group, group_order, opt$degree)
    if (!is.null(d$skip)) return(NULL)
    one <- function(method, expr_fun, bench = FALSE) {
      r <- tryCatch(expr_fun(), error = function(e) {
        message("[", method, " perm ", i - 1, "] ", conditionMessage(e)); na_row() })
      bm <- setNames(rep(NA_real_, length(BM_NAMES)), BM_NAMES)
      if (bench && !is.na(r$n_pvector))
        bm <- tryCatch(benchmark(unlist(r$lists[grepl("vs", names(r$lists))]), mp),
                       error = function(e) {
                         message("[benchmark perm ", i - 1, "] ", conditionMessage(e)); bm })
      if (i == 1 && length(r$lists))
        for (cn in names(r$lists)) write_list(r$lists[[cn]], a, method, cn)
      if (opt$save_perm_lists && method == "masigpro_nb") {
        pdir <- file.path(opt$outdir, "perm_lists")
        dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
        pl <- data.frame(area = character(0), perm = integer(0), list = character(0), gene = character(0))
        for (cn in names(r$lists))
          if (length(r$lists[[cn]]))
            pl <- rbind(pl, data.frame(area = a, perm = i - 1, list = cn, gene = r$lists[[cn]]))
        write.table(pl, file.path(pdir, sprintf("%s_%s_perm%03d.tsv", opt$name, a, i - 1)),
                    sep = "\t", quote = FALSE, row.names = FALSE)
      }
      sz <- if (length(r$lists)) list_sizes(r$lists) else c(n_SCI = 0, n_diff = 0, n_any = 0)
      if (is.na(r$n_pvector)) sz[] <- NA_real_
      cbind(data.frame(set = opt$name, area = a, perm = i - 1, method = method,
                       n_universe = length(tested), n_pvector = r$n_pvector,
                       n_SCI = sz[["n_SCI"]], n_diff = sz[["n_diff"]], n_any = sz[["n_any"]]),
            as.data.frame(as.list(bm)))
    }
    rbind(one("masigpro_nb",  function() run_ma(expr, d, f_test = FALSE), bench = TRUE),
          one("masigpro_nbf", function() run_ma(expr, d, f_test = TRUE)),
          one("edger_ql",     function() run_edger(cnt_u, normf, libsize, d)))
  }, mc.cores = opt$cores)
  res <- res[!vapply(res, function(x) is.null(x) || inherits(x, "try-error"), logical(1))]
  out <- do.call(rbind, res)
  write.csv(out, file.path(opt$outdir, paste0(opt$name, "_", a, ".csv")), row.names = FALSE)
  print(out, row.names = FALSE)
}
