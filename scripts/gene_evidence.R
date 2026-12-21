#!/usr/bin/env Rscript
# Per-gene evidence for a maSigPro gene list (e.g. the first paper's bPACvsSCI list) from
# calibrated analyses of the same samples. One area per call.
#
# For every gene of the list it reports, on the real labels:
#   - edgeR quasi-likelihood F tests on the pseudobulk counts (TMM, same maSigPro design):
#       ql_global (all time/group terms), ql_sci (reference-series terms), ql_diff (difference-
#       series terms, i.e. the bPACvsSCI part)
#   - pairwise edgeR exactTest contrasts as in the pipeline (series vs baseline per timepoint,
#       other series vs reference series per timepoint): the contrast with the smallest p
#       (best_pair), its logFC, p, and an AUC over the sample pairs (1 = the replicates of the
#       two groups are fully separated; with 3 vs 3 samples there are 9 pairs)
#   - maSigPro p.vector with the F reference instead of chi-square (nb_F)
# The same quantities are also given restricted to the contrasts of the other series against the
# reference series (diffpair_*, bPAC vs SCI per timepoint), which is the contrast the bPACvsSCI
# list is about; tier_diff is the tier computed from those contrasts and the difference-term tests.
# Each p-value is adjusted twice: BH over the gene universe the paper tested (q_uni) and BH over
# all genes passing filterByExpr (q_all, stricter). The tests run on all filtered genes, so the
# dispersion estimates do not depend on the list.
# chance_rate_diff / chance_rate_sci (optional, --perm_lists): share of label shuffles in which
# the NB maSigPro pipeline put the gene in its bPACvsSCI / reference-series list (from
# permutation_endtoend.R --save_perm_lists). A gene called in many shuffles gives no evidence.
#
# evidence tier (strongest first):
#   A  best pairwise edgeR contrast FDR < 0.05 over all filtered genes (q_all)
#   A2 same, over the paper's universe only (q_uni)
#   B  a calibrated global test (ql_global, ql_sci, ql_diff or nb_F) FDR < 0.05 (q_uni)
#   C  any of the above tests FDR < 0.2 (q_uni): suggestive
#   D  none: no calibrated support. With 15 samples this is not proof that the gene is not
#      regulated: only larger effects are detectable.
#
#   Rscript scripts/gene_evidence.R --area Dorsal_gm \
#     --tmm_dir results/singleinput_full/timecourse/masigpro_expression \
#     --sample_metadata assets/configs/samplesheet_l3_full.csv \
#     --baseline_group healthy --group_order SCI,bPAC \
#     --list_file ~/old_masigpro/MaSigPro_areas_caudal/roi_Dorsal_gm/output_sig_pvalues_bPACvsSCI_Dorsal_gm.txt \
#     --universe_file ~/old_masigpro/MaSigPro_areas_caudal/roi_Dorsal_gm/initial_filtered_genes_Dorsal_gm.txt \
#     --perm_lists results/permutation_endtoend_lists/perm_lists --outdir results/gene_evidence

suppressPackageStartupMessages(library(optparse))

.this_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})

option_list <- list(
  make_option("--area", type = "character", default = ""),
  make_option("--tmm_dir", type = "character", default = ""),
  make_option("--sample_metadata", type = "character", default = ""),
  make_option("--baseline_group", type = "character", default = ""),
  make_option("--group_order", type = "character", default = ""),
  make_option("--list_file", type = "character", default = "",
              help = "tab-separated file, first column = gene; first line is a header"),
  make_option("--universe_file", type = "character", default = ""),
  make_option("--perm_lists", type = "character", default = "",
              help = "folder with the *_perm*.tsv files of permutation_endtoend.R --save_perm_lists"),
  make_option("--degree", type = "integer", default = 2),
  make_option("--Q", type = "double", default = 0.05),
  make_option("--outdir", type = "character", default = "results/gene_evidence")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (!nzchar(opt$area) || !nzchar(opt$tmm_dir) || !nzchar(opt$sample_metadata) ||
    !nzchar(opt$list_file))
  stop("--area, --tmm_dir, --sample_metadata and --list_file are required")

suppressPackageStartupMessages({
  library(maSigPro)
  library(edgeR)
})
source(file.path(.this_dir, "..", "bin", "masigpro_utils.R"))   # read_meta, build_design, split_arg
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

a <- opt$area
base <- opt$baseline_group
group_order <- split_arg(opt$group_order)
read_tab <- function(path) {
  as.matrix(read.table(path, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                       stringsAsFactors = FALSE))
}

meta <- read_meta(opt$sample_metadata)
cpm <- read_tab(file.path(opt$tmm_dir, a, "tmm_cpm.tsv"))
cnt <- read_tab(file.path(opt$tmm_dir, a, "pseudobulk_counts.tsv"))
cnt <- cnt[rownames(cpm), colnames(cpm)]
m <- meta[match(colnames(cpm), meta$sample), ]
if (anyNA(m$sample)) stop("samples of tmm_cpm.tsv not in the sample metadata")

lines <- readLines(opt$list_file)
genes <- gsub("\"", "", sub("\t.*$", "", lines[-1]))
genes <- unique(genes[nzchar(genes)])
if (!length(genes)) stop("no genes in ", opt$list_file)
uni <- rownames(cpm)
if (nzchar(opt$universe_file)) uni <- intersect(rownames(cpm), scan(opt$universe_file, what = "", quiet = TRUE))
cat(sprintf("[%s] list %d genes (%d in the filtered set); universe %d genes; %d filtered genes\n",
            a, length(genes), sum(genes %in% rownames(cpm)), length(uni), nrow(cpm)))

normf <- setNames(calcNormFactors(DGEList(counts = cnt))$samples$norm.factors, colnames(cnt))
libsize <- colSums(cnt)

d <- build_design(m, base, group_order, opt$degree)
if (!is.null(d$skip)) stop("cannot build the real design: ", d$skip)
smp <- rownames(d$design$dis)
X <- cbind(`(Intercept)` = 1, as.matrix(d$design$dis))
diff_idx <- which(grepl(paste(d$series[-1], collapse = "|"), colnames(X)))
sci_idx <- setdiff(2:ncol(X), diff_idx)
cat("design columns:", paste(colnames(X), collapse = ", "), "| diff terms:",
    paste(colnames(X)[diff_idx], collapse = ", "), "\n")

# BH over the universe (q_uni) and over all filtered genes (q_all) from one set of p-values
adj <- function(p) {
  q_all <- p.adjust(p, "BH")
  q_uni <- setNames(rep(NA_real_, length(p)), names(p))
  pu <- p[names(p) %in% uni]
  q_uni[names(pu)] <- p.adjust(pu, "BH")
  list(p = p, q_all = q_all, q_uni = q_uni)
}

# ---- edgeR QL tests on all filtered genes
y <- DGEList(counts = cnt[, smp, drop = FALSE], lib.size = libsize[smp], norm.factors = normf[smp])
yq <- estimateDisp(y, X)
fit <- glmQLFit(yq, X, robust = TRUE)
qtest <- function(idx) {
  if (!length(idx)) return(NULL)
  p <- glmQLFTest(fit, coef = idx)$table$PValue
  names(p) <- rownames(cnt)
  adj(p)
}
QL <- list(global = qtest(2:ncol(X)), sci = qtest(sci_idx), diff = qtest(diff_idx))

# ---- pairwise exactTest contrasts as in the pipeline
cond <- ifelse(m$group == base, base, paste(m$group, m$time, sep = "_"))
names(cond) <- m$sample
y2 <- DGEList(counts = cnt[, smp, drop = FALSE], group = factor(cond[smp]),
              lib.size = libsize[smp], norm.factors = normf[smp])
y2 <- estimateDisp(y2)
lv <- levels(y2$samples$group)
series <- unique(m$group[m$group != base])
ref <- intersect(group_order, series)[1]
if (is.na(ref)) ref <- series[1]
times <- sort(unique(m$time[m$group != base]))
pairs <- list()
for (s in series) for (t in times) {
  l2 <- paste(s, t, sep = "_")
  if (base %in% lv && l2 %in% lv) pairs[[paste0(l2, "_vs_", base)]] <- c(base, l2)
}
for (s in setdiff(series, ref)) for (t in times) {
  l1 <- paste(ref, t, sep = "_"); l2 <- paste(s, t, sep = "_")
  if (l1 %in% lv && l2 %in% lv) pairs[[paste0(l2, "_vs_", l1)]] <- c(l1, l2)
}
PW <- lapply(pairs, function(pr) {
  tb <- exactTest(y2, pair = pr)$table
  p <- tb$PValue; names(p) <- rownames(cnt)
  r <- adj(p); r$logFC <- setNames(tb$logFC, rownames(cnt)); r
})
cat("pairwise contrasts:", paste(names(PW), collapse = ", "), "\n")
ref_pairs <- names(PW)[vapply(pairs[names(PW)], function(pr) pr[1] != base, logical(1))]
cat("series-vs-reference contrasts:", paste(ref_pairs, collapse = ", "), "\n")

# ---- maSigPro p.vector with the F reference (universe, rounded CPM as in the pipeline)
mm <- round(cpm[uni, smp, drop = FALSE])
pvf <- p.vector(mm, d$design, Q = opt$Q, MT.adjust = "BH", counts = TRUE, min.obs = min(6, ncol(mm)))
pv <- as.numeric(pvf$p.vector)
if (length(pv) != nrow(mm)) stop("p.vector returned ", length(pv), " p-values for ", nrow(mm), " genes")
names(pv) <- rownames(mm)
k <- qr(cbind(1, as.matrix(d$design$dis)))$rank - 1; n <- ncol(mm)   # tested df
pF <- pf(qchisq(pv, df = k, lower.tail = FALSE) / k, k, n - k - 1, lower.tail = FALSE)
NBF <- list(p = pF, q_uni = p.adjust(pF, "BH"))

# ---- chance-call rate from the shuffled-label runs of the NB pipeline
chance <- list(diff = setNames(rep(NA_real_, length(genes)), genes),
               sci = setNames(rep(NA_real_, length(genes)), genes))
n_perm <- NA
if (nzchar(opt$perm_lists) && dir.exists(opt$perm_lists)) {
  fs <- list.files(opt$perm_lists, pattern = sprintf("_%s_perm[0-9]+\\.tsv$", a), full.names = TRUE)
  fs <- fs[!grepl("_perm000\\.tsv$", fs)]
  n_perm <- length(fs)
  if (n_perm) {
    hit_diff <- setNames(numeric(length(genes)), genes); hit_sci <- hit_diff
    for (f in fs) {
      pl <- read.delim(f, stringsAsFactors = FALSE)
      if (!nrow(pl)) next
      dd <- unique(pl$gene[grepl("vs", pl$list)]); ss <- unique(pl$gene[!grepl("vs", pl$list)])
      hit_diff[genes %in% dd] <- hit_diff[genes %in% dd] + 1
      hit_sci[genes %in% ss] <- hit_sci[genes %in% ss] + 1
    }
    chance$diff[] <- hit_diff / n_perm; chance$sci[] <- hit_sci / n_perm
  }
  cat("shuffles read:", n_perm, "\n")
}

# ---- assemble
lcpm <- log2(cpm + 1)
auc <- function(g, pr) {
  xt <- lcpm[g, names(cond)[cond == pr[2]]]; xc <- lcpm[g, names(cond)[cond == pr[1]]]
  v <- mean(outer(xt, xc, ">") + 0.5 * outer(xt, xc, "=="))
  max(v, 1 - v)
}
getp <- function(x, g, f) if (is.null(x) || !g %in% names(x[[f]])) NA_real_ else x[[f]][[g]]
rows <- lapply(genes, function(g) {
  inf <- g %in% rownames(cnt)
  pp <- vapply(PW, function(r) if (inf) r$p[[g]] else NA_real_, numeric(1))
  bp <- if (inf && any(!is.na(pp))) names(PW)[which.min(pp)] else NA_character_
  dpp <- if (length(ref_pairs)) vapply(PW[ref_pairs], function(r) if (inf) r$p[[g]] else NA_real_, numeric(1)) else numeric(0)
  dbp <- if (length(dpp) && any(!is.na(dpp))) ref_pairs[which.min(dpp)] else NA_character_
  data.frame(
    gene = g, in_filtered = inf, in_universe = g %in% uni,
    ql_global_p = getp(QL$global, g, "p"), ql_global_q_uni = getp(QL$global, g, "q_uni"),
    ql_sci_p = getp(QL$sci, g, "p"), ql_sci_q_uni = getp(QL$sci, g, "q_uni"),
    ql_diff_p = getp(QL$diff, g, "p"), ql_diff_q_uni = getp(QL$diff, g, "q_uni"),
    ql_diff_q_all = getp(QL$diff, g, "q_all"),
    best_pair = bp,
    best_pair_logFC = if (is.na(bp)) NA_real_ else PW[[bp]]$logFC[[g]],
    best_pair_p = if (is.na(bp)) NA_real_ else PW[[bp]]$p[[g]],
    best_pair_q_uni = if (is.na(bp)) NA_real_ else PW[[bp]]$q_uni[[g]],
    best_pair_q_all = if (is.na(bp)) NA_real_ else PW[[bp]]$q_all[[g]],
    best_pair_auc = if (is.na(bp)) NA_real_ else auc(g, pairs[[bp]]),
    diffpair_best = dbp,
    diffpair_logFC = if (is.na(dbp)) NA_real_ else PW[[dbp]]$logFC[[g]],
    diffpair_p = if (is.na(dbp)) NA_real_ else PW[[dbp]]$p[[g]],
    diffpair_q_uni = if (is.na(dbp)) NA_real_ else PW[[dbp]]$q_uni[[g]],
    diffpair_q_all = if (is.na(dbp)) NA_real_ else PW[[dbp]]$q_all[[g]],
    diffpair_auc = if (is.na(dbp)) NA_real_ else auc(g, pairs[[dbp]]),
    nb_F_p = if (g %in% names(NBF$p)) NBF$p[[g]] else NA_real_,
    nb_F_q_uni = if (g %in% names(NBF$q_uni)) NBF$q_uni[[g]] else NA_real_,
    chance_rate_diff = chance$diff[[g]], chance_rate_sci = chance$sci[[g]],
    stringsAsFactors = FALSE)
})
ev <- do.call(rbind, rows)
qmin <- apply(ev[, c("ql_global_q_uni", "ql_sci_q_uni", "ql_diff_q_uni", "nb_F_q_uni", "best_pair_q_uni")],
              1, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))
gq <- apply(ev[, c("ql_global_q_uni", "ql_sci_q_uni", "ql_diff_q_uni", "nb_F_q_uni")],
            1, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))
ev$tier <- ifelse(!is.na(ev$best_pair_q_all) & ev$best_pair_q_all < 0.05, "A",
           ifelse(!is.na(ev$best_pair_q_uni) & ev$best_pair_q_uni < 0.05, "A2",
           ifelse(!is.na(gq) & gq < 0.05, "B",
           ifelse(!is.na(qmin) & qmin < 0.2, "C", "D"))))
dq <- apply(ev[, c("diffpair_q_uni", "ql_diff_q_uni", "nb_F_q_uni")], 1,
            function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))
ev$tier_diff <- ifelse(!is.na(ev$diffpair_q_all) & ev$diffpair_q_all < 0.05, "A",
                ifelse(!is.na(ev$diffpair_q_uni) & ev$diffpair_q_uni < 0.05, "A2",
                ifelse(!is.na(ev$ql_diff_q_uni) & ev$ql_diff_q_uni < 0.05, "B",
                ifelse(!is.na(dq) & dq < 0.2, "C", "D"))))
ev <- ev[order(ev$tier_diff, ev$diffpair_p), ]
out <- file.path(opt$outdir, paste0("gene_evidence_", a, ".tsv"))
write.table(ev, out, sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("\n[%s] evidence tiers for %d list genes (A: pairwise edgeR FDR<0.05 over all genes; A2: over the universe; B: calibrated global test FDR<0.05; C: FDR<0.2; D: none)\n",
            a, nrow(ev)))
print(table(factor(ev$tier, levels = c("A", "A2", "B", "C", "D"))))
cat("\nbPACvsSCI-specific tiers (series-vs-reference contrasts and difference-term tests only):\n")
print(table(factor(ev$tier_diff, levels = c("A", "A2", "B", "C", "D"))))
if (any(!is.na(ev$chance_rate_diff))) {
  cat(sprintf("\nchance call rate in the NB pipeline's bPACvsSCI list over %d shuffles: median %.2f; genes called in >= 5%% of shuffles: %d of %d\n",
              n_perm, median(ev$chance_rate_diff, na.rm = TRUE),
              sum(ev$chance_rate_diff >= 0.05, na.rm = TRUE), sum(!is.na(ev$chance_rate_diff))))
  print(table(tier = ev$tier, called_in_5pct_or_more_of_shuffles = ev$chance_rate_diff >= 0.05))
}
cat("\nwritten", out, "\n")
