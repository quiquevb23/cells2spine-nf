#!/usr/bin/env Rscript
# Gene-set tests of bPAC vs SCI (many small, coordinated changes).
#
# Single-gene tests with 3 vs 3 replicates cannot resolve changes well under 2-fold. A gene-set test
# asks instead whether a SET of genes shifts between bPAC and SCI as a group, which can be detected
# even when no single gene is significant. Two standard limma tests on voom-transformed pseudobulk:
#   camera  competitive: does the set move more than the other genes? (accounts for inter-gene
#           correlation, robust default)
#   fry     self-contained: does the set move at all? (rotation test; more sensitive, also flags sets
#           that move with everything else)
# Contrasts (bPAC minus SCI, same time point; baseline samples only help estimate the variance):
#   bPAC_vs_SCI_t<time> for every non-baseline time point, and bPAC_vs_SCI_avg (mean over time points)
#
# Null for the same question: the bPAC / SCI labels are shuffled among the samples of the same time
# point (--nperm times; time and baseline fixed) and the whole analysis is repeated. The number of sets
# with FDR < 0.05 on the real labels is compared with the shuffled ones (null_summary.csv). A result only
# counts if the real labels give clearly more significant sets than the shuffles.
#
# Gene sets: GO Biological Process from the organism's OrgDb (default; ancestors included, size
# --min_size..--max_size), and/or your own sets with --sets (a .gmt file, or a folder of .txt files with
# one gene symbol per line; the file name is the set name).
#
# Usage (from the clone that has results/singleinput_full; light, compute node):
#   Rscript scripts/geneset_test.R \
#     --tmm_dir results/singleinput_full/timecourse/masigpro_expression \
#     --sample_metadata assets/configs/samplesheet_l3_full.csv \
#     --baseline_group healthy --ref SCI --other bPAC --organism rat \
#     --universe_dir ~/old_masigpro/MaSigPro_areas_caudal --nperm 20 --outdir results/geneset_test
# Output: <outdir>/<area>/<contrast>_<camera|fry>.tsv (real labels, every set), <outdir>/null_summary.csv

suppressPackageStartupMessages({
  library(optparse)
  library(parallel)
})

option_list <- list(
  make_option("--tmm_dir", type = "character", default = "",
              help = "masigpro_expression folder (has <area>/pseudobulk_counts.tsv and tmm_cpm.tsv)"),
  make_option("--sample_metadata", type = "character", default = "",
              help = "CSV with sample, condition, time, group (the samplesheet works)"),
  make_option("--baseline_group", type = "character", default = "healthy"),
  make_option("--ref", type = "character", default = "SCI", help = "reference series"),
  make_option("--other", type = "character", default = "bPAC", help = "series compared with --ref"),
  make_option("--areas", type = "character", default = "Dorsal_gm,Medial_gm,Ventral_gm"),
  make_option("--universe_dir", type = "character", default = "",
              help = "optional: restrict to <dir>/roi_<area>/initial_filtered_genes_<area>.txt"),
  make_option("--organism", type = "character", default = "rat", help = "rat | mouse | human"),
  make_option("--no_go", action = "store_true", default = FALSE, help = "skip GO BP sets"),
  make_option("--sets", type = "character", default = "",
              help = "optional: .gmt file or folder of .txt gene lists (your own gene sets)"),
  make_option("--min_size", type = "integer", default = 15),
  make_option("--max_size", type = "integer", default = 500),
  make_option("--fdr", type = "double", default = 0.05),
  make_option("--nperm", type = "integer", default = 20, help = "within-time label shuffles for the null"),
  make_option("--seed", type = "integer", default = 1),
  make_option("--cores", type = "integer", default = 1),
  make_option("--outdir", type = "character", default = "results/geneset_test")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (!nzchar(opt$tmm_dir) || !nzchar(opt$sample_metadata))
  stop("--tmm_dir and --sample_metadata are required")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

orgpkg <- switch(opt$organism, rat = "org.Rn.eg.db", mouse = "org.Mm.eg.db", human = "org.Hs.eg.db",
                 stop("--organism must be rat, mouse or human"))
areas <- trimws(strsplit(opt$areas, ",")[[1]])
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(opt$seed)

meta <- read.csv(opt$sample_metadata, stringsAsFactors = FALSE, check.names = FALSE)
need <- c("sample", "time", "group")
if (!all(need %in% names(meta))) stop("sample_metadata needs columns: ", paste(need, collapse = ", "))
meta$time <- as.numeric(meta$time)

read_tab <- function(path) {
  as.matrix(read.table(path, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                       stringsAsFactors = FALSE))
}

# ---------------------------------------------------------------- gene sets
read_user_sets <- function(path) {
  if (!nzchar(path)) return(list())
  if (dir.exists(path)) {
    fs <- list.files(path, pattern = "\\.txt$", full.names = TRUE)
    s <- lapply(fs, function(f) unique(trimws(scan(f, what = "", quiet = TRUE))))
    names(s) <- paste0("USER:", sub("\\.txt$", "", basename(fs)))
    return(s)
  }
  if (!file.exists(path)) stop("--sets not found: ", path)
  ln <- strsplit(readLines(path), "\t")
  s <- lapply(ln, function(x) unique(x[-(1:2)]))
  names(s) <- paste0("USER:", vapply(ln, `[`, "", 1))
  s
}

go_sets <- function(genes) {
  suppressPackageStartupMessages(library(orgpkg, character.only = TRUE))
  db <- get(orgpkg)
  ann <- suppressMessages(AnnotationDbi::select(db, keys = genes, keytype = "SYMBOL",
                                                columns = c("GOALL", "ONTOLOGYALL")))
  ann <- ann[!is.na(ann$GOALL) & ann$ONTOLOGYALL == "BP", c("SYMBOL", "GOALL")]
  s <- lapply(split(ann$SYMBOL, ann$GOALL), unique)
  s
}

go_names <- function(ids) {
  ids <- sub("^GO:BP:", "", ids)
  out <- tryCatch({
    suppressPackageStartupMessages(library(GO.db))
    tt <- AnnotationDbi::Term(ids)
    ifelse(is.na(tt), ids, tt)
  }, error = function(e) ids)
  unname(out)
}

# ---------------------------------------------------------------- tests
within_time_groups <- function(m) {
  g <- m$group
  for (tt in unique(m$time)) {
    s <- which(m$time == tt & m$group != opt$baseline_group)
    if (length(s) > 1) g[s] <- m$group[s][sample.int(length(s))]
  }
  g
}

# design ~ 0 + level, level = base | <group>_t<time>; contrasts bPAC - SCI per time and averaged
build <- function(groups, time) {
  lev <- ifelse(groups == opt$baseline_group, "base", paste0(groups, "_t", time))
  f <- factor(lev)
  X <- model.matrix(~ 0 + f)
  colnames(X) <- levels(f)
  times <- sort(unique(time[groups != opt$baseline_group]))
  cons <- list()
  for (tt in times) {
    a <- paste0(opt$other, "_t", tt); b <- paste0(opt$ref, "_t", tt)
    if (!all(c(a, b) %in% colnames(X))) next
    v <- setNames(numeric(ncol(X)), colnames(X)); v[a] <- 1; v[b] <- -1
    cons[[paste0(opt$other, "_vs_", opt$ref, "_t", tt)]] <- v
  }
  if (length(cons) > 1) cons[[paste0(opt$other, "_vs_", opt$ref, "_avg")]] <- Reduce(`+`, cons) / length(cons)
  list(X = X, cons = cons)
}

run_tests <- function(y, groups, time, index) {
  b <- build(groups, time)
  v <- voom(y, b$X)
  out <- list()
  for (cn in names(b$cons)) {
    out[[paste0(cn, "_camera")]] <- camera(v, index, b$X, contrast = b$cons[[cn]])
    out[[paste0(cn, "_fry")]]    <- fry(v, index, b$X, contrast = b$cons[[cn]])
  }
  out
}

n_sig <- function(tab) as.numeric(sum(tab$FDR < opt$fdr, na.rm = TRUE))

# ---------------------------------------------------------------- main
user_sets <- read_user_sets(opt$sets)
nulls <- list()
for (a in areas) {
  fc <- file.path(opt$tmm_dir, a, "pseudobulk_counts.tsv")
  fm <- file.path(opt$tmm_dir, a, "tmm_cpm.tsv")
  if (!file.exists(fc) || !file.exists(fm)) { message("[skip] ", a, ": missing input"); next }
  cpm <- read_tab(fm)
  cnt <- read_tab(fc)[rownames(cpm), colnames(cpm)]       # genes kept by the pipeline's filterByExpr
  m <- meta[match(colnames(cnt), meta$sample), ]
  if (anyNA(m$sample)) stop(a, ": samples not in the sample metadata")

  y <- calcNormFactors(DGEList(counts = cnt))              # TMM on the full filtered set
  if (nzchar(opt$universe_dir)) {
    uf <- file.path(opt$universe_dir, paste0("roi_", a), paste0("initial_filtered_genes_", a, ".txt"))
    if (!file.exists(uf)) stop("universe file not found: ", uf)
    keep <- rownames(y) %in% scan(uf, what = "", quiet = TRUE)
    y <- y[keep, , keep.lib.sizes = TRUE]
  }

  sets <- c(if (!opt$no_go) go_sets(rownames(y)) else list(), user_sets)
  index <- ids2indices(sets, rownames(y))
  sz <- lengths(index)
  index <- index[sz >= opt$min_size & sz <= opt$max_size]
  cat(sprintf("[%s] %d genes, %d samples, %d gene sets (%d-%d genes)\n", a, nrow(y), ncol(y),
              length(index), opt$min_size, opt$max_size))
  if (!length(index)) next

  # real labels
  real <- run_tests(y, m$group, m$time, index)
  adir <- file.path(opt$outdir, a)
  dir.create(adir, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(real)) {
    tab <- real[[nm]]
    ids <- rownames(tab)
    nms <- ids
    isgo <- grepl("^GO:", ids)
    if (any(isgo)) nms[isgo] <- go_names(ids[isgo])
    tab <- cbind(set = ids, name = nms, tab)
    write.table(tab, file.path(adir, paste0(nm, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    top <- head(tab[order(tab$PValue), c("name", "NGenes", "Direction", "PValue", "FDR")], 8)
    cat(sprintf("  %s: %d sets with FDR < %g\n", nm, n_sig(tab), opt$fdr))
    if (n_sig(tab) > 0) print(top, row.names = FALSE)
  }

  # within-time shuffles (never the real assignment)
  seen <- paste(m$group, collapse = ",")
  perms <- list()
  tries <- 0
  while (length(perms) < opt$nperm && tries < 5000) {
    tries <- tries + 1
    g <- within_time_groups(m)
    k <- paste(g, collapse = ",")
    if (k %in% seen) next
    seen <- c(seen, k)
    perms[[length(perms) + 1]] <- g
  }
  pr <- mclapply(perms, function(g) {
    r <- tryCatch(run_tests(y, g, m$time, index), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    vapply(r, n_sig, numeric(1))
  }, mc.cores = opt$cores)
  pr <- do.call(rbind, pr[!vapply(pr, is.null, logical(1))])
  for (nm in names(real)) {
    p <- if (!is.null(pr) && nm %in% colnames(pr)) pr[, nm] else numeric(0)
    nulls[[length(nulls) + 1]] <- data.frame(
      area = a, test = nm, real_n_sig = n_sig(real[[nm]]), n_perm = length(p),
      perm_mean = round(mean(p), 1), perm_median = median(p), perm_max = if (length(p)) max(p) else NA,
      perm_frac_ge_real = if (length(p)) round(mean(p >= n_sig(real[[nm]])), 3) else NA)
  }
}

if (length(nulls)) {
  ns <- do.call(rbind, nulls)
  write.csv(ns, file.path(opt$outdir, "null_summary.csv"), row.names = FALSE)
  cat("\nReal labels vs within-time shuffles: number of gene sets with FDR <", opt$fdr, "\n")
  cat("perm_frac_ge_real = share of shuffles with at least as many significant sets as the real labels\n")
  cat("(small, e.g. <= 0.05, means the real result is unlikely under random bPAC/SCI labels)\n\n")
  print(ns, row.names = FALSE)
  cat("\nwritten", file.path(opt$outdir, "null_summary.csv"), "\n")
}
