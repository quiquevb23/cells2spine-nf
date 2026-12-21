#!/usr/bin/env Rscript
# Exact permutation test of one pre-specified hypothesis: at a given time point, bPAC animals have
# LOWER vascular and oligodendrocyte gene programmes and HIGHER neuronal V-ATPase genes than SCI animals.
#
# Module genes = union of GO Biological Process terms (with descendants, from the organism's OrgDb):
#   vascular        blood vessel morphogenesis; vasculogenesis; VEGF signaling pathway   (expected Down)
#   oligodendrocyte oligodendrocyte differentiation; axon ensheathment                    (expected Down)
#   vATPase         synaptic vesicle lumen acidification; proton transmembrane transport  (expected Up)
# Per area and time point, every gene is z-scored over the non-baseline samples of that time point,
# a module score per sample is the mean z of its genes, and the statistic is
# mean(score in bPAC) - mean(score in SCI). Combined = sum over modules of (expected sign x statistic).
#
# With 3 + 3 animals at a time point there are choose(6, 3) = 20 ways to assign the labels. All 20 are
# enumerated; p_one_sided = share of labelings at least as extreme in the expected direction (minimum
# 1/20 = 0.05), p_two_sided uses |statistic| (minimum 2/20 = 0.10, because each labeling has a mirror).
# "All areas" sums the statistic over the areas for each labeling: the same animals are in every area,
# so this is the correct way to combine them (the areas are not independent replicates).
#
# Note: the hypothesis came from the Medial 10d gene-set result, so Medial 10d is not an independent
# test; Dorsal and Ventral at 10d are (same animals though), 30d is exploratory.
#
# Usage (light, any compute node):
#   Rscript scripts/exact_module_test.R \
#     --tmm_dir results/singleinput_full/timecourse/masigpro_expression \
#     --sample_metadata assets/configs/samplesheet_l3_full.csv \
#     --baseline_group healthy --ref SCI --other bPAC --organism rat \
#     --universe_dir ~/old_masigpro/MaSigPro_areas_caudal --outdir results/exact_module_test

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--tmm_dir", type = "character", default = ""),
  make_option("--sample_metadata", type = "character", default = ""),
  make_option("--baseline_group", type = "character", default = "healthy"),
  make_option("--ref", type = "character", default = "SCI"),
  make_option("--other", type = "character", default = "bPAC"),
  make_option("--areas", type = "character", default = "Dorsal_gm,Medial_gm,Ventral_gm"),
  make_option("--universe_dir", type = "character", default = ""),
  make_option("--organism", type = "character", default = "rat"),
  make_option("--outdir", type = "character", default = "results/exact_module_test")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (!nzchar(opt$tmm_dir) || !nzchar(opt$sample_metadata))
  stop("--tmm_dir and --sample_metadata are required")

orgpkg <- switch(opt$organism, rat = "org.Rn.eg.db", mouse = "org.Mm.eg.db", human = "org.Hs.eg.db",
                 stop("--organism must be rat, mouse or human"))
suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(GO.db)
  library(orgpkg, character.only = TRUE)
})
orgdb <- get(orgpkg)

MODULES <- list(
  vascular = c("blood vessel morphogenesis", "vasculogenesis",
               "vascular endothelial growth factor signaling pathway"),
  oligodendrocyte = c("oligodendrocyte differentiation", "axon ensheathment"),
  vATPase = c("synaptic vesicle lumen acidification", "proton transmembrane transport"))
EXPECTED <- c(vascular = -1, oligodendrocyte = -1, vATPase = 1)

areas <- trimws(strsplit(opt$areas, ",")[[1]])
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
meta <- read.csv(opt$sample_metadata, stringsAsFactors = FALSE, check.names = FALSE)
meta$time <- as.numeric(meta$time)

# module genes (symbols) from GO term names
go <- suppressMessages(AnnotationDbi::select(GO.db, keys = unique(unlist(MODULES)), keytype = "TERM",
                                             columns = c("GOID", "ONTOLOGY")))
go <- go[!is.na(go$GOID) & go$ONTOLOGY == "BP", ]
missing <- setdiff(unique(unlist(MODULES)), go$TERM)
if (length(missing)) warning("GO terms not found: ", paste(missing, collapse = "; "))
ann <- suppressMessages(AnnotationDbi::select(orgdb, keys = go$GOID, keytype = "GOALL", columns = "SYMBOL"))
mod_genes_all <- lapply(MODULES, function(tt) unique(na.omit(ann$SYMBOL[ann$GOALL %in% go$GOID[go$TERM %in% tt]])))

read_tab <- function(path) {
  as.matrix(read.table(path, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                       stringsAsFactors = FALSE))
}

rows <- list()
stats_by <- list()     # [[time]][[module]][[area]] -> signed statistic per labeling, named by its bPAC samples
real_key <- list()     # [[time]] -> name of the real labeling
for (a in areas) {
  f <- file.path(opt$tmm_dir, a, "tmm_cpm.tsv")
  if (!file.exists(f)) { message("[skip] ", a, ": no ", f); next }
  x <- log2(read_tab(f) + 1)
  if (nzchar(opt$universe_dir)) {
    uf <- file.path(opt$universe_dir, paste0("roi_", a), paste0("initial_filtered_genes_", a, ".txt"))
    if (!file.exists(uf)) stop("universe file not found: ", uf)
    x <- x[rownames(x) %in% scan(uf, what = "", quiet = TRUE), , drop = FALSE]
  }
  m <- meta[match(colnames(x), meta$sample), ]
  if (anyNA(m$sample)) stop(a, ": samples not in the sample metadata")
  times <- sort(unique(m$time[m$group %in% c(opt$ref, opt$other)]))

  for (tt in times) {
    smp <- which(m$time == tt & m$group %in% c(opt$ref, opt$other))
    real_other <- smp[m$group[smp] == opt$other]
    if (length(smp) < 4 || !length(real_other)) next
    splits <- combn(smp, length(real_other), simplify = FALSE)     # every possible "other" group
    is_real <- vapply(splits, function(s) setequal(s, real_other), logical(1))
    skey <- vapply(splits, function(s) paste(sort(colnames(x)[s]), collapse = "+"), character(1))
    key <- paste0("t", tt)
    real_key[[key]] <- skey[is_real]
    if (is.null(stats_by[[key]])) stats_by[[key]] <- list()
    xs <- x[, smp, drop = FALSE]
    sdv <- apply(xs, 1, sd)
    z <- (xs - rowMeans(xs)) / ifelse(sdv > 0, sdv, NA)
    colnames(z) <- as.character(smp)

    comb <- numeric(length(splits))
    for (mod in names(MODULES)) {
      g <- intersect(mod_genes_all[[mod]], rownames(z))
      score <- colMeans(z[g, , drop = FALSE], na.rm = TRUE)
      st <- vapply(splits, function(s) {
        o <- as.character(s); r <- setdiff(names(score), o)
        mean(score[o]) - mean(score[r])
      }, numeric(1))
      comb <- comb + EXPECTED[[mod]] * st
      if (is.null(stats_by[[key]][[mod]])) stats_by[[key]][[mod]] <- list()
      stats_by[[key]][[mod]][[a]] <- setNames(EXPECTED[[mod]] * st, skey)
      r0 <- st[is_real]
      rows[[length(rows) + 1]] <- data.frame(
        area = a, time = tt, module = mod, n_genes = length(g), expected = ifelse(EXPECTED[[mod]] < 0, "Down", "Up"),
        real_stat = round(r0, 3), observed = ifelse(r0 < 0, "Down", "Up"),
        rank_in_expected_dir = sum(EXPECTED[[mod]] * st >= EXPECTED[[mod]] * r0 - 1e-12),
        n_labelings = length(st),
        p_one_sided = mean(EXPECTED[[mod]] * st >= EXPECTED[[mod]] * r0 - 1e-12),
        p_two_sided = mean(abs(st) >= abs(r0) - 1e-12))
    }
    if (is.null(stats_by[[key]][["combined"]])) stats_by[[key]][["combined"]] <- list()
    stats_by[[key]][["combined"]][[a]] <- setNames(comb, skey)
    r0 <- comb[is_real]
    rows[[length(rows) + 1]] <- data.frame(
      area = a, time = tt, module = "combined", n_genes = NA, expected = "Up (signed sum)",
      real_stat = round(r0, 3), observed = ifelse(r0 < 0, "Down", "Up"),
      rank_in_expected_dir = sum(comb >= r0 - 1e-12), n_labelings = length(comb),
      p_one_sided = mean(comb >= r0 - 1e-12), p_two_sided = mean(abs(comb) >= abs(r0) - 1e-12))
  }
}

res <- do.call(rbind, rows)

# all areas combined: the same labeling of the same animals in every area -> sum the signed statistics
# (labelings matched by the names of the samples labelled bPAC)
allrows <- list()
for (key in names(stats_by)) {
  ri <- real_key[[key]]
  for (mod in names(stats_by[[key]])) {
    vs <- stats_by[[key]][[mod]]
    if (length(vs) < 2) next
    common <- Reduce(intersect, lapply(vs, names))
    if (!ri %in% common) next
    s <- Reduce(`+`, lapply(vs, function(v) v[common]))
    allrows[[length(allrows) + 1]] <- data.frame(
      area = "ALL_AREAS", time = as.numeric(sub("^t", "", key)), module = mod, n_genes = NA,
      expected = "signed sum", real_stat = round(s[ri], 3), observed = ifelse(s[ri] < 0, "against", "as expected"),
      rank_in_expected_dir = sum(s >= s[ri] - 1e-12), n_labelings = length(s),
      p_one_sided = mean(s >= s[ri] - 1e-12), p_two_sided = mean(abs(s) >= abs(s[ri]) - 1e-12))
  }
}
if (length(allrows)) res <- rbind(res, do.call(rbind, allrows))

# every labeling, per area and summed over areas: which grouping of the animals gives the most extreme
# signed statistic, and how it differs from the real one (animals moved between the groups)
lab_rows <- list()
for (key in names(stats_by)) {
  ri <- real_key[[key]]
  rset <- strsplit(ri, "+", fixed = TRUE)[[1]]
  for (mod in names(stats_by[[key]])) {
    vs <- stats_by[[key]][[mod]]
    common <- Reduce(intersect, lapply(vs, names))
    if (length(vs) > 1) vs[["ALL_AREAS"]] <- Reduce(`+`, lapply(vs, function(v) v[common]))
    for (ar in names(vs)) {
      v <- vs[[ar]]
      moved <- vapply(names(v), function(k) {
        l <- strsplit(k, "+", fixed = TRUE)[[1]]
        to_o <- setdiff(l, rset); to_r <- setdiff(rset, l)
        if (!length(to_o)) "real labeling" else
          paste0(paste(to_o, collapse = ","), " -> ", opt$other, "; ", paste(to_r, collapse = ","), " -> ", opt$ref)
      }, character(1))
      lab_rows[[length(lab_rows) + 1]] <- data.frame(
        area = ar, time = as.numeric(sub("^t", "", key)), module = mod,
        bPAC_group = names(v), signed_stat = round(as.numeric(v), 3),
        rank = rank(-as.numeric(v), ties.method = "min"), is_real = names(v) == ri,
        change_vs_real = unname(moved), row.names = NULL)
    }
  }
}
labs <- do.call(rbind, lab_rows)
labs <- labs[order(labs$time, labs$module, labs$area, labs$rank), ]
names(labs)[names(labs) == "bPAC_group"] <- paste0(opt$other, "_group")
write.csv(labs, file.path(opt$outdir, "all_labelings.csv"), row.names = FALSE)
res$p_one_sided <- round(res$p_one_sided, 3)
res$p_two_sided <- round(res$p_two_sided, 3)
res <- res[order(res$time, res$module, res$area), ]
write.csv(res, file.path(opt$outdir, "exact_module_test.csv"), row.names = FALSE)

cat("\nGenes per module (all GO genes before intersecting with the tested genes):",
    paste(sprintf("%s %d", names(mod_genes_all), lengths(mod_genes_all)), collapse = ", "), "\n")
cat("Exact permutation over all labelings of the animals at each time point.\n")
cat("rank_in_expected_dir = 1 means the real labeling is the most extreme of all in the expected direction;\n")
cat("p_one_sided minimum = 1/n_labelings (0.05 with 3 + 3 animals).\n\n")
print(res, row.names = FALSE)
cat("\nwritten", file.path(opt$outdir, "exact_module_test.csv"), "\n")

cat("\nAll labelings of the animals, combined score summed over areas (signed: higher = more as expected).\n")
cat("change_vs_real: animals that would have to swap groups to get that labeling.\n")
for (tt in sort(unique(labs$time))) {
  sub_ <- labs[labs$time == tt & labs$module == "combined" & labs$area == "ALL_AREAS", ]
  if (!nrow(sub_)) next
  cat(sprintf("\n== time %g, ALL_AREAS combined\n", tt))
  print(sub_[, c("rank", "signed_stat", "is_real", "change_vs_real")], row.names = FALSE)
}
cat("\nwritten", file.path(opt$outdir, "all_labelings.csv"), "(every area and module)\n")
