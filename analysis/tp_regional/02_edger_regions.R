#!/usr/bin/env Rscript
# TP regional validation, step 2: region-vs-rest edgeR LRT per timepoint, paired by animal.
# Usage: Rscript 02_edger_regions.R OUT_DIR
# Needs edgeR (the r-enrichment / rpy2 containers have it). Not for the login node.
suppressMessages(library(edgeR))
out <- commandArgs(TRUE)[1]
cnt  <- read.csv(file.path(out, "pseudobulk_counts.csv"), row.names = 1, check.names = FALSE)
meta <- read.csv(file.path(out, "pseudobulk_meta.csv"), stringsAsFactors = FALSE)
rownames(meta) <- meta$col
cnt <- as.matrix(cnt[, meta$col])

# compartment genes from Skinnider 2024
genes <- list(
  scar    = c("Col6a3","Col4a2","Mmp2","Mmp14","Pf4","Cd74","C1s1","C1ra"),
  barrier = c("Fxyd5","Tuba1c","Arpc1b","Id3","Fabp7","Ucma","Prelp","Sctr","Rnase4"),
  spared  = c("Slc12a5","Kcnc2","Nrsn1","Bend6","Scrt1","Nptx1"))
gset <- stack(genes); names(gset) <- c("gene", "compartment")

regions <- c("lesion", "d250", "d500", "gt1000")
res_all <- list()
for (cond in c("crush_7d", "crush_2m")) {
  samples <- unique(meta$sample[meta$condition == cond])
  for (r in regions[regions != "gt1000"]) {
    # region-vs-rest within each animal: "rest" = animal total minus the region
    keep <- samples[paste0(samples, "|", r) %in% colnames(cnt)]
    if (length(keep) < 2) next
    reg  <- cnt[, paste0(keep, "|", r), drop = FALSE]
    tot  <- sapply(keep, function(s) rowSums(cnt[, meta$col[meta$sample == s], drop = FALSE]))
    rest <- tot - reg
    m <- cbind(reg, rest); colnames(m) <- c(paste0(keep, "_reg"), paste0(keep, "_rest"))
    animal <- factor(rep(keep, 2)); isreg <- factor(rep(c("rest", "reg"), each = length(keep)),
                                                    levels = c("rest", "reg"))
    y <- DGEList(m); k <- filterByExpr(y, group = isreg); y <- y[k, , keep.lib.sizes = FALSE]
    y <- calcNormFactors(y)
    d <- model.matrix(~ animal + isreg)
    y <- estimateDisp(y, d); fit <- glmFit(y, d); lrt <- glmLRT(fit, coef = ncol(d))
    tt <- topTags(lrt, n = Inf)$table; tt$gene <- rownames(tt)
    tt$condition <- cond; tt$region <- r
    write.csv(tt, file.path(out, sprintf("edger_%s_%s.csv", cond, r)), row.names = FALSE)
    res_all[[paste(cond, r)]] <- tt
    cat(sprintf("%s %s: %d genes tested, %d FDR<0.05\n", cond, r, nrow(tt), sum(tt$FDR < 0.05)))
  }
}
res <- do.call(rbind, res_all)
chk <- merge(gset, res[, c("gene","condition","region","logFC","FDR")], by = "gene")
chk <- chk[order(chk$compartment, chk$gene, chk$condition, chk$region), ]
write.csv(chk, file.path(out, "compartment_gene_check.csv"), row.names = FALSE)

# expected direction: scar/barrier up in lesion/d250, spared up (relative) far from the lesion
cat("\nMean logFC of compartment genes (region vs rest):\n")
print(round(tapply(chk$logFC, list(paste(chk$compartment, chk$condition), chk$region), mean), 2))
cat("\nShare of genes with expected sign (scar/barrier +, spared - in lesion; FDR<0.05 count in brackets):\n")
for (cond in unique(chk$condition)) for (r in regions[regions != "gt1000"]) {
  z <- chk[chk$condition == cond & chk$region == r, ]
  if (!nrow(z)) next
  exp_up <- z$compartment != "spared"
  ok <- ifelse(exp_up, z$logFC > 0, z$logFC < 0)
  cat(sprintf("%s %-6s: %d/%d expected sign (%d significant)\n", cond, r, sum(ok), nrow(z), sum(z$FDR < 0.05)))
}
