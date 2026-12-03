#!/usr/bin/env Rscript

# Activate renv project environment so packages are found
if (file.exists("renv.lock") && requireNamespace("renv", quietly = TRUE)) {
  renv::activate()
}

library(optparse)
library(clusterProfiler)
library(dplyr)
library(readr)
library(stringr)
library(tools)
library(ReactomePA)

option_list <- list(
  make_option(c("--deg_dir"), type="character", default=NULL,
              help="Directory containing DEG CSV files", metavar="character"),
  make_option(c("--output_dir"), type="character", default=NULL,
              help="Output directory for ORA results", metavar="character"),
  make_option(c("--organism"), type="character", default=NULL,
              help="rat, mouse or human (OrgDb, KEGG and Reactome annotation)", metavar="character")
)

opt <- parse_args(OptionParser(option_list=option_list))

# Organism annotation: OrgDb package, KEGG code, Reactome name (--organism)
ORGANISMS <- list(
  rat   = list(orgdb = "org.Rn.eg.db", kegg = "rno", reactome = "rat"),
  mouse = list(orgdb = "org.Mm.eg.db", kegg = "mmu", reactome = "mouse"),
  human = list(orgdb = "org.Hs.eg.db", kegg = "hsa", reactome = "human")
)
if (is.null(opt$organism) || !(opt$organism %in% names(ORGANISMS))) {
  stop("--organism must be one of: ", paste(names(ORGANISMS), collapse = ", "))
}
ORG <- ORGANISMS[[opt$organism]]
library(ORG$orgdb, character.only = TRUE)
orgdb <- get(ORG$orgdb)
cat("Organism:", opt$organism, "(", ORG$orgdb, "/ KEGG", ORG$kegg, "/ Reactome", ORG$reactome, ")\n")

if (is.null(opt$deg_dir) || is.null(opt$output_dir)) {
  stop("❌ Both --deg_dir and --output_dir must be specified")
}

cat("📂 Using DEG directory:", opt$deg_dir, "\n")
cat("📂 Output directory:", opt$output_dir, "\n")

# List area subfolders
area_dirs <- list.dirs(opt$deg_dir, recursive = FALSE)

if (length(area_dirs) == 0) {
  # No subfolders, fallback to deg_dir itself
  area_dirs <- opt$deg_dir
}


# Find CSV files matching pattern
#csv_files <- list.files(opt$deg_dir, pattern = "\\.csv$", full.names = TRUE)

#if (length(csv_files) == 0) {
#  cat("⚠️  No matching DEG CSV files found in:", opt$deg_dir, "\n")
#  quit(status = 1)
#}

if (!dir.exists(opt$output_dir)) dir.create(opt$output_dir, recursive = TRUE)

# Run one enrichment step; on error (e.g. KEGG unreachable from compute node,
# no genes mappable to Entrez) log a warning and continue with the next one.
try_step <- function(label, expr) {
  tryCatch(expr, error = function(e) {
    cat("[WARN]", label, "failed:", conditionMessage(e), "\n")
    NULL
  })
}

run_gsea_go <- function(ranked_genes, category, output_file) {
  set.seed(42)  # fgsea permutation seeds come from R's RNG: reproducible reruns
  gsea_result <- gseGO(
    geneList = ranked_genes,
    OrgDb = orgdb,
    keyType = "SYMBOL",
    ont = category,
    nPerm = 3000,
    minGSSize = 5,
    maxGSSize = 1000,
    pvalueCutoff = 0.1,
    verbose = TRUE
  )
  
  if (!is.null(gsea_result) && nrow(as.data.frame(gsea_result)) > 0) {
    write.csv(as.data.frame(gsea_result), output_file, row.names = FALSE)
  }
}


# Shared Entrez conversion for KEGG and Reactome
prepare_entrez_ranking <- function(ranked_genes) {
  # Map SYMBOL → ENTREZID and remove duplicates
  entrez_ids <- bitr(names(ranked_genes),
                     fromType = "SYMBOL",
                     toType = "ENTREZID",
                     OrgDb = orgdb) %>%
                distinct(ENTREZID, .keep_all = TRUE)

  # Merge ranking with Entrez IDs
  merged <- merge(
    data.frame(SYMBOL = names(ranked_genes), logFC = ranked_genes),
    entrez_ids,
    by = "SYMBOL"
  )
  
  # Create named numeric vector: names = Entrez IDs
  ranked_entrez <- setNames(as.numeric(merged$logFC), merged$ENTREZID)
  ranked_entrez <- ranked_entrez[order(ranked_entrez, decreasing = TRUE)]
  
  return(ranked_entrez)
}

run_gsea_kegg <- function(ranked_entrez, output_file) {
  set.seed(42)  # fgsea permutation seeds come from R's RNG: reproducible reruns
  gsea_result <- gseKEGG(
    geneList     = ranked_entrez,
    organism     = ORG$kegg,
    nPerm        = 3000,
    minGSSize    = 5,
    maxGSSize    = 1000,
    pvalueCutoff = 0.1,
    verbose      = TRUE
  )

  if (!is.null(gsea_result) && nrow(as.data.frame(gsea_result)) > 0) {
    gsea_result <- setReadable(gsea_result, OrgDb = orgdb, keyType = "ENTREZID")
    write.csv(as.data.frame(gsea_result), output_file, row.names = FALSE)

  }
}

run_gsea_reactome <- function(ranked_entrez, output_file) {
  set.seed(42)  # fgsea permutation seeds come from R's RNG: reproducible reruns
  gsea_result <- gsePathway(
    geneList     = ranked_entrez,
    organism     = ORG$reactome,
    nPerm        = 3000,
    minGSSize    = 5,
    maxGSSize    = 1000,
    pvalueCutoff = 0.1,
    verbose      = TRUE
  )

  if (!is.null(gsea_result) && nrow(as.data.frame(gsea_result)) > 0) {
    gsea_result <- setReadable(gsea_result, OrgDb = orgdb, keyType = "ENTREZID")
    write.csv(as.data.frame(gsea_result), output_file, row.names = FALSE)
  }
}

for (area_dir in area_dirs) {
  area_name <- basename(area_dir)
  cat("📂 Processing area:", area_name, "\n")

  csv_files <- list.files(area_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_files) == 0) {
    cat("⚠️  No DEG CSVs found in", area_dir, "\n")
    next
  }

  # Create area-specific output folder
  area_output_dir <- file.path(opt$output_dir, area_name)
  if (!dir.exists(area_output_dir)) dir.create(area_output_dir, recursive = TRUE)

  # ---- Then your existing csv_file loop goes here ----
  for (csv_file in csv_files) {
    cat("Processing cell type:", csv_file, "\n")
    deg_df <- read_csv(csv_file, show_col_types = FALSE)

    # Normalize column names
    if ("Z" %in% names(deg_df)) {
      deg_df <- deg_df %>% rename(logFC = Z)
    }
    if ("padj" %in% names(deg_df)) {
      deg_df <- deg_df %>% rename(adj.P.Val = padj)
    }

    required_cols <- c("gene", "logFC", "adj.P.Val")
    if (!all(required_cols %in% names(deg_df))) {
      cat("⚠️  Skipping file (missing required columns):", csv_file, "\n")
      next
    }

    # Prepare named vector for GSEA: names = gene symbols, values = logFC
    ranked_genes <- deg_df %>%
      filter(!is.na(gene), !is.na(logFC)) %>%
      distinct(gene, .keep_all = TRUE) %>%
      arrange(desc(logFC)) %>%
      {setNames(.$logFC, .$gene)}

    base_filename <- file_path_sans_ext(basename(csv_file))
  
    # Run GSEA for GO categories
    for (category in c("BP", "CC", "MF")) {
      out_file <- file.path(area_output_dir, paste0(base_filename, "_GSEA_GO_", category, ".csv"))
      try_step(paste("GSEA GO", category, base_filename), run_gsea_go(ranked_genes, category, out_file))
      }

    # Prepare Entrez once for both KEGG & Reactome
    ranked_entrez <- try_step(paste("Entrez mapping", base_filename), prepare_entrez_ranking(ranked_genes))
    if (is.null(ranked_entrez) || length(ranked_entrez) == 0) next
    
    # KEGG
    try_step(paste("GSEA KEGG", base_filename), run_gsea_kegg(ranked_entrez, file.path(area_output_dir, paste0(base_filename, "_GSEA_KEGG.csv"))))

    # Reactome
    try_step(paste("GSEA Reactome", base_filename), run_gsea_reactome(ranked_entrez, file.path(area_output_dir, paste0(base_filename, "_GSEA_Reactome.csv"))))
  }
}

cat("✅ GSEA analysis with GO, KEGG, and Reactome completed. Results saved in:", opt$output_dir)





#for (csv_file in csv_files) {
#  deg_df <- read_csv(csv_file, show_col_types = FALSE)

#  required_cols <- c("gene", "logFC")
#  if (!all(required_cols %in% names(deg_df))) {
#    cat("⚠️  Skipping file (missing required columns):", csv_file, "\n")
#    next
#  }
  
  # Prepare named vector for GSEA: names = gene symbols, values = logFC
#  ranked_genes <- deg_df %>%
#    filter(!is.na(gene), !is.na(logFC)) %>%
#    distinct(gene, .keep_all = TRUE) %>%
#    arrange(desc(logFC)) %>%
#    {setNames(.$logFC, .$gene)}
  
#  base_filename <- file_path_sans_ext(basename(csv_file))
  
  # Run GSEA for GO categories
#  for (category in c("BP", "CC", "MF")) {
#    out_file <- file.path(opt$output_dir, paste0(base_filename, "_GSEA_GO_", category, ".csv"))
#    run_gsea_go(ranked_genes, category, out_file)
#  }

  
  # Prepare Entrez once for both KEGG & Reactome
#  ranked_entrez <- prepare_entrez_ranking(ranked_genes)
  
  # KEGG
#  run_gsea_kegg(ranked_entrez, file.path(opt$output_dir, paste0(base_filename, "_GSEA_KEGG.csv")))
  
  # Reactome
#  run_gsea_reactome(ranked_entrez, file.path(opt$output_dir, paste0(base_filename, "_GSEA_Reactome.csv")))
#}

#cat("✅ GSEA analysis with GO, KEGG, and Reactome completed. Results saved in:", opt$output_dir, "\n")
