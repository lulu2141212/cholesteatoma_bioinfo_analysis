#=============================================================================
# Pre‑processing script for GSE42256 (Agilent 4×44K two‑color microarray, GPL4133)
# Manuscript: Integrated bioinformatics analysis of core differentially expressed genes
# in two independent cohorts of middle ear cholesteatoma
# Note: Two‑color array: each array = cholesteatoma (green) + paired skin control (red)
#=============================================================================

library(limma)

set.seed(1234)

## -------------------------- Path setting --------------------------
raw_dir  <- "./rawdata/"
out_dir  <- "./output/"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## -------------------------- Step1: Read Agilent Feature Extraction TXT --------------------------
targets <- readTargets(file.path(raw_dir, "GSE42256_targets.txt"), sep = "\t")
rg <- read.maimages(targets$FileName, source = "agilent", path = raw_dir)

## -------------------------- Step2: Background correction & normalization --------------------------
rg.bc <- backgroundCorrect(rg, method = "normexp", offset = 50)
norm_data <- normalizeQuantiles(rg.bc)

## -------------------------- Step3: Split dual‑channel into independent samples --------------------------
expr_g <- norm_data$G   # green: cholesteatoma
expr_r <- norm_data$R   # red: paired skin

expr_combined <- cbind(expr_g, expr_r)
sample_id_g <- paste0(targets$GSM_ID, "_Chol")
sample_id_r <- paste0(targets$GSM_ID, "_Skin")
colnames(expr_combined) <- c(sample_id_g, sample_id_r)

## -------------------------- Step4: Probe annotation GPL4133 --------------------------
gpl_anno <- read.delim(file.path(raw_dir, "GPL4133_annotation.txt"),
                       header = TRUE, stringsAsFactors = FALSE)
gpl_anno <- gpl_anno[, c("ID", "Gene_Symbol")]
colnames(gpl_anno) <- c("ProbeID", "GeneSymbol")
gpl_anno <- subset(gpl_anno, !is.na(GeneSymbol) & GeneSymbol != "")

probe_idx <- match(rownames(expr_combined), gpl_anno$ProbeID)
expr_anno <- expr_combined[!is.na(probe_idx), ]
gene_map  <- gpl_anno$GeneSymbol[probe_idx[!is.na(probe_idx)]]

## -------------------------- Step5: Collapse multiple probes to gene (median) --------------------------
expr_df <- data.frame(GeneSymbol = gene_map, expr_anno, check.names = FALSE)
gene_expr <- aggregate(. ~ GeneSymbol, data = expr_df, FUN = median)
rownames(gene_expr) <- gene_expr$GeneSymbol
gene_expr$GeneSymbol <- NULL

cat("Dimension after probe collapsing: genes =", nrow(gene_expr), ", samples =", ncol(gene_expr), "\n")

## -------------------------- Step6: Filter low‑intensity genes --------------------------
keep <- rowMeans(gene_expr) > quantile(rowMeans(gene_expr), probs = 0.05)
gene_expr_filtered <- gene_expr[keep, ]
cat("After low‑intensity filtering: genes =", nrow(gene_expr_filtered), "\n")

## -------------------------- Export --------------------------
saveRDS(gene_expr_filtered, file.path(out_dir, "GSE42256_expr_filtered.rds"))
write.csv(gene_expr_filtered, file.path(out_dir, "GSE42256_expr_filtered.csv"), row.names = TRUE)

sample_meta <- data.frame(
  SampleID = colnames(gene_expr_filtered),
  Group = c(rep("cholesteatoma", nrow(targets)), rep("skin", nrow(targets)))
)
write.csv(sample_meta, file.path(out_dir, "GSE42256_sample_metadata.csv"), row.names = FALSE)

cat("\n==== GSE42256 pre‑processing finished ====\n")
cat("Output files written to ./output/\n")
