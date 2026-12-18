# 02_preprocess_GSE116142.R
# Preprocessing for GSE116142 (RNA-seq, FPKM matrix)
library(limma)

raw_dir <- "./rawdata/"
out_dir <- "./output/"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Load FPKM matrix downloaded from GEO
fpkm <- read.csv(file.path(raw_dir, "GSE116142_FPKM_matrix.csv"),
                 row.names = 1, check.names = FALSE)

# log2 transformation
expr_log2 <- log2(fpkm + 1)

# Sample metadata
meta <- data.frame(
  SampleID = colnames(expr_log2),
  Group = c("cholesteatoma", "skin",
            "cholesteatoma", "skin",
            "cholesteatoma", "skin")
)

# Export results
write.csv(expr_log2, file.path(out_dir, "GSE116142_expression_matrix.csv"), row.names = TRUE)
write.csv(meta, file.path(out_dir, "GSE116142_sample_meta.csv"), row.names = FALSE)
