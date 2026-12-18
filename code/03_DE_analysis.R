# 03_DE_analysis.R
# Differential expression analysis for two cohorts using limma
library(limma)

out_dir <- "./output/"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## GSE42256
expr42256 <- read.csv(file.path(out_dir, "GSE42256_expression_matrix.csv"), row.names = 1)
meta42256 <- read.csv(file.path(out_dir, "GSE42256_sample_meta.csv"))
group42256 <- factor(meta42256$Group, levels = c("skin", "cholesteatoma"))
design42256 <- model.matrix(~ 0 + group42256)
colnames(design42256) <- levels(group42256)
contrast42256 <- makeContrasts(cholesteatoma - skin, levels = design42256)
fit42256 <- lmFit(expr42256, design42256)
fit42256 <- contrasts.fit(fit42256, contrast42256)
fit42256 <- eBayes(fit42256)
de42256 <- topTable(fit42256, coef = 1, number = Inf, adjust = "fdr")
write.csv(de42256, file.path(out_dir, "GSE42256_DE_results.csv"), row.names = TRUE)

## GSE116142
expr116142 <- read.csv(file.path(out_dir, "GSE116142_expression_matrix.csv"), row.names = 1)
meta116142 <- read.csv(file.path(out_dir, "GSE116142_sample_meta.csv"))
group116142 <- factor(meta116142$Group, levels = c("skin", "cholesteatoma"))
design116142 <- model.matrix(~ 0 + group116142)
colnames(design116142) <- levels(group116142)
contrast116142 <- makeContrasts(cholesteatoma - skin, levels = design116142)
fit116142 <- lmFit(expr116142, design116142)
fit116142 <- contrasts.fit(fit116142, contrast116142)
fit116142 <- eBayes(fit116142)
de116142 <- topTable(fit116142, coef = 1, number = Inf, adjust = "fdr")
write.csv(de116142, file.path(out_dir, "GSE116142_DE_results.csv"), row.names = TRUE)
