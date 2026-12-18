# 04b_plot_venn_fig2.R
# Plot Venn diagram of DEGs from two cohorts
library(VennDiagram)

out_dir <- "./output/"
fig_dir <- "./figure/"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

# Read filtered DEGs
de42256 <- read.csv(file.path(out_dir, "GSE42256_DE_results.csv"), row.names = 1)
de116142 <- read.csv(file.path(out_dir, "GSE116142_DE_results.csv"), row.names = 1)

fdr_cutoff <- 0.05
fc_cutoff <- 1

deg42256 <- rownames(de42256[de42256$adj.P.Val < fdr_cutoff & abs(de42256$logFC) > fc_cutoff, ])
deg116142 <- rownames(de116142[de116142$adj.P.Val < fdr_cutoff & abs(de116142$logFC) > fc_cutoff, ])

venn.diagram(
  x = list(GSE42256 = deg42256, GSE116142 = deg116142),
  filename = file.path(fig_dir, "Fig2_venn.tiff"),
  height = 3000,
  width = 3000,
  resolution = 300,
  fill = c("#4472C4", "#ED7D31"),
  alpha = 0.5,
  cat.cex = 1.2,
  cex = 1.3
)
