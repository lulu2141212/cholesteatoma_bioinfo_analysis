# 08_plot_correlation_fig1.R
# Plot logFC correlation scatter plot between two cohorts
library(dplyr)
library(ggplot2)

out_dir <- "./output/"
fig_dir <- "./figure/"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

de42256 <- read.csv(file.path(out_dir, "GSE42256_DE_results.csv"), row.names = 1)
de116142 <- read.csv(file.path(out_dir, "GSE116142_DE_results.csv"), row.names = 1)

de42256 <- de42256 %>% mutate(gene = rownames(.)) %>% select(gene, logFC)
de116142 <- de116142 %>% mutate(gene = rownames(.)) %>% select(gene, logFC)

fc_merge <- inner_join(de42256, de116142, by = "gene", suffix = c("_42256", "_116142"))

p <- ggplot(fc_merge, aes(x = logFC_42256, y = logFC_116142)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE, color = "red") +
  theme_bw() +
  xlab("logFC (GSE42256)") +
  ylab("logFC (GSE116142)")

ggsave(file.path(fig_dir, "Fig1_logFC_correlation.tiff"), p, width = 7, height = 6, dpi = 300)
