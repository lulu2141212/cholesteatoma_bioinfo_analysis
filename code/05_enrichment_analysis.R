# 05_enrichment_analysis.R
# GO and KEGG enrichment analysis for core consistent DEGs
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

out_dir <- "./output/"
fig_dir <- "./figure/"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

core_deg <- read.csv(file.path(out_dir, "core_consistent_DEGs.csv"))
gene_list <- core_deg$gene

# Gene symbol to Entrez ID
gene_id <- bitr(gene_list, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# GO enrichment
go_enrich <- enrichGO(gene = gene_id$ENTREZID,
                      OrgDb = org.Hs.eg.db,
                      keyType = "ENTREZID",
                      ont = "BP",
                      pAdjustMethod = "fdr",
                      qvalueCutoff = 0.05)
write.csv(as.data.frame(go_enrich), file.path(out_dir, "GO_BP_enrichment.csv"), row.names = FALSE)

# KEGG enrichment
kegg_enrich <- enrichKEGG(gene = gene_id$ENTREZID,
                          organism = "hsa",
                          pvalueCutoff = 0.05)
write.csv(as.data.frame(kegg_enrich), file.path(out_dir, "KEGG_enrichment.csv"), row.names = FALSE)

# Bubble plot for top 10 KEGG terms
kegg_top <- kegg_enrich %>% as.data.frame() %>% head(10)
p <- ggplot(kegg_top, aes(x = GeneRatio, y = reorder(Description, GeneRatio))) +
  geom_point(aes(size = Count, color = p.adjust)) +
  scale_color_continuous(low = "red", high = "blue") +
  theme_bw()
ggsave(file.path(fig_dir, "Fig_KEGG_bubble.tiff"), p, width = 8, height = 6, dpi = 300)
