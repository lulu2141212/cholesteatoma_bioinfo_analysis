# 06_prepare_PPI_input.R
# Export core DEG list for STRING PPI analysis
out_dir <- "./output/"

core_deg <- read.csv(file.path(out_dir, "core_consistent_DEGs.csv"))
write.table(core_deg$gene,
            file.path(out_dir, "core_DEG_for_STRING.txt"),
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)
