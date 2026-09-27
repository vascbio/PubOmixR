suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ggridges)
  library(dplyr)
  library(ComplexHeatmap)
})

source("R/runEnrichment.R")
source("R/vizEnrichment.R")
source("R/vizVolcano.R")
source("R/vizQuadrantScatter.R")
source("R/vizGSEAVolcano.R")
source("R/vizRankScatter.R")
source("R/vizHomer.R")

dir.create("man/figures", showWarnings = FALSE, recursive = TRUE)

res_gbm <- read.table("inst/extdata/deseq2_GSE159851_GBM.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")
res_met <- read.table("inst/extdata/deseq2_GSE159851_Metastasis.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")

# 1. HOMER motif analysis
homer_data <- readHomerDir("inst/extdata/res_homer")
png("man/figures/vizHomer.png", width = 8, height = 7, units = "in", res = 300)
vizHomer(homer_data, top_n = 20)
dev.off()

# 2. Volcano plot
p_volc <- vizVolcano(res_gbm, lfc_threshold = 1, padj_cutoff = 0.05)
ggsave("man/figures/vizVolcano.png", plot = p_volc, width = 6.5, height = 5.5, dpi = 300)

# 3. GSEA
gsea_file <- Sys.getenv("PUBOMIXR_GSEA_CACHE")
if (nzchar(gsea_file) && file.exists(gsea_file)) {
  gsea_res <- readRDS(gsea_file)
} else {
  gsea_res <- runEnrichment(res_gbm, method = "fgsea", geneset = "GO", subcategory = "BP")
}

p_gsea_volc <- vizEnrichment(gsea_res, type = "volcano", top_n_labels = 10)
ggsave("man/figures/vizEnrichment_volcano.png", plot = p_gsea_volc, width = 7, height = 5.5, dpi = 300)

p_gsea_bar <- vizEnrichment(gsea_res, type = "bar", showCategory = 10)
ggsave("man/figures/vizEnrichment_gsea_bar.png", plot = p_gsea_bar, width = 8, height = 5.5, dpi = 300)

p_gsea_ridge <- vizEnrichment(gsea_res, type = "ridge", showCategory = 10)
ggsave("man/figures/vizEnrichment_ridge.png", plot = p_gsea_ridge, width = 8.5, height = 6.5, dpi = 300)

# 4. ORA
ora_file <- Sys.getenv("PUBOMIXR_ORA_CACHE")
if (nzchar(ora_file) && file.exists(ora_file)) {
  ora_res <- readRDS(ora_file)
} else {
  ora_res <- runEnrichment(res_gbm, method = "gost", geneset = "GO", subcategory = "BP",
                           DEG_lfc_threshold = 1, DEG_padj_threshold = 0.05, split_by_direction = TRUE)
}

p_ora_dot <- vizEnrichment(ora_res, type = "dot", showCategory = 10)
ggsave("man/figures/vizEnrichment_dot.png", plot = p_ora_dot, width = 12, height = 5.5, dpi = 300)

p_ora_bar <- vizEnrichment(ora_res, type = "bar", showCategory = 10)
ggsave("man/figures/vizEnrichment_bar.png", plot = p_ora_bar, width = 8.5, height = 6, dpi = 300)

# 5. vizGSEAVolcano
p_gsea_adv <- vizGSEAVolcano(
  gsea_res, 
  pathways = c("regulation of chromosome segregation", "defense response to virus"),
  padj_cutoff = 0.05,
  lfc_threshold = 1
)
ggsave("man/figures/vizGSEAVolcano.png", plot = p_gsea_adv, width = 8, height = 6, dpi = 300)

# 6. vizQuadrantScatter
p_quad <- vizQuadrantScatter(
  df1 = res_gbm, df2 = res_met,
  name1 = "GBM", name2 = "Metastasis",
  merge_by = "symbol",
  padj_cutoff = 0.05,
  logfc_cutoff = 1,
  top_n_labels = 5,
  show_counts = TRUE
)
ggsave("man/figures/vizQuadrantScatter.png", plot = p_quad, width = 6.5, height = 5.5, dpi = 300)

# 7. vizRankScatter
up_df <- read.csv("inst/extdata/up_motifs.csv")
down_df <- read.csv("inst/extdata/down_motifs.csv")
p_rank <- vizRankScatter(
  up_df = up_df,
  down_df = down_df,
  title = "Rank Scatter Plot",
  filename = "man/figures/vizRankScatter.png"
)

cat("All 10 man/figures generated successfully!\n")
