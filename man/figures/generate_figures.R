suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ggridges)
  library(dplyr)
})

source("R/runEnrichment.R")
source("R/vizEnrichment.R")
source("R/vizVolcano.R")
source("R/vizQuadrantScatter.R")
source("R/vizGSEAVolcano.R")

dir.create("man/figures", showWarnings = FALSE, recursive = TRUE)

res <- read.table("data/deseq2_GSE159851_GBM.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 1. GSEA
gsea_file <- "/Users/me/.gemini/antigravity-ide/brain/e2a2bc56-b60f-43d9-a9f7-fe2df5dee9d1/scratch/gsea_res.rds"
if (file.exists(gsea_file)) {
  gsea_res <- readRDS(gsea_file)
} else {
  gsea_res <- runEnrichment(res, method = "fgsea", geneset = "GO", subcategory = "BP")
}

p_gsea_volc <- vizEnrichment(gsea_res, type = "volcano")
ggsave("man/figures/vizEnrichment_volcano.png", plot = p_gsea_volc, width = 7, height = 5.5, dpi = 200)

p_gsea_bar <- vizEnrichment(gsea_res, type = "bar", showCategory = 8)
ggsave("man/figures/vizEnrichment_gsea_bar.png", plot = p_gsea_bar, width = 8, height = 5.5, dpi = 200)

p_gsea_ridge <- vizEnrichment(gsea_res, type = "ridge", showCategory = 8)
ggsave("man/figures/vizEnrichment_ridge.png", plot = p_gsea_ridge, width = 8.5, height = 6.5, dpi = 200)

# 2. ORA
ora_file <- "/Users/me/.gemini/antigravity-ide/brain/e2a2bc56-b60f-43d9-a9f7-fe2df5dee9d1/scratch/ora_res.rds"
if (file.exists(ora_file)) {
  ora_res <- readRDS(ora_file)
} else {
  ora_res <- runEnrichment(res, method = "gost", geneset = "GO", subcategory = "BP",
                           lfc_threshold = 1, padj_cutoff = 0.05, split_by_direction = TRUE)
}

p_ora_dot <- vizEnrichment(ora_res, type = "dot", showCategory = 8)
ggsave("man/figures/vizEnrichment_dot.png", plot = p_ora_dot, width = 10, height = 5.5, dpi = 200)

p_ora_bar <- vizEnrichment(ora_res, type = "bar", showCategory = 8)
ggsave("man/figures/vizEnrichment_bar.png", plot = p_ora_bar, width = 8, height = 5.5, dpi = 200)

# 3. vizGSEAVolcano
p_gsea_adv <- vizGSEAVolcano(
  gsea_res, 
  pathways = c("mitotic cell cycle", "defense response to symbiont"),
  padj_cutoff = 0.05,
  lfc_threshold = 1
)
ggsave("man/figures/vizGSEAVolcano.png", plot = p_gsea_adv, width = 8, height = 6, dpi = 200)

cat("All man/figures generated successfully!\n")
