suppressPackageStartupMessages(library(ggplot2))
devtools::load_all(".")

gbm <- read.table("data/GSE159851_GBM.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")
met <- read.table("data/GSE159851_Metastasis.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")

p <- vizQuadrantScatter(
  df1 = gbm,
  df2 = met,
  name1 = "GBM",
  name2 = "Metastasis",
  merge_by = "Symbol",
  baseMean_cutoff = 10,
  padj_cutoff = 0.05,
  logfc_cutoff = 1,
  palette = "default",
  top_n_labels = 5
)

dir.create("/Users/me/.gemini/antigravity-ide/brain/6fe07255-c9e0-4892-8a0b-b605d64dd2c7/scratch", showWarnings = FALSE)
ggsave("/Users/me/.gemini/antigravity-ide/brain/6fe07255-c9e0-4892-8a0b-b605d64dd2c7/scratch/vizQuadrantScatter_test.pdf", plot = p, width = 8, height = 7)
ggsave("/Users/me/.gemini/antigravity-ide/brain/6fe07255-c9e0-4892-8a0b-b605d64dd2c7/scratch/vizQuadrantScatter_test.png", plot = p, width = 8, height = 7, dpi = 150)
