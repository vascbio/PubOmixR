suppressPackageStartupMessages({
  library(ggplot2)
})
devtools::load_all(".")

dir.create("man/figures", showWarnings = FALSE, recursive = TRUE)

# 1. vizVolcano
res <- read.table("data/deseq2_GSE186297.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")
p_vol <- vizVolcano(res, lfc_threshold = 1, padj_cutoff = 0.05, top_n_labels = 10, gene_col = "Symbol")
ggsave("man/figures/vizVolcano.png", plot = p_vol, width = 6, height = 6, dpi = 150)

# 2. vizQuadrantScatter
gbm <- read.table("data/GSE159851_GBM.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")
met <- read.table("data/GSE159851_Metastasis.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")
p_quad <- vizQuadrantScatter(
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
ggsave("man/figures/vizQuadrantScatter.png", plot = p_quad, width = 7, height = 6, dpi = 150)

# 3. vizEnrichment
# Run ORA
ora_res <- runEnrichment(res, method = "gost", geneset = "KEGG", lfc_threshold = 1, padj_cutoff = 0.05, species = "mouse", gene_col = "Symbol")

if (!is.null(ora_res) && inherits(ora_res, "list")) {
    p_dot <- vizEnrichment(ora_res, type = "dot", showCategory = 8)
    ggsave("man/figures/vizEnrichment_dot.png", plot = p_dot, width = 10, height = 6, dpi = 150)
    
    p_bar <- vizEnrichment(ora_res, type = "bar", showCategory = 8)
    ggsave("man/figures/vizEnrichment_bar.png", plot = p_bar, width = 8, height = 5, dpi = 150)
}
