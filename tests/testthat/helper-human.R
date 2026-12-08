# Made-up human results, shared by the base_size, colour and no-bold tests.
.de_human <- function() {
  data.frame(
    symbol = c("TMPRSS2", "KLK3", "AR", "FKBP5", "NKX3-1", "KLK2", "PMEPA1",
               "MYC", "TP53", "CDKN1A", "EGR1", "FOS", "GAPDH", "ACTB"),
    log2FoldChange = c(4.2, 3.6, 2.8, 2.1, 1.6, 0.6, 0.4,
                       -0.5, -0.8, -1.7, -2.6, -3.4, 0.1, -0.1),
    padj = c(1e-30, 1e-24, 1e-18, 1e-12, 1e-8, 1e-3, 0.02,
             0.03, 1e-4, 1e-9, 1e-15, 1e-20, 0.6, 0.8),
    baseMean = c(820, 4300, 1500, 640, 980, 2100, 450,
                 3100, 1200, 760, 540, 690, 25000, 31000),
    stringsAsFactors = FALSE
  )
}

.ora_human <- function() {
  list(
    up = data.frame(
      term_name = c("Androgen receptor signaling pathway",
                    "Response to steroid hormone",
                    "Prostate gland development",
                    "Regulation of epithelial cell proliferation"),
      p.adjust = c(1e-8, 1e-6, 1e-4, 1e-2),
      pvalue = c(1e-9, 1e-7, 1e-5, 1e-3),
      GeneRatio = c("14/120", "11/120", "7/120", "5/120"),
      Count = c(14, 11, 7, 5),
      stringsAsFactors = FALSE
    ),
    down = data.frame(
      term_name = c("Cell cycle", "DNA replication", "Mitotic spindle assembly"),
      p.adjust = c(1e-7, 1e-5, 1e-3),
      pvalue = c(1e-8, 1e-6, 1e-4),
      GeneRatio = c("18/150", "9/150", "6/150"),
      Count = c(18, 9, 6),
      stringsAsFactors = FALSE
    )
  )
}

.gsea_human <- function() {
  genes <- c("TMPRSS2", "KLK3", "AR", "FKBP5", "NKX3-1", "KLK2", "PMEPA1",
             "STEAP2", "HOXB13", "FOXA1", "MYC", "E2F1", "MCM2", "PCNA",
             "CCNB1", "CDK1", "TOP2A", "MKI67", "AURKA", "BUB1")
  result <- data.frame(
    term_name = c("HALLMARK_ANDROGEN_RESPONSE", "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
                  "HALLMARK_PROTEIN_SECRETION", "HALLMARK_E2F_TARGETS",
                  "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MYC_TARGETS_V1",
                  "HALLMARK_HYPOXIA", "HALLMARK_APOPTOSIS"),
    NES = c(2.6, 1.9, 1.5, -2.4, -2.1, -1.6, 0.6, -0.5),
    padj = c(1e-6, 1e-4, 0.01, 1e-5, 1e-4, 0.02, 0.6, 0.7),
    pval = c(1e-7, 1e-5, 1e-3, 1e-6, 1e-5, 1e-3, 0.4, 0.5),
    size = c(100, 70, 90, 200, 190, 150, 180, 160),
    source = "HALLMARK",
    stringsAsFactors = FALSE
  )
  result$leadingEdge <- list(genes[1:6], genes[4:9], genes[7:10], genes[11:16],
                             genes[14:20], genes[11:14], genes[1:3], genes[18:20])
  ranks <- data.frame(
    symbol = genes,
    log2FoldChange = c(seq(4, 0.5, length.out = 10), seq(-0.5, -4, length.out = 10)),
    rank = 20:1,
    stringsAsFactors = FALSE
  )
  list(result = result, ranks = ranks)
}
