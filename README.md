# PubOmixR: Elegance and Simplicity in Multi-Omics Visualization (in development)

**PubOmixR** is a comprehensive and extremely user-friendly R package designed to bridge the gap between complex multi-omics data and stunning, publication-quality figures. 

Whether you are working with transcriptomics, genomics, or epigenomics, **PubOmixR** eliminates the pain of endless code-tweaking. It empowers researchers to transform raw analytical results into beautiful, journal-ready visualizations with just a few lines of code. 

If you have ever felt frustrated by the thought, *"I have the data, but I don't know how to draw a good plot,"* PubOmixR is built exactly for you.

---

## ✨ Key Features

* **🧬 Comprehensive Multi-Omics Support** Seamlessly process, analyze, and visualize diverse omics datasets, including RNA-seq (transcriptomics), WGS/WES (genomics), and methylation/ChIP-seq (epigenomics).
* **🎨 Publication-Ready by Default** Say goodbye to complex `ggplot2` parameter adjustments. PubOmixR comes with meticulously crafted built-in themes and color palettes tailored to meet the strict aesthetic standards of top-tier journals (e.g., *Nature*, *Science*, *Cell*).
* **🚀 "Zero-Friction" User Experience** Designed with beginners and clinicians in mind. The API is incredibly straightforward—achieve complex multi-omics integration and visualization with "one-click" style functions.
* **📊 Rich Visualization Gallery** Effortlessly generate high-quality heatmaps, volcano plots, PCA/UMAP scatter plots, violin plots, and multi-omics correlation networks out of the box.

---

## 🎯 Why Choose PubOmixR?

In modern bioinformatics, the hardest part often isn't running the pipeline—it's crafting the perfect figure for your manuscript. **PubOmixR** handles the heavy lifting of data reshaping and graphical mapping behind the scenes, allowing you to focus purely on the biology. You bring the data; we provide the aesthetics.

---

## 📦 Installation

You can install the development version of PubOmixR from GitHub with:

```R
# install.packages("devtools")
remotes::install_github("vascbio/PubOmixR")



## Usage

```r
library(PubOmixR)

# 1. Read HOMER known motif results
homer_data <- readHomerDir("/path/to/homer/output")

# 2. Visualize top 20 motifs
vizHomerBar(homer_data, top_n = 20)

# 3. Customize the plot
vizHomerBar(homer_data,
            top_n = 15,
            pvalue_col = "#4393C3",
            target_col = "#D6604D",
            title = "My Motif Enrichment")
```

## Usage: Volcano Plots

The `vizVolcano()` function generates publication-quality volcano plots from DESeq2 results. It features 5-category color mapping, zone background shading, configurable borders, automated top-n gene labeling, and dynamic point sizing based on baseline expression (e.g., `baseMean`).

<img src="man/figures/vizVolcano.png" width="500px"/>

```r
# 1. Read DESeq2 results (must contain log2FoldChange and padj columns)
# If labelling genes, also ensure the gene symbol column is present.
res <- read.csv("deseq2_results.csv")

# 2. Basic volcano plot with default 5-category coloring and zone shading
vizVolcano(res, lfc_threshold = 1, padj_cutoff = 0.05)

# 3. Customize colors, labels, and borders
vizVolcano(res, 
           lfc_threshold = 1, 
           padj_cutoff = 0.05,
           top_n_labels = 10,       # Label the top 10 most significant genes
           label_arrows = FALSE,    # Use simple connecting lines instead of arrows
           show_low_counts = FALSE, # Hide counts for low LFC genes
           full_border = FALSE,     # Use half-open L-shaped border
           shade_alpha = 0.05,      # Adjust zone shading transparency
           col_up_high = "#D6604D", 
           col_down_high = "#4393C3")
```

## Usage: Enrichment Analysis (ORA & GSEA)

The `runEnrichment()` and `vizEnrichment()` functions provide an elegant workflow to run and visualize Over-Representation Analysis (ORA) or Gene Set Enrichment Analysis (GSEA). It supports automated GO simplification, multiple visualization types, and ensures publication-ready aesthetics with zero friction.

<img src="man/figures/vizEnrichment_dot.png" width="700px"/>
<br/>
<img src="man/figures/vizEnrichment_bar.png" width="700px"/>

```r
library(PubOmixR)
res <- read.csv("deseq2_results.csv")

# 1. Run GSEA using fgsea (with automatic GO term simplification)
gsea_res <- runEnrichment(res, method = "fgsea", geneset = "GO", subcategory = "BP",
                          simplify = TRUE, simplify_cutoff = 0.7,
                          gene_col = "Symbol", lfc_col = "log2FoldChange",
                          padj_col = "padj", pvalue_col = "pvalue")

# 2. Visualize GSEA results
vizEnrichment(gsea_res, type = "volcano") # Volcano plot (labels top N)
vizEnrichment(gsea_res, type = "bar")     # Divergent bar plot
vizEnrichment(gsea_res, type = "ridge")   # Joyplot/ridge plot

# 3. Run ORA (split into up- and down-regulated automatically)
ora_res <- runEnrichment(res, method = "gost", geneset = "KEGG",
                         lfc_threshold = 1, padj_cutoff = 0.05)

# 4. Visualize ORA results
vizEnrichment(ora_res, type = "dot")      # Side-by-side dot plots
vizEnrichment(ora_res, type = "bar")      # Mirrored divergent bar plot

# Tip: Use xlim and ylim in vizEnrichment() to prevent label clipping
vizEnrichment(gsea_res, type = "bar", xlim = c(-3, 3))
```

## Usage: Quadrant Scatter Plots

The `vizQuadrantScatter()` function compares two differential expression datasets, highlighting genes that are significantly up- or down-regulated in both or specific to one condition. It features intelligent point sorting to prevent occlusion, semi-transparent points, and dynamic point sizing based on baseline expression (e.g., `baseMean`).

<img src="man/figures/vizQuadrantScatter.png" width="500px"/>

```r
# 1. Read DESeq2 results for two conditions
gbm <- read.table("data/GSE159851_GBM.tsv", header = TRUE, sep = "\t")
met <- read.table("data/GSE159851_Metastasis.tsv", header = TRUE, sep = "\t")

# 2. Visualize comparison
vizQuadrantScatter(
  df1 = gbm, df2 = met,
  name1 = "GBM", name2 = "Metastasis",
  merge_by = "Symbol",
  padj_cutoff = 0.05,
  logfc_cutoff = 1,
  top_n_labels = 5,
  show_counts = TRUE
)
```

## Expected HOMER Directory Structure

The HOMER output directory should contain:

```
homer_output/
├── knownResults.txt       # Tab-delimited known motif results
└── knownResults/          # Motif logo images
    ├── known1.logo.png
    ├── known2.logo.png
    ├── known3.logo.png
    └── ...
```

## Output

The `vizHomerBar()` function produces a ComplexHeatmap plot with 5 columns:

| Column | Description |
|--------|-------------|
| Rank | Numerical rank of motif significance |
| TF | Transcription factor name |
| Motif | Sequence logo image |
| -log(Pvalue) | Horizontal bar plot of significance |
| % Targets | Horizontal bar plot of target enrichment |

## Dependencies

- R (>= 4.0)
- [ComplexHeatmap](https://bioconductor.org/packages/ComplexHeatmap/) (Bioconductor)
- grid
- png
- circlize
