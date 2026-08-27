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
# install.packages("remotes")
remotes::install_github("vascbio/PubOmixR")
```

## Usage: Motif Analysis (HOMER)

The `vizHomer()` function visualizes HOMER known motif enrichment results as a high-quality publication-ready plot.

<img src="man/figures/vizHomer.png" width="600px"/>

```r
library(PubOmixR)

# 1. Read HOMER known motif results
homer_data <- readHomerDir("/path/to/homer/output")

# 2. Visualize top 20 motifs (default is dot plot)
vizHomer(homer_data, top_n = 20)

# 3. Customize the plot (use type = "bar" for original dual bar plots)
vizHomer(homer_data,
         top_n = 15,
         type = "bar",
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

### 1. Over-Representation Analysis (ORA)

**Side-by-Side Dot Plot (`type = "dot"`)**:
<br/>
<img src="man/figures/vizEnrichment_dot.png" width="700px"/>

**Divergent Bar Plot (`type = "bar"`)**:
<br/>
<img src="man/figures/vizEnrichment_bar.png" width="700px"/>

### 2. Gene Set Enrichment Analysis (GSEA)

**GSEA Density Ridge Plot (`type = "ridge"`)**:
<br/>
<img src="man/figures/vizEnrichment_ridge.png" width="700px"/>

**GSEA Volcano Plot (`type = "volcano"`) & Divergent Bar Plot (`type = "bar"`)**:
<br/>
<p float="left">
  <img src="man/figures/vizEnrichment_volcano.png" width="48%" />
  <img src="man/figures/vizEnrichment_gsea_bar.png" width="48%" />
</p>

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
vizEnrichment(gsea_res, type = "ridge")   # Density ridge plot of leading-edge genes
vizEnrichment(gsea_res, type = "bar")     # Divergent bar plot

# 3. Run ORA (split into up- and down-regulated automatically)
ora_res <- runEnrichment(res, method = "gost", geneset = "GO", subcategory = "BP",
                         lfc_threshold = 1, padj_cutoff = 0.05)

# 4. Visualize ORA results
vizEnrichment(ora_res, type = "dot")      # Side-by-side dot plots
vizEnrichment(ora_res, type = "bar")      # Mirrored divergent bar plot

# Customization: choose between full box border (default) or classic L-shaped border
vizEnrichment(gsea_res, type = "volcano", full_border = FALSE)
```

## Usage: Advanced GSEA Volcano Plot

The `vizGSEAVolcano()` function provides an advanced, highly customized volcano plot specifically designed for Gene Set Enrichment Analysis (GSEA) results. It features:
* **Integrated Barcodes**: Preranked list member gene distributions plotted with customizable transparency (`barcode_alpha`).
* **Multi-Pathway Highlighting & Concentric Rings**: Pathway-specific colors with concentric rings for genes shared across multiple pathways.
* **Expression-Scaled Point Sizes**: Dynamic point sizing based on baseline expression (`baseMean`) with an integrated bottom legend.
* **Publication Annotations**: Formatted NES and scientific notation FDR, along with concise counts of significantly up- and down-regulated member genes.

<img src="man/figures/vizGSEAVolcano.png" width="700px"/>

```r
library(PubOmixR)
res <- read.csv("deseq2_results.csv")

# 1. Run GSEA using fgsea
gsea_res <- runEnrichment(res, method = "fgsea", geneset = "GO", subcategory = "BP")

# 2. Visualize specific pathways using the advanced GSEA Volcano plot
vizGSEAVolcano(
  gsea_res, 
  pathways = c("mitotic cell cycle", "defense response to symbiont"),
  padj_cutoff = 0.05,
  lfc_threshold = 1,
  highlight_alpha = 0.75,
  barcode_alpha = 0.35
)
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

The `vizHomer()` function produces a `ComplexHeatmap` plot. The default `type = "dot"` features 4 columns, while `type = "bar"` features 5 columns:

| Column (type="dot") | Description |
|--------|-------------|
| Rank | Numerical rank of motif significance |
| TF | Transcription factor name |
| Motif | Sequence logo image |
| -log10(Pvalue) | Dot plot where point size represents % Targets |

*(When `type = "bar"` is used, the plot instead features two separate horizontal bar plots for -log(Pvalue) and % Targets).*

## Dependencies

- R (>= 4.0)
- [ComplexHeatmap](https://bioconductor.org/packages/ComplexHeatmap/) (Bioconductor)
- grid
- png
- circlize
