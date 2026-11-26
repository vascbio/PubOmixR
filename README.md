# PubOmixR: Publication-Quality Omics Visualization and Enrichment

**PubOmixR** is an R package for parsing and visualizing HOMER motif results,
plotting differential-expression results, and running and visualizing ORA and
GSEA enrichment analyses. It provides opinionated defaults while returning
standard `ggplot2` or `ComplexHeatmap` objects for further customization.

---

## ✨ Key Features

* **HOMER support:** Parse known and de novo motif output and display motif logos with enrichment statistics.
* **Differential expression plots:** Create volcano, quadrant-comparison, and ranked scatter plots.
* **Enrichment workflows:** Run ORA through g:Profiler or clusterProfiler and GSEA through fgsea.
* **Composable output:** Receive regular plotting objects that can be extended or saved with standard R tools.

---

## Why Choose PubOmixR?

In modern bioinformatics, the hardest part often isn't running the pipeline—it's crafting the perfect figure for your manuscript. **PubOmixR** handles the heavy lifting of data reshaping and graphical mapping behind the scenes, allowing you to focus purely on the biology. You bring the data; we provide the aesthetics.

---

## Installation

You can install the development version of PubOmixR from GitHub with:

```R
# install.packages("remotes")
remotes::install_github("vascbio/PubOmixR")
```

## Style an ordinary ggplot

Colour the iris measurements by species and apply the PubOmixR theme.

```r
library(ggplot2)
library(PubOmixR)

ggplot(iris, aes(Petal.Length, Petal.Width, colour = Species)) +
  geom_point() +
  labs(x = "Petal length (cm)", y = "Petal width (cm)") +
  theme_pubomixr() +
  scale_colour_pubomixr()
```

Use `scale_fill_pubomixr()` for filled shapes. Both scales also accept
`"change"` for named changes and `"continuous"` for a numeric range.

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

The `vizVolcano()` function generates publication-quality volcano plots from DESeq2 results. It features 5-category color mapping, zone background shading, configurable borders, automated top-n gene labeling, and dynamic point sizing based on baseline expression (labeled as `MeanExpression`).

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
                          gene_col = "symbol", lfc_col = "log2FoldChange",
                          padj_col = "padj", pvalue_col = "pvalue")

# 2. Visualize GSEA results
vizEnrichment(gsea_res, type = "volcano") # Volcano plot (labels top N)
vizEnrichment(gsea_res, type = "ridge")   # Density ridge plot of leading-edge genes
vizEnrichment(gsea_res, type = "bar")     # Divergent bar plot

# 3. Run ORA (split into up- and down-regulated automatically). The background
#    is every gene in `res` (the genes tested); pass `universe` to change it.
ora_res <- runEnrichment(res, method = "gost", geneset = "GO", subcategory = "BP",
                         DEG_lfc_threshold = 1, DEG_padj_threshold = 0.05,
                         enrichment_p = "padj", enrichment_p_cutoff = 0.05)

# 4. Visualize ORA results (default: 10 categories per side, titles "Up" and "Down")
vizEnrichment(ora_res, type = "dot")      # Side-by-side dot plots
vizEnrichment(ora_res, type = "bar")      # Mirrored divergent bar plot

# Customization: choose categories and titles per direction, or classic L-shaped border
vizEnrichment(ora_res, type = "dot", showCategory = c(up = 10, down = 10), title_up = "Up", title_down = "Down")
vizEnrichment(gsea_res, type = "volcano", top_n_labels = 10, full_border = FALSE)

## Usage: Advanced GSEA Volcano Plot

The `vizGSEAVolcano()` function provides an advanced, highly customized volcano plot specifically designed for Gene Set Enrichment Analysis (GSEA) results. It features:
* **Integrated Barcodes**: Preranked list member gene distributions plotted with customizable transparency (`barcode_alpha`).
* **Multi-Pathway Highlighting & Concentric Rings**: Pathway-specific colors with concentric rings for genes shared across multiple pathways.
* **Expression-Scaled Point Sizes**: Dynamic point sizing based on baseline expression (`MeanExpression`) with an integrated bottom legend.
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
  pathways = c("regulation of chromosome segregation", "defense response to virus"),
  padj_cutoff = 0.05,
  lfc_threshold = 1,
  highlight_alpha = 0.75,
  barcode_alpha = 0.35
)
```

## Usage: Quadrant Scatter Plots

The `vizQuadrantScatter()` function compares two differential expression datasets, highlighting genes that are significantly up- or down-regulated in both or specific to one condition. It features intelligent point sorting to prevent occlusion, semi-transparent points, and dynamic point sizing based on baseline expression (labeled as `MeanExpression`).

<img src="man/figures/vizQuadrantScatter.png" width="500px"/>

```r
# 1. Read DESeq2 results for two conditions
gbm_file <- "path/to/deseq2_GSE159851_GBM.tsv"
met_file <- "path/to/deseq2_GSE159851_Metastasis.tsv"
gbm <- read.table(gbm_file, header = TRUE, sep = "\t")
met <- read.table(met_file, header = TRUE, sep = "\t")

# 2. Visualize comparison
vizQuadrantScatter(
  df1 = gbm, df2 = met,
  name1 = "GBM", name2 = "Metastasis",
  merge_by = "symbol",
  padj_cutoff = 0.05,
  logfc_cutoff = 1,
  top_n_labels = 5,
  show_counts = TRUE
)
```

## Usage: Rank Scatter Plots

The `vizRankScatter()` function generates publication-quality scatter plots visualizing both up- and down-regulated features (such as motif enrichment or differential expression results) by significance rank and adjusted p-value. Each dataset is ranked separately by adjusted p-value, creating a characteristic mirrored curve where the most significant features appear at the top-right (Up) and bottom-left (Down).

It features:
* **Mirrored Rank Scale**: Outer edges represent the most significant features (rank 1), curving inward toward non-significant features at the center. Scatter dot sizes scale with `-log10(FDR)`, making rank 1 the largest within each direction.
* **Opposing-Quadrant Rank Index**: Selected features (10 per side by default) appear beside legible colored, rank-numbered badges in the empty upper-left (Up) and lower-right (Down) quadrants at a consistent line spacing; lists longer than 12 rows split into two columns.
* **Sparse Dot Numbers**: Rank 1 in each selected direction and every fifth selected rank thereafter are numbered at the gene-label font size, clear of the nearby point cloud and connected to their dots by thin lines (change the interval with `rank_number_every`).
* **Customizable Cutoffs & Geometries**: Adjusted significance cutoffs, bounded shading, feature designation (`features_to_label`), and borders remain configurable. With `filename`, the default export is 4.5 × 9 inches; width and height can be changed independently. Significant counts (numbers only, without Up/Down text) appear in normal-weight text slightly inset from the top center of the Up quadrant and bottom center of the Down quadrant.

<img src="man/figures/vizRankScatter.png" width="550px"/>

```r
library(PubOmixR)

# 1. Read up- and down-regulated motif enrichment results
up <- read.csv("path/to/up_motifs.csv")
down <- read.csv("path/to/down_motifs.csv")

# 2. Basic rank scatter plot with top 10 labels per direction
vizRankScatter(
  up_df = up,
  down_df = down,
  padj_col = "p.adjust",
  label_col = "motif.name",
  padj_cutoff = 0.05,
  top_n_labels_up = 5,    # Label up to five significant up motifs
  top_n_labels_down = 25, # List up to 25 significant down motifs in two columns
  rank_number_every = 5,  # Number ranks 1, 5, 10, 15, ... beside their dots
  col_up = "#E41A1C",
  col_down = "#1F78B4"
)

# 3. Customize with specific features to label, custom axis limits, or L-border
vizRankScatter(
  up_df = up,
  down_df = down,
  padj_cutoff = 0.01,
  features_to_label = c("STAT1::STAT2", "IRF1", "RREB1"),
  full_border = FALSE,   # Half-open L-shaped border
  title = "Transcription Factor Motif Rank Plot"
)
```


`vizRankScatter()` returns a ggplot. Supply `filename` to save it at the default 4.5 × 9 inches; override either dimension independently:

```r
p <- vizRankScatter(up, down, filename = "rank_scatter.png") # 4.5 × 9 inches
vizRankScatter(up, down, filename = "wider.png", width = 8)
vizRankScatter(up, down, filename = "custom.png", width = 8, height = 7)
```

A direct `ggplot2::ggsave()` call still works with independently specified `width` and `height`. Dense gene lists may overlap in a narrow export; increase `width` when needed.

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
