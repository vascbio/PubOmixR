# PubOmixR 0.3.9

- `vizEnrichment()`'s over-representation dot plot draws a side with no
  terms as nothing: the other side's panel takes the whole width, so its
  Gene Ratio numbers stay apart. Before, the empty side kept half the
  width with only its title.
- Its over-representation bar plot names its sides in a key at the top,
  from `title_up` and `title_down` (as the dot plot's panels). With one
  side only, the bars start at zero, the most significant at the top, the
  names beside them as the axis's labels, and no empty half.


# PubOmixR 0.3.8

- Size the group names on MA plots like the group names on volcano plots.


# PubOmixR 0.3.7

- Add MA plots with volcano colours, group names and point sizes based on adjusted p-values.
- Use subscripted logarithm titles and full decimal ticks on linear axes.


# PubOmixR 0.3.6

- `vizVolcano()` and `vizGSEAVolcano()` now automatically label only
  significant genes beyond the fold-change cutoff. Use
  `label_beyond_threshold = FALSE` to include significant smaller changes.
  Genes requested by name can be labelled on either side of both cutoffs.

# PubOmixR 0.3.5

- Use ggsci's NPG palette for up to ten groups. D3 category20 still
  supplies 11 to 20 groups, with Dark 3 colours added beyond twenty.

# PubOmixR 0.3.4

* The colour bars of `vizEnrichment()` (its dot plot, and its GSEA bar and
  ridge plots) mark fewer ticks when their labels would touch: two
  neighbouring ticks are at least 1.6 times the legend text's height
  apart, so a larger `base_size` gets fewer ticks. The powers of ten are
  marked as densely as they fit (every one, else every second, third,
  fourth...), then 5, 2, 3 and 7 times a power of ten where they fit, and
  a bar keeps two labels. Before, a short range could read
  2, 3, 5 and 7 x 10^-5, 10^-4 and 2 x 10^-4, its labels running into
  each other; now it reads 2 and 5 x 10^-5, 10^-4 and 2 x 10^-4.
* The point-size legends keep their keys as before.
* `vizEnrichment()`'s GSEA bar and ridge plots colour each gene set by its
  direction, as the volcano colours genes: positive NES in `col_up`,
  negative in `col_down`, and the shade shows the FDR (the most
  significant in the full colour, the least in a pale tint, on one scale
  for both). The legend has an FDR bar for each direction shown,
  "FDR (NES > 0)" and "FDR (NES < 0)". Before, one red-to-blue scale
  showed FDR alone, so a set with positive NES could be drawn blue.
* `vizEnrichment()`'s GSEA ridge plot names its gene sets at the left, as
  the axis's labels, wrapped at `label_wrap`: none is cut off at the
  figure's edge or drawn over a ridge. Before, the names sat inside the
  panel by the zero line, and the start of a long one ran out of it.
* Names wrap after underscores as well as at spaces, so MSigDB's names
  ("Hallmark_epithelial_mesenchymal_transition") wrap too.

# PubOmixR 0.3.3

* No text in any figure is bold, since bold type is hard to place in a
  paper:
  * `vizGSEAVolcano()`'s pathway names and their NES and FDR labels are
    plain (the FDR's digits and "FDR:" in italics, as before).
  * `vizHomer()`'s legend title ("% Targets") is plain; ComplexHeatmap
    makes legend titles bold unless told otherwise.
* A new test draws every figure function into a PDF and fails if any
  font used is bold, or if any function's code asks for bold type.

# PubOmixR 0.3.2

* The up and down gene counts on the volcano plots are written in plain
  type, not bold: `vizVolcano()`'s count in each zone and
  `vizGSEAVolcano()`'s counts at the top. Their colours and sizes are
  unchanged.

# PubOmixR 0.3.1

* Log-scaled colour bars (`vizEnrichment()`'s dot plot, and its GSEA bar
  and ridge plots) never label two ticks the same. Their ticks are the
  powers of ten inside the range when there are two or more, else steps
  of 1, 2, 3, 5 and 7 times a power of ten, labelled 10^e or m x 10^e.
  Before, every tick read 10^floor(log10(x)), so 3e-4 and 1e-4 both read
  10^-4.
* `vizVolcano()` puts a group's title (`title_up`, `title_down`) above its
  half of the plot when its shaded region beyond `lfc_threshold` is off
  the x axis, for example when no gene passes the threshold on that side.
  Before, the title was left out.
* `vizVolcano()` and `vizGSEAVolcano()` take `size_title`, the title of
  the point-size legend (default `"Mean expression"`, was
  `log10(MeanExpression)`). Its keys are now the means themselves (10,
  100, 1,000); point sizes still follow `log10(baseMean + 1)`.

# PubOmixR 0.3.0

* `vizVolcano()` and `vizEnrichment()` take `base_size` (default 13), which
  sizes every text of the figure together: axis numbers and titles, the
  plot title, legends, the volcano's group titles and zone counts, and the
  gene and term labels. Each grows or shrinks by `base_size / 13`.
* `vizVolcano()`'s `label_size` now defaults to `NULL`, meaning
  `4 * base_size / 13` (4 at the default size, as before).
* `vizEnrichment()` takes `col_up` and `col_down`, the up and down colours
  of every plot type, and `col_ns`, the colour of terms that are not
  significant in the GSEA volcano plot. The GSEA bar and ridge gradients
  pass through a light shade of `col_up` and `col_down`.
* With the defaults, the figures are the same as in 0.2.0.

# PubOmixR 0.2.0

* Use `theme_pubomixr()` to apply the package's plot style to any ggplot.
  The text size and font can be changed.
* Use `scale_colour_pubomixr()` (also spelled `scale_color_pubomixr()`) or
  `scale_fill_pubomixr()` for groups, named changes or a continuous gradient.
  `pubomixr_palette()` supplies the same colours for other plotting tools.
