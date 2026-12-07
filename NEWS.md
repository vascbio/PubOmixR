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
