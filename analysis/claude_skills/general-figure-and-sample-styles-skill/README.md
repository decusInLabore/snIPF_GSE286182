# general-figure-and-sample-styles-skill

Skill module: figure and sample-colour preferences for python and R. Rules: `SKILL.md`.

| file | content |
|---|---|
| `scripts/figure_style.R` | `CRICK`, `GROUP_BASE`, `group_palette()`, `sample_shades()`, `sample_colors()`, `theme_crick()`, `scale_fill_crick()`, `plot_volcano_ma()`, `heatmap_samples()` |
| `scripts/figure_style.py` | same for python: `sample_colors()`, `theme_crick()` (plotnine), `set_mpl_style()` (seaborn/matplotlib), `volcano_ma()`, `clustermap_samples()` |
| `reference/` | style references from the project 690 reports (volcano, MA, ComplexHeatmap), downscaled |
| `examples/` | figures rendered with the helpers on demo data |

R and python helpers give identical sample colours. The colour sheet lives in `scripts/<repo>/design/sample.name.and.group.colors.csv`.
