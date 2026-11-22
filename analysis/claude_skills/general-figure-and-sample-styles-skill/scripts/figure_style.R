## figure_style.R - figure and sample colour preferences (skill general-figure-and-sample-styles-skill).
## R side: Crick palette, sample shades within sample groups, the sample colour sheet, the ggplot house
## theme (theme_bw based, as in the project 690 reports), volcano + MA plots, ComplexHeatmap defaults.
## Needs: ggplot2, ggrepel, ComplexHeatmap, circlize. Paste into a notebook %%R setup cell or source().

CRICK <- c(black = "#000000", white = "#FFFFFF", blue = "#3264B9", lightblue = "#7DD2FF",
           green = "#B9E66E", yellow = "#FAE618", purple = "#C669FF",
           bluetint = "#99B2DC", skytint = "#BEE8FF", greentint = "#DDF2B6")
GROUP_BASE <- c("#3264B9", "#C669FF", "#B9E66E", "#7DD2FF", "#FAE618", "#000000")
NS_GREY <- "#BEBEBE"
DE_UP <- "#B2182B"; DE_DOWN <- "#2166AC"   # standard red / blue (ColorBrewer RdBu)
HEATMAP_DIVERGING <- c("#3264B9", "#FFFFFF", "#C0392B")

.hls <- function(hex) {                     # hex -> HLS (same maths as python colorsys)
  rgb <- unname(grDevices::col2rgb(hex)[, 1]) / 255; mx <- max(rgb); mn <- min(rgb); l <- (mx + mn) / 2
  if (mx == mn) return(c(h = 0, l = l, s = 0))
  d <- mx - mn; s <- if (l <= 0.5) d / (mx + mn) else d / (2 - mx - mn)
  rc <- (mx - rgb[1]) / d; gc <- (mx - rgb[2]) / d; bc <- (mx - rgb[3]) / d
  h <- if (rgb[1] == mx) bc - gc else if (rgb[2] == mx) 2 + rc - bc else 4 + gc - rc
  c(h = unname((h / 6) %% 1), l = unname(l), s = unname(s))
}
.hls2hex <- function(h, l, s) {
  v <- function(m1, m2, hue) { hue <- hue %% 1
    if (hue < 1/6) m1 + (m2 - m1) * hue * 6 else if (hue < 0.5) m2 else if (hue < 2/3) m1 + (m2 - m1) * (2/3 - hue) * 6 else m1 }
  if (s == 0) { r <- g <- b <- l } else {
    m2 <- if (l <= 0.5) l * (1 + s) else l + s - l * s; m1 <- 2 * l - m2
    r <- v(m1, m2, h + 1/3); g <- v(m1, m2, h); b <- v(m1, m2, h - 1/3) }
  toupper(grDevices::rgb(pmin(1, pmax(0, r)), pmin(1, pmax(0, g)), pmin(1, pmax(0, b))))
}

group_palette <- function(n) {
  out <- head(GROUP_BASE, n); k <- 0
  while (length(out) < n) {
    x <- .hls(GROUP_BASE[(k %% 5) + 1])
    l <- if ((k %/% 5) %% 2 == 0) max(0.18, x[["l"]] - 0.22) else min(0.85, x[["l"]] + 0.15)
    out <- c(out, .hls2hex(x[["h"]], l, x[["s"]])); k <- k + 1
  }
  out
}

sample_shades <- function(base, n) {
  if (n == 1) return(toupper(base))
  if (toupper(base) == "#000000") return(toupper(grDevices::grey(seq(0, 0.55, length.out = n))))
  x <- .hls(base); win <- .shade_window(x[["l"]], n)
  vapply(seq(win[1], win[2], length.out = n), function(l) .hls2hex(x[["h"]], l, x[["s"]]), "")
}
## lightness window centred on the base: ~0.15 per extra sample, at most 0.45 wide, inside [0.22, 0.78]
.shade_window <- function(l, n, step = 0.15, max_width = 0.45, l_min = 0.22, l_max = 0.78) {
  w <- min(max_width, step * (n - 1), l_max - l_min)
  lo <- min(max(l - w / 2, l_min), l_max - w)
  c(lo, lo + w)
}

## meta: data.frame (sample sheet or Seurat meta.data). Returns sample_group, sampleName, groupColor, sampleColor.
## Existing csv colours are kept; new samples/groups are added. Default csv:
## <project>/scripts/<repo>/design/sample.name.and.group.colors.csv
sample_colors <- function(meta, group_col = NULL, sample_col = NULL, csv = NULL, group_colors = NULL, update = TRUE) {
  pick <- function(c) { hit <- intersect(c, colnames(meta)); if (length(hit)) hit[1] else NULL }
  gcol <- if (is.null(group_col)) pick(c("sample_group", "sample.group", "sampleGroup", "group", "condition")) else group_col
  scol <- if (is.null(sample_col)) pick(c("sampleName", "sample.name", "sample_name", "sampleID", "sample_id", "sample")) else sample_col
  if (is.null(scol)) stop("no sample column found (sampleName / sample.name / ...)")
  tab <- unique(data.frame(sample_group = if (is.null(gcol)) "all" else as.character(meta[[gcol]]),
                           sampleName = as.character(meta[[scol]]), stringsAsFactors = FALSE))
  if (anyDuplicated(tab$sampleName)) stop("a sample belongs to more than one group")
  old <- if (!is.null(csv) && file.exists(csv)) utils::read.csv(csv, stringsAsFactors = FALSE) else
    data.frame(sample_group = character(), sampleName = character(), groupColor = character(), sampleColor = character())
  ## order = first appearance (stored sheet first, then the metadata); locale-independent, identical in python
  groups <- unique(c(old$sample_group, tab$sample_group))
  gmap <- stats::setNames(old$groupColor, old$sample_group); gmap <- gmap[!duplicated(names(gmap))]
  free <- setdiff(group_palette(length(groups) + length(gmap)), gmap)
  for (g in groups) {
    if (!is.null(group_colors) && g %in% names(group_colors)) gmap[g] <- group_colors[[g]]
    else if (!g %in% names(gmap)) { gmap[g] <- free[1]; free <- free[-1] }
  }
  rows <- lapply(groups, function(g) {
    known <- old[old$sample_group == g, , drop = FALSE]
    names_g <- c(known$sampleName, setdiff(unique(tab$sampleName[tab$sample_group == g]), known$sampleName))
    if (nrow(known) && length(names_g) == nrow(known)) return(known)
    data.frame(sample_group = g, sampleName = names_g, groupColor = unname(gmap[g]),
               sampleColor = sample_shades(gmap[g], length(names_g)), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (!is.null(csv) && update) { dir.create(dirname(csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(out, csv, row.names = FALSE) }
  out
}

## ggplot house theme: white panel, thin dark-grey frame, light major grid, no minor grid,
## plain left-aligned title, legend right without box (as the 690 volcano/MA figures)
theme_crick <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(panel.border = ggplot2::element_rect(colour = "#333333", fill = NA, linewidth = 0.5),
                   panel.grid.major = ggplot2::element_line(colour = "#EBEBEB", linewidth = 0.4),
                   panel.grid.minor = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(hjust = 0, size = base_size + 3),
                   plot.subtitle = ggplot2::element_text(hjust = 0, size = base_size),
                   plot.title.position = "plot",
                   axis.text = ggplot2::element_text(colour = "#4D4D4D"),
                   legend.key = ggplot2::element_blank(), legend.background = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "#F2F2F2", colour = "#333333"))
}
scale_fill_crick  <- function(...) ggplot2::scale_fill_manual(values = GROUP_BASE, ...)
scale_color_crick <- function(...) ggplot2::scale_color_manual(values = GROUP_BASE, ...)

## differential expression: ALWAYS both plots. Returns list(volcano = , ma = )
plot_volcano_ma <- function(res, gene = "gene", lfc = "log2FoldChange", padj = "padj", basemean = "baseMean",
                            lfc_cut = 1, p_cut = 0.05, up_label = "Up", down_label = "Down", n_labels = 20,
                            title = "", subtitle = NULL, xlab = "log2 fold change") {
  d <- data.frame(gene = res[[gene]], lfc = res[[lfc]], padj = res[[padj]], bm = res[[basemean]])
  d <- d[!is.na(d$lfc), ]; d$padj[is.na(d$padj)] <- 1; d$padj <- pmax(d$padj, 1e-300)
  d$nlp <- -log10(d$padj); d$A <- log10(d$bm + 1)
  sig <- d$padj < p_cut & abs(d$lfc) > lfc_cut
  d$class <- factor(ifelse(sig & d$lfc > 0, up_label, ifelse(sig & d$lfc < 0, down_label, "n.s.")),
                    levels = c("n.s.", up_label, down_label))
  d$score <- abs(d$lfc) * d$nlp; d <- d[order(d$class), ]
  lab <- do.call(rbind, lapply(c(up_label, down_label), function(c) { x <- d[d$class == c, ]; head(x[order(-x$score), ], n_labels) }))
  cols <- stats::setNames(c(NS_GREY, DE_UP, DE_DOWN), c("n.s.", up_label, down_label))
  sub <- if (is.null(subtitle)) sprintf("padj < %s and |log2FC| > %s", p_cut, lfc_cut) else subtitle
  v <- ggplot2::ggplot(d, ggplot2::aes(lfc, nlp, colour = class)) + ggplot2::geom_point(size = 1.2, alpha = 0.9) +
    ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "#666666") +
    ggplot2::geom_hline(yintercept = -log10(p_cut), linetype = "dotted", colour = "#666666") +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = gene), colour = "black", size = 3, max.overlaps = Inf,
                             min.segment.length = 0, segment.size = 0.3) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::labs(title = trimws(paste(title, "(volcano)")), subtitle = sub, x = xlab, y = "-log10 (padj)") + theme_crick()
  m <- ggplot2::ggplot(d, ggplot2::aes(A, lfc, colour = class)) + ggplot2::geom_point(size = 1.2, alpha = 0.9) +
    ggplot2::geom_hline(yintercept = 0, colour = "black") +
    ggplot2::geom_hline(yintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "#666666") +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = gene), colour = "black", size = 3, max.overlaps = Inf,
                             min.segment.length = 0, segment.size = 0.3) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::labs(title = trimws(paste(title, "(MA)")), subtitle = sub,
                  x = "log10 (mean of normalised counts + 1)", y = xlab) + theme_crick()
  list(volcano = v, ma = m)
}

## ComplexHeatmap with sample annotation bars from the sample colour sheet; row z-score blue-white-red.
## mat: genes x samples; cols: data.frame from sample_colors() (sampleName, sample_group, groupColor, sampleColor)
heatmap_samples <- function(mat, cols, z_rows = TRUE, split_by_group = TRUE, name = "row z", ...) {
  m <- as.matrix(mat); if (z_rows) m <- t(scale(t(m))); m[is.na(m)] <- 0
  cs <- cols[match(colnames(m), cols$sampleName), ]
  gcol <- stats::setNames(unique(cs$groupColor), unique(cs$sample_group))
  ha <- ComplexHeatmap::HeatmapAnnotation(
    group = cs$sample_group, sample = cs$sampleName,
    col = list(group = gcol, sample = stats::setNames(cs$sampleColor, cs$sampleName)),
    show_legend = c(group = TRUE, sample = FALSE), annotation_name_side = "left")
  ComplexHeatmap::Heatmap(m, name = name, top_annotation = ha,
    col = circlize::colorRamp2(c(-2, 0, 2), HEATMAP_DIVERGING),
    column_split = if (split_by_group) factor(cs$sample_group, levels = unique(cs$sample_group)) else NULL,
    border = TRUE, rect_gp = grid::gpar(col = NA), column_names_gp = grid::gpar(fontsize = 8),
    row_names_gp = grid::gpar(fontsize = 8), heatmap_legend_param = list(direction = "horizontal"), ...)
}
## draw with legends at the bottom (as in the 690 reports):
## ComplexHeatmap::draw(heatmap_samples(mat, cols), heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
