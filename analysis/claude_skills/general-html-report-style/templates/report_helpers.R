## report_helpers.R - continuous figure/table numbering, legends, download links and
## drop-down menus for project 632 reports (skill general-html-report-style).
## Conventions:
##   * figures: <base>.png (shown, embedded as data URI) + <base>.pdf (download) in
##     <html_out>/report_figures/ ; link "report_figures/<base>.pdf"
##   * tables : <base>.xlsx in <html_out>/report_tables/ ; link "report_tables/<base>.xlsx"
##   * numbering runs across all chapters of a book in sidebar order; counts per chapter are
##     kept in report_numbering.json next to _quarto.yml. If a chapter's number of figures or
##     tables changes, re-render the chapters after it (delete their _freeze entries).

rn_env <- new.env()

rn_chapter_order <- function(quarto_yml = "_quarto.yml") {
  y <- yaml::read_yaml(quarto_yml)
  files <- character(0)
  walk <- function(x) {
    if (is.list(x)) {
      if (!is.null(x$file)) files <<- c(files, x$file)
      for (e in x) if (is.list(e)) walk(e)
    }
  }
  walk(y$website$sidebar$contents)
  sub("\\.(htm|html)$", ".qmd", files)
}

rn_init <- function(chapter, html_out = NULL, quarto_yml = "_quarto.yml",
                    registry = "report_numbering.json") {
  y <- yaml::read_yaml(quarto_yml)
  if (is.null(html_out)) html_out <- y$project$`output-dir`
  reg <- if (file.exists(registry)) jsonlite::read_json(registry) else list()
  ord <- rn_chapter_order(quarto_yml)
  before <- if (chapter %in% ord) ord[seq_len(match(chapter, ord) - 1)] else character(0)
  sumk <- function(k) sum(vapply(before, function(ch) as.numeric(if (is.null(reg[[ch]][[k]])) 0 else reg[[ch]][[k]]), 0))
  rn_env$chapter <- chapter; rn_env$registry <- registry
  rn_env$fig0 <- sumk("figures"); rn_env$tab0 <- sumk("tables")
  rn_env$nfig <- 0; rn_env$ntab <- 0
  rn_env$fig_dir <- file.path(html_out, "report_figures")
  rn_env$tab_dir <- file.path(html_out, "report_tables")
  dir.create(rn_env$fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(rn_env$tab_dir, recursive = TRUE, showWarnings = FALSE)
  rn_save()
  invisible(rn_env)
}

rn_save <- function() {
  reg <- if (file.exists(rn_env$registry)) jsonlite::read_json(rn_env$registry) else list()
  reg[[rn_env$chapter]] <- list(figures = rn_env$nfig, tables = rn_env$ntab)
  jsonlite::write_json(reg, rn_env$registry, auto_unbox = TRUE, pretty = TRUE)
}

rn_next_fig <- function() { rn_env$nfig <- rn_env$nfig + 1; rn_save(); rn_env$fig0 + rn_env$nfig }
rn_next_tab <- function() { rn_env$ntab <- rn_env$ntab + 1; rn_save(); rn_env$tab0 + rn_env$ntab }

## save a ggplot / ComplexHeatmap / base plot as png + pdf under report_figures
rn_save_plot <- function(plot_fun_or_obj, base, width = 7, height = 6, res = 150) {
  draw <- function() { if (is.function(plot_fun_or_obj)) plot_fun_or_obj() else print(plot_fun_or_obj) }
  grDevices::pdf(file.path(rn_env$fig_dir, paste0(base, ".pdf")), width = width, height = height); draw(); grDevices::dev.off()
  grDevices::png(file.path(rn_env$fig_dir, paste0(base, ".png")), width = width, height = height, units = "in", res = res); draw(); grDevices::dev.off()
  invisible(base)
}

.rn_img <- function(base, alt) {
  png <- file.path(rn_env$fig_dir, paste0(base, ".png"))
  uri <- paste0("data:image/png;base64,", base64enc::base64encode(png))
  sprintf('<img class="report-figure" src="%s" alt="%s">', uri, htmltools::htmlEscape(alt))
}

rn_fig_legend <- function(text, base, n = rn_next_fig()) {
  sprintf('<p class="report-legend"><b>Figure %d:</b> %s This figure can be downloaded <a href="report_figures/%s.pdf" target="_blank">here</a>.</p>',
          n, text, base)
}
rn_tab_legend <- function(text, base, n = rn_next_tab(), ext = "xlsx") {
  sprintf('<p class="report-legend"><b>Table %d:</b> %s This table can be downloaded as an Excel file <a href="report_tables/%s.%s" target="_blank">here</a>.</p>',
          n, text, base, ext)
}

## one figure: image + numbered legend + pdf link   (chunk option results="asis")
rn_figure <- function(base, text) {
  paste0('<div class="report-figure-block">', .rn_img(base, text), rn_fig_legend(text, base), '</div>\n')
}

## ---- JavaScript-free drop-down (radio inputs + <details>; CSS shows the chosen panel) ----
.rn_menu <- function(menu_id, labels, panels, prompt) {
  mid <- gsub("[^A-Za-z0-9_]", "_", menu_id)
  esc <- htmltools::htmlEscape
  ins <- paste0(sprintf('<input type="radio" class="rd-in" name="%s" id="%s_%d"%s>', mid, mid, seq_along(labels),
                        ifelse(seq_along(labels) == 1, " checked", "")), collapse = "")
  cur <- paste0(sprintf('<span class="rd-cur">%s</span>', esc(labels)), collapse = "")
  lst <- paste0(sprintf('<label for="%s_%d">%s</label>', mid, seq_along(labels), esc(labels)), collapse = "")
  pnl <- paste0(sprintf('<div class="rd-panel">%s</div>', panels), collapse = "")
  paste0('<div class="report-dropdown">', ins,
         '<details class="rd-menu"><summary><b>', prompt, '</b>', cur, '</summary><div class="rd-list">', lst, '</div></details>',
         '<div class="rd-panels">', pnl, '</div></div>\n')
}

## several figures of the same type; each item gets its own figure number, legend and pdf link.
## items: list of list(label, base, text)                      (chunk option results="asis")
rn_dropdown_figures <- function(menu_id, items, prompt = "Select figure:") {
  panels <- vapply(items, function(it) paste0(.rn_img(it$base, it$label), rn_fig_legend(it$text, it$base)), "")
  .rn_menu(menu_id, vapply(items, `[[`, "", "label"), panels, prompt)
}

## ---- dynamic tables (DT). JavaScript is only relied on inside tables; the full table is
## always offered as Excel download, and a <noscript> note points to it.
.rn_dt <- function(df, base, max_rows = 200, ...) {
  openxlsx::write.xlsx(df, file.path(rn_env$tab_dir, paste0(base, ".xlsx")), overwrite = TRUE)
  num <- vapply(df, function(x) is.numeric(x) && any(abs(x - round(x)) > 1e-9, na.rm = TRUE), TRUE)
  show <- utils::head(df, max_rows); show[num] <- lapply(show[num], signif, 4)
  DT::datatable(show, rownames = FALSE, width = "100%",
                options = list(pageLength = 10, scrollX = TRUE, autoWidth = FALSE), ...)
}
.rn_noscript <- function(base) htmltools::HTML(sprintf(
  '<noscript><p class="report-note">Interactive table not shown (JavaScript disabled). Download the full table <a href="report_tables/%s.xlsx" target="_blank">here</a>.</p></noscript>', base))

## one table: DT (top max_rows rows) + numbered legend + xlsx download. Print from a normal chunk.
rn_table <- function(df, base, text, max_rows = 200, ...) {
  htmltools::tagList(.rn_dt(df, base, max_rows, ...), .rn_noscript(base), htmltools::HTML(rn_tab_legend(text, base)))
}

## several tables of the same type in one JS-free drop-down; each with own number, legend, xlsx.
## items: list of list(label, df, base, text). Print from a normal chunk (returns a tagList).
rn_dropdown_tables <- function(menu_id, items, prompt = "Select table:", max_rows = 200) {
  mid <- gsub("[^A-Za-z0-9_]", "_", menu_id)
  labels <- vapply(items, `[[`, "", "label")
  ins <- lapply(seq_along(items), function(k) htmltools::tags$input(type = "radio", class = "rd-in", name = mid,
                id = paste0(mid, "_", k), checked = if (k == 1) NA else NULL))
  menu <- htmltools::tags$details(class = "rd-menu",
            htmltools::tags$summary(htmltools::tags$b(prompt), lapply(labels, function(l) htmltools::span(class = "rd-cur", l))),
            htmltools::div(class = "rd-list", lapply(seq_along(items), function(k) htmltools::tags$label(`for` = paste0(mid, "_", k), labels[k]))))
  panels <- htmltools::div(class = "rd-panels", lapply(items, function(it)
              htmltools::div(class = "rd-panel", .rn_dt(it$df, it$base, max_rows), .rn_noscript(it$base),
                             htmltools::HTML(rn_tab_legend(it$text, it$base)))))
  htmltools::div(class = "report-dropdown", ins, menu, panels)
}

## ---- plain HTML page without Quarto (same house style; see style/plain_page.py) ----------
## skill_dir: <project>/scripts/snIPF_GSE286182/analysis/claude_skills/general-html-report-style
## nav: list of c(text, href); href NA gives a section label. Authors from analysis/report_authors.yml.
rn_plain_page <- function(title, body_html, out_file, skill_dir, nav = list(), subtitle = NULL,
                          authors_yml = file.path(skill_dir, "..", "..", "report_authors.yml")) {
  uri <- function(f, mime) paste0("data:", mime, ";base64,", base64enc::base64encode(file.path(skill_dir, "assets", f)))
  if (!file.exists(authors_yml)) stop(authors_yml, " missing - ask the user for author(s) and email(s) first")
  au <- yaml::read_yaml(authors_yml)$author
  esc <- htmltools::htmlEscape
  foot <- paste(vapply(au, function(a) sprintf('%s (<a href="mailto:%s">%s</a>)', esc(a$name), a$email, esc(a$email)), ""), collapse = ", ")
  meta <- paste0(if (!is.null(subtitle)) paste0("<div>", esc(subtitle), "</div>") else "",
                 paste(vapply(au, function(a) sprintf('<div><span class="pp-label">Author</span><br>%s · <a href="mailto:%s">%s</a></div>',
                                                       esc(a$name), a$email, esc(a$email)), ""), collapse = ""),
                 sprintf('<div><span class="pp-label">Date</span><br>%s</div>', format(Sys.Date(), "%d %B %Y")))
  navh <- paste(vapply(nav, function(x) if (is.na(x[2])) sprintf('<div class="pp-section">%s</div>', esc(x[1]))
                                         else sprintf('<a href="%s">%s</a>', x[2], esc(x[1])), ""), collapse = "")
  page <- paste(readLines(file.path(skill_dir, "templates", "plain_page.html.template"), warn = FALSE), collapse = "\n")
  rep <- list("@@CSS@@" = paste(readLines(file.path(skill_dir, "style", "snipf632.plain.style.css"), warn = FALSE), collapse = "\n"),
              "@@FAVICON@@" = uri("logo.ico", "image/x-icon"), "@@CRICK_LOGO@@" = uri("crick_logo.png", "image/png"),
              "@@BIOLOGIC@@" = uri("biologic_lockup_horizontal.svg", "image/svg+xml"),
              "@@PARTNERS@@" = uri("crick_partners.png", "image/png"),
              "@@NAV@@" = navh, "@@META@@" = meta, "@@AUTHORS@@" = foot, "@@BODY@@" = body_html, "@@TITLE@@" = esc(title))
  for (k in names(rep)) page <- gsub(k, rep[[k]], page, fixed = TRUE)
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  writeLines(page, out_file)
  invisible(out_file)
}
