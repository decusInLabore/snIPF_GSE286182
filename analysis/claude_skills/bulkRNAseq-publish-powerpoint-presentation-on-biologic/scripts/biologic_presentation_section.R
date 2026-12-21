## biologic_presentation_section.R - the "Result summary presentation" section of the bioLOGIC Report text
## (skill bulkRNAseq-publish-powerpoint-presentation-on-biologic). Needs biologic_operational.R of
## bulkRNAseq-main-build-biologic-website sourced first (bl_con, bl_log, bl_report_set_section).
##
## settings: biologic.website.presentation = {pptx, pdf, folder ("report_presentations"), n_slides, title}
## The section is '<p data-section="presentation"><strong>..</strong></p><p>..</p>' (exactly two <p>, the marker
## format of bl_report_set_section): inserted before "Gene-level views" (else at the end),
## replaced when a different version is present, left alone when up to date. The previous Report text is saved and
## the change logged with its undo statement in operational_db_changes.json. A "Slideshow" entry is added to the
## "Where to start" list.

bl_report_presentation_html <- function(cfg) {
  p    <- cfg$w$presentation
  site <- sub("/$", "", cfg$w$site_url)
  pid  <- cfg$project_id
  dl   <- sprintf("%s/mdata/%s/%s", site, pid, p$folder %||% "report_presentations")
  about <- sprintf("%s/%s/about", site, pid)
  pdf  <- if (!is.null(p$pdf) && nzchar(p$pdf))
    sprintf(' A <a href="%s/%s" target="_blank">PDF version</a> is available as well.', dl, p$pdf) else ""
  paste0(
    '<p data-section="presentation"><strong>', p$title %||% "Result summary presentation", '</strong></p>',
    '<p>The key results of this analysis are summarised in a ', p$n_slides, '-slide presentation. ',
    'View it with the <strong>Slideshow</strong> button on the experiment page ',
    '(<a href="', about, '">', about, '</a>), or download the editable PowerPoint file ',
    '<a href="', dl, '/', p$pptx, '" download>', p$pptx, '</a>.', pdf,
    ' Figures and numbers come from the report tabs; the report remains the reference for methods and full tables.</p>')
}

bl_report_presentation <- function(cfg) {
  if (is.null(cfg$w$presentation)) stop("biologic.website.presentation missing in the settings record")
  html <- bl_report_presentation_html(cfg)
  stopifnot(lengths(regmatches(html, gregexpr("<p", html, fixed = TRUE))) == 2)
  li <- sprintf('<li><a href="%s/%s/about">Slideshow</a> (result summary presentation)</li>',
                sub("/$", "", cfg$w$site_url), cfg$project_id)
  anchor <- "<p><strong>Gene-level views</strong></p>"
  bl_report_set_section(cfg, "presentation", html, before = anchor, list_item = li)
}
