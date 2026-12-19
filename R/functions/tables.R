# tables.R — Word files: tables with caption and notes, and the online-only figures with their legend.
suppressMessages({
  library(flextable)
  library(officer)
})
doc_font  <- "Arial"
demo_mark <- if (mode == "demo") "[DEMO: invented data, not results of the study] " else ""

# tb: text columns; column `type`: "section" (heading across the table), "block" (heading with its own
# column labels), "level" (indented row) or "row". widths in inches; italic: columns with an italic heading
save_table <- function(tb, item, header, widths, title, intro, notes, italic = character(), bold_rows = integer(),
                       margins = c(top = 0.75, side = 0.75)) {
  tb <- dplyr::mutate(tb, dplyr::across(dplyr::everything(), \(x) tidyr::replace_na(as.character(x), "")))
  f  <- fp_text_default(font.size = 9, font.family = doc_font)
  caption <- as_paragraph(as_chunk(paste0(demo_mark, title), props = update(f, bold = TRUE)), as_chunk(paste0(" ", intro), props = f))
  sec <- which(tb$type == "section"); blk <- which(tb$type == "block"); lev <- which(tb$type == "level")
  # a section heading stays with its first row, a block stays on one page
  keep <- if (length(blk)) setdiff(seq_len(nrow(tb) - 1), blk - 1) else sec
  last <- ncol(tb) - 1
  ft <- flextable(dplyr::select(tb, -type)) |>
    set_header_labels(values = header) |>
    theme_booktabs() |>
    merge_h_range(i = sec, j1 = 1, j2 = last) |>
    bold(i = sec, j = 1) |>
    bold(i = c(blk, bold_rows)) |>
    hline(i = setdiff(blk, 1) - 1, border = fp_border(color = "#666666", width = 0.5)) |>
    merge_h(part = "header") |>
    keep_with_next(i = keep) |>
    bold(part = "header") |>
    italic(j = italic, part = "header") |>
    align(j = 2:last, align = "center", part = "all") |>
    set_caption(caption, align_with_table = FALSE, fp_p = fp_par(text.align = "left", padding.bottom = 4)) |>
    add_footer_lines(notes) |>
    font(fontname = doc_font, part = "all") |>
    fontsize(size = 9, part = "all") |>
    fontsize(size = 8, part = "footer") |>
    padding(padding.top = 1.5, padding.bottom = 1.5, part = "all") |>
    padding(i = lev, j = 1, padding.left = 18) |>
    height_all(height = 0.17, part = "all") |>
    width(j = seq_along(widths), width = widths) |>
    set_table_properties(layout = "fixed", opts_word = list(split = FALSE))
  save_as_docx(ft, path = file.path(dir_res, paste0(item, ".docx")),
               pr_section = prop_section(page_size = page_size(orient = "landscape"),
                                         page_margins = page_mar(top = margins[["top"]], bottom = margins[["top"]],
                                                                 left = margins[["side"]], right = margins[["side"]]),
                                         type = "continuous"))
}

# figure (the PNG of save_figure) with its legend; bold: title and panel letters
save_figure_docx <- function(item, height, title, intro = NULL, panels = NULL, closing) {
  f <- fp_text(font.size = 9, font.family = doc_font)
  b <- update(f, bold = TRUE)
  runs <- c(list(ftext(paste0(demo_mark, title), b)), if (!is.null(intro)) list(ftext(paste0(" ", intro), f)),
            unlist(lapply(names(panels), \(k) list(ftext(" ", f), ftext(paste0("(", k, ")"), b),
                                                   ftext(paste0(" ", panels[[k]]), f))), recursive = FALSE),
            list(ftext(paste0(" ", closing), f)))
  read_docx() |>
    body_set_default_section(prop_section(page_size = page_size(width = 8.27, height = 11.69),
                                          page_margins = page_mar(0.6, 0.6, 0.6, 0.6, 0.3, 0.3, 0))) |>
    body_add_fpar(fpar(external_img(file.path(dir_res, paste0(item, ".png")), width = fig_w / 25.4, height = height / 25.4))) |>
    body_add_fpar(do.call(fpar, c(runs, list(fp_p = fp_par(text.align = "justify", padding.top = 6))))) |>
    print(target = file.path(dir_res, paste0(item, ".docx")))
}
# "361 (MV and ATI), 362 (MBR)": measurements grouped by their n
n_list <- function(n, label) {
  n <- factor(n, sort(unique(n)))
  paste(sprintf("%s (%s)", levels(n), tapply(label, n, and_list)), collapse = ", ")
}
# sentence on included eyes that could not be classified
unclassified_note <- function(n, what) if (n == 0) "" else
  sprintf(" %s had no SRF grade at follow-up and %s not %s.", if (n == 1) "One further eye" else paste(n, "further eyes"), if (n == 1) "was" else "were", what)
