# figures.R — format of the figures: Ophthalmology Retina (8-pt Helvetica, at most 7 in wide, Title Case).
# The font is Nimbus Sans, a metric clone of Helvetica, from fonts/, so it is the same on every system.
suppressMessages({
  library(ggplot2)
  library(patchwork)
})
font  <- "Nimbus Sans (repository)"
otf   <- function(style) normalizePath(file.path("fonts", sprintf("NimbusSans-%s.otf", style)))
systemfonts::register_font(font, plain = otf("Regular"), bold = otf("Bold"), italic = otf("Italic"), bolditalic = otf("BoldItalic"))
fig_w <- 177.8          # mm
txt   <- 8 / .pt        # 8 pt as text size inside a plot

group_col <- c(Responders = "#0072B2", `Non-responders` = "#E69F00")

theme_pub <- function() {
  one <- element_text(size = rel(1))
  theme_minimal(base_size = 8, base_family = font) %+replace%
    theme(panel.grid = element_blank(),
          axis.line = element_line(colour = "black", linewidth = 0.4),
          axis.ticks = element_line(colour = "black", linewidth = 0.3),
          axis.text = element_text(colour = "black", size = rel(1)),
          axis.title = element_text(face = "bold"),
          axis.title.y = element_text(angle = 90, margin = margin(r = 6)),
          axis.title.y.right = element_text(angle = -90, margin = margin(l = 6)),
          axis.title.x = element_text(margin = margin(t = 6)),
          strip.text = element_text(face = "bold", size = rel(1), margin = margin(b = 3)),
          plot.title = element_text(face = "bold", size = rel(1), hjust = 0.5, margin = margin(b = 4)),
          plot.tag = element_text(face = "bold", size = rel(1)),
          plot.caption = element_text(size = 8, hjust = 1),
          legend.position = "bottom", legend.title = element_text(face = "bold", size = rel(1)),
          legend.text = one, legend.key.size = unit(0.35, "cm"), plot.margin = margin(3, 3, 3, 3, "mm"))
}
x_angled <- theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
visit_factor <- function(v, levels = visits) factor(visit_label[as.character(v)], levels = visit_label[levels])

# PNG (600 dpi) and, for the figures of the main text, TIFF for the journal
save_figure <- function(p, item, height, width = fig_w, tiff_dpi = 600) {
  ggsave(file.path(dir_res, paste0(item, ".png")), p, width = width, height = height, units = "mm", dpi = 600,
         bg = "white", device = ragg::agg_png)
  if (!is.null(tiff_dpi))
    ggsave(file.path(dir_res, paste0(item, ".tif")), p, width = width, height = height, units = "mm", dpi = tiff_dpi,
           bg = "white", device = ragg::agg_tiff, compression = "lzw")
}

# ---- SRF grades as a Sankey diagram (Figures 2 and 3) ---------------------------------------------------
# Baseline is the reference the follow-up grades are judged against, so it is its own category; missing
# visits are "No data". Colours: no fluid to extensive fluid, green to red.
srf_levels <- c("ref", "0", "+", "++", "+++", "na")
srf_labels <- c(ref = "Baseline: SRF present", "0" = "No fluid (0)", "+" = "Trace fluid (+)",
                "++" = "Moderate fluid (++)", "+++" = "Extensive fluid (+++)", na = "No data")
srf_fill   <- c(ref = "#b3b3ae", "0" = "#2a9152", "+" = "#dbad1f", "++" = "#d95a22", "+++" = "#961826", na = "#dcdcd8")
srf_ink    <- c(ref = "#1a1a19", "0" = "white", "+" = "#1a1a19", "++" = "white", "+++" = "white", na = "#1a1a19")

srf_categories <- function(d) d |>
  dplyr::transmute(eye_id, visit,
                   cat = dplyr::case_when(visit == "baseline" & srf_any == 1 ~ "ref",
                                          visit != "baseline" ~ as.character(srf_grade))) |>
  dplyr::mutate(cat = factor(dplyr::coalesce(cat, "na"), levels = srf_levels), visit_lab = visit_factor(visit))

# number and % of the eyes measured at each visit, per category
srf_counts <- function(sa) sa |>
  dplyr::count(visit_lab, cat) |>
  dplyr::mutate(n_measured = sum(n[cat != "na"]), pct = ifelse(cat == "na", NA, 100 * n / n_measured), .by = visit_lab)

# label(n, pct, stratum): text of one stratum
srf_sankey <- function(sa, label, width, expand_x, lineheight = 1) {
  nv <- sa |> dplyr::filter(cat != "na") |> dplyr::count(visit_lab)
  stratum_label <- function(n, x, stratum) label(n, 100 * n / ave(n * (stratum != "na"), x, FUN = sum), stratum)
  # flows have the colour of the grade they leave; from baseline, of the grade they reach
  ggplot(sa, aes(x = visit_lab, stratum = cat, alluvium = eye_id, fill = cat)) +
    ggalluvial::geom_flow(data = dplyr::filter(sa, visit %in% c("baseline", "week1")), aes.flow = "backward",
                          reverse = FALSE, width = width, alpha = 0.5) +
    ggalluvial::geom_flow(data = dplyr::filter(sa, visit != "baseline"), aes.flow = "forward",
                          reverse = FALSE, width = width, alpha = 0.5) +
    ggalluvial::geom_stratum(reverse = FALSE, width = width, colour = "white", linewidth = 0.6) +
    geom_text(stat = ggalluvial::StatStratum, reverse = FALSE,
              aes(label = after_stat(stratum_label(n, x, stratum)), colour = after_stat(stratum)),
              family = font, size = txt, lineheight = lineheight, show.legend = FALSE) +
    scale_x_discrete(labels = sprintf("%s\nn = %d", nv$visit_lab, nv$n), expand = expand_x) +
    scale_y_continuous(expand = c(0, 0)) +
    scale_fill_manual(values = srf_fill, breaks = srf_levels, labels = srf_labels, limits = srf_levels, drop = FALSE,
                      name = "SRF", guide = guide_legend(nrow = 2, byrow = TRUE)) +
    scale_colour_manual(values = srf_ink, guide = "none") +
    labs(x = NULL, y = NULL) +
    theme_pub() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank())
}
