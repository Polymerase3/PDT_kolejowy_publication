# 05_fig1_study_design.R — Figure 1: study design and eyes analysed.
#   A: timeline with the visits and examinations (schematic, not to scale)
#   B: included eyes, eyes with data at each follow-up visit, and eyes in the three main analyses
#
# Models: 01_model_srf_groups.R, 03_model_srf_transitions.R, 04_model_bcva.R (only their numbers of eyes)
# Output: results/<mode>/fig1_study_design.{png,tif}, fig1_study_design_values.csv

source("R/01_model_srf_groups.R", encoding = "UTF-8")
source("R/03_model_srf_transitions.R", encoding = "UTF-8")
source("R/04_model_bcva.R", encoding = "UTF-8")
source("R/functions/figures.R", encoding = "UTF-8")

ink <- "grey20"
lh  <- txt * 1.2                                 # line height; all coordinates are mm of the figure

# ---- A: timeline -----------------------------------------------------------------------------------
vx   <- seq(12, 166, length.out = length(visits))
y_tl <- -13; y_br <- y_tl - 6; y_ex <- y_br - 2  # timeline, bracket, examinations
a_h  <- lh + 2 - y_ex
p_a <- ggplot() +
  annotate("label", x = vx[1], y = y_tl + 10, label = "PDT", fontface = "bold", size = txt, family = font,
           linewidth = 0.4, label.r = unit(0, "mm"), fill = "white", colour = ink) +
  annotate("segment", x = 1, xend = fig_w - 2, y = y_tl, yend = y_tl, colour = ink, linewidth = 0.5,
           arrow = arrow(length = unit(1.8, "mm"), type = "closed")) +
  annotate("segment", x = vx, xend = vx, y = y_tl - 1.2, yend = y_tl + 1.2, colour = ink, linewidth = 0.5) +
  annotate("text", x = vx, y = y_tl + 2.4, label = unname(visit_label), vjust = 0, fontface = "bold", size = txt, family = font) +
  annotate("segment", x = vx, xend = vx, y = y_tl - 2.5, yend = y_br, colour = ink, linewidth = 0.4) +
  annotate("segment", x = min(vx), xend = max(vx), y = y_br, yend = y_br, colour = ink, linewidth = 0.4) +
  annotate("text", x = mean(range(vx)), y = y_ex, label = "BCVA + OCT + OCT Angiography + LSFG at Every Visit",
           vjust = 1, size = txt, family = font) +
  scale_x_continuous(limits = c(0, fig_w), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-a_h, 1), expand = c(0, 0)) +
  coord_fixed(clip = "off") +
  theme_void(base_family = font) + theme(plot.margin = margin(0, 0, 0, 0))

# ---- B: flow of the eyes ------------------------------------------------------------------------------
d     <- readRDS(file.path(dir_data, "pdt_long.rds"))
eyes  <- distinct(d, patient_id, eye_id)
n_fu  <- d |> filter(visit != "baseline") |>
  summarise(srf = sum(!is.na(srf_grade)), bcva = sum(!is.na(logmar)), .by = visit) |> arrange(visit)
n_trans <- transitions$additive$diag
n_bcva  <- n_distinct(bcva_dat$eye)

boxes <- tibble(
  id     = c("all", "groups", "trans", "bcva"),
  x      = c(85, 33, 85, 137), w = c(62, 48, 48, 48),
  title  = c("Included Eyes", "Fluid Course and\nResponse Groups", "Visit-to-Visit\nTransitions", "Visual Acuity\nby Group"),
  detail = c(sprintf("%s (%s)", plural(nrow(eyes), "eye"), plural(n_distinct(eyes$patient_id), "patient")),
             plural(nrow(srf_groups$membership), "eye"),
             sprintf("%s\n%d pairs of visits", plural(n_trans$n_eyes, "eye"), n_trans$n_obs),
             sprintf("%s with\nknown age and sex", plural(n_bcva, "eye")))) |>
  mutate(lines = lengths(strsplit(title, "\n")) + lengths(strsplit(detail, "\n")), h = lines * lh + 6)
boxes$h[-1] <- max(boxes$h[-1])
h_all <- boxes$h[1]; h_an <- boxes$h[2]; h_fu <- 4 * lh + 7
y_fu    <- -h_all / 2 - 9 - h_fu / 2
y_split <- y_fu - h_fu / 2 - 6
y_an    <- y_split - 7 - h_an / 2
boxes$y <- c(0, y_an, y_an, y_an)
rects   <- bind_rows(select(boxes, x, y, w, h), tibble(x = 85, y = y_fu, w = 150, h = h_fu))
r1 <- y_fu + h_fu / 2 - 2.5 - lh / 2; r2 <- r1 - lh - 1.5; r3 <- r2 - lh - 0.5; r4 <- r3 - lh    # rows of the follow-up box
fu_x   <- c(74, 96, 118, 140)
fu_txt <- bind_rows(
  tibble(x = 85, y = r1, label = "Follow-up After PDT", face = "bold", hj = 0.5),
  tibble(x = fu_x, y = r2, label = unname(visit_label[as.character(n_fu$visit)]), face = "bold", hj = 0.5),
  tibble(x = 24, y = c(r3, r4), label = c("Eyes with an SRF grade", "Eyes with a BCVA"), face = "plain", hj = 0),
  tibble(x = rep(fu_x, 2), y = rep(c(r3, r4), each = 4), label = as.character(c(n_fu$srf, n_fu$bcva)), face = "plain", hj = 0.5))
arrows <- tibble(x = c(85, 33, 85, 137), y = c(-h_all / 2, rep(y_split, 3)), yend = c(y_fu + h_fu / 2, rep(y_an + h_an / 2, 3)))
lines  <- tibble(x = c(85, 33), y = c(y_fu - h_fu / 2, y_split), xend = c(85, 137), yend = y_split)
y_lim  <- c(y_an - h_an / 2 - 2, h_all / 2 + 2)
p_b <- ggplot() +
  geom_rect(data = rects, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2),
            fill = "white", colour = ink, linewidth = 0.4) +
  geom_segment(data = lines, aes(x = x, y = y, xend = xend, yend = yend), colour = ink, linewidth = 0.4) +
  geom_segment(data = arrows, aes(x = x, y = y, xend = x, yend = yend), colour = ink, linewidth = 0.4,
               arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  geom_text(data = boxes, aes(x, y + (lines * lh + 1) / 2, label = title), vjust = 1, fontface = "bold",
            size = txt, lineheight = 1.2, family = font) +
  geom_text(data = boxes, aes(x, y - (lines * lh + 1) / 2, label = detail), vjust = 0, size = txt, lineheight = 1.2, family = font) +
  geom_text(data = fu_txt, aes(x, y, label = label, fontface = face, hjust = hj), size = txt, family = font) +
  scale_x_continuous(limits = c(-0.5, fig_w - 0.5), expand = c(0, 0)) +
  scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
  coord_fixed(clip = "off") +
  theme_void(base_family = font) + theme(plot.margin = margin(8, 0, 0, 0, "mm"))
b_h <- diff(y_lim) + 8

fig <- p_a / p_b + plot_layout(heights = c(a_h, b_h)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = font, face = "bold", size = 9), plot.tag.position = c(0, 1))
save_figure(fig, "fig1_study_design", height = a_h + b_h + 6, tiff_dpi = 1000)

write_values("fig1_study_design",
  values("B", "included", c("eyes", "patients"), c(nrow(eyes), n_distinct(eyes$patient_id))),
  values("B", n_fu$visit, "eyes with an SRF grade", n_fu$srf),
  values("B", n_fu$visit, "eyes with a BCVA", n_fu$bcva),
  values("B", "response groups", "eyes", nrow(srf_groups$membership)),
  values("B", "transitions", c("eyes", "pairs of visits"), c(n_trans$n_eyes, n_trans$n_obs)),
  values("B", "BCVA model", "eyes", n_bcva))
