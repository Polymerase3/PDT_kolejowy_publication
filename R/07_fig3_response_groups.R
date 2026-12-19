# 07_fig3_response_groups.R — Figure 3: responders and non-responders.
#   A: SRF at every visit per response group (Sankey diagrams)
#   B: mean CST and % of dry eyes per visit, per response group and per CST class (observed), with the numbers of eyes
#   C: (bottom row) % of dry eyes
#   D: typical course of each group: probability of no SRF and of ++ or +++ from the latent class model,
#      95% confidence intervals from draws of the parameters from their asymptotic normal distribution
#
# Models: 01_model_srf_groups.R, 02_model_cst_groups.R
# Output: results/<mode>/fig3_response_groups.{png,tif}, fig3_response_groups_values.csv

source("R/01_model_srf_groups.R", encoding = "UTF-8")
source("R/02_model_cst_groups.R", encoding = "UTF-8")
source("R/functions/figures.R", encoding = "UTF-8")

cst_col <- c(Thin = "#56B4E9", Medium = "#CC79A7", Thick = "#332288")
d   <- readRDS(file.path(dir_data, "pdt_long.rds"))
srf <- mutate(srf_groups$membership, group = unname(group_label[group]))

# ---- A: SRF per group ---------------------------------------------------------------------------------
sa <- srf_categories(d)
sankey_panel <- function(g) {
  ids <- srf$eye_id[srf$group == g]
  srf_sankey(filter(sa, eye_id %in% ids), width = 0.5, expand_x = c(0.08, 0.14), lineheight = 0.85,
             label = function(n, pct, stratum) ifelse(n < 3, "", ifelse(stratum == "na" | n < 8, n, sprintf("%d\n%.0f%%", n, pct)))) +
    coord_cartesian(clip = "off") +
    labs(title = sprintf("%s (n = %d)", g, length(ids)))
}

# ---- B, C: observed CST and % dry per visit --------------------------------------------------------------
course <- bind_rows(srf = select(srf, eye_id, group), cst = cst_groups$membership, .id = "set") |>
  left_join(select(d, eye_id, visit, cst, srf_any, srf_grade), by = "eye_id", relationship = "many-to-many") |>
  summarise(n_eyes = n_distinct(eye_id), n_cst = sum(!is.na(cst)), cst = mean(cst, na.rm = TRUE),
            n_srf = if (visit[1] == "baseline") sum(!is.na(srf_any)) else sum(!is.na(srf_grade)),
            # every eye had SRF at baseline (inclusion criterion)
            dry = if (visit[1] == "baseline") 0 else 100 * mean(srf_grade == "0", na.rm = TRUE), .by = c(set, group, visit)) |>
  mutate(visit_lab = visit_factor(visit))
course_plot <- function(s, y, n_col, ylab, ylim, y_top, step, breaks, title = NULL, tag = NULL, legend = FALSE) {
  cols <- if (s == "srf") group_col else cst_col
  dat  <- course |> filter(set == s) |> mutate(row = y_top - step * (match(group, names(cols)) - 1), group = factor(group, names(cols)))
  n    <- dat |> filter(visit == "baseline") |> arrange(group) |> pull(n_eyes)
  key  <- distinct(dat, group, row)
  ggplot(dat, aes(visit_lab, .data[[y]], colour = group, group = group)) +
    geom_line(linewidth = 0.6) + geom_point(size = 1.5) +
    # number of eyes as a small table above the curves
    geom_text(aes(y = row, label = .data[[n_col]]), colour = "black", family = font, size = txt) +
    geom_segment(data = key, aes(x = 0.10, xend = 0.42, y = row, yend = row, colour = group), inherit.aes = FALSE, linewidth = 0.6, show.legend = FALSE) +
    geom_point(data = key, aes(x = 0.26, y = row, colour = group), inherit.aes = FALSE, size = 1.2, show.legend = FALSE) +
    annotate("text", x = 0.10, y = y_top + step * 1.1, label = "Eyes, n", hjust = 0, family = font, size = txt, fontface = "bold") +
    scale_x_discrete(expand = expansion(add = c(1, 0.4))) +
    scale_y_continuous(breaks = breaks) +
    scale_colour_manual(values = cols, labels = sprintf("%s (%d)", names(cols), n), name = NULL,
                        guide = if (legend) guide_legend(ncol = 1) else "none") +
    coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = ylab, title = title, tag = tag) +
    theme_pub() + x_angled
}
cst_panel <- function(s, title, tag = NULL) course_plot(s, "cst", "n_cst", "CST, µm (Mean)", c(190, 640), 592, 37, c(200, 300, 400), title, tag) +
  theme(axis.text.x = element_blank())
dry_panel <- function(s, tag = NULL) course_plot(s, "dry", "n_srf", "Dry, %", c(0, 148), 131, 12, seq(0, 100, 25), tag = tag, legend = TRUE)

# ---- D: typical course of each group -------------------------------------------------------------------------
# With the latent mean L of a class at a visit, P(grade <= j) = pnorm(threshold_j - L). lcmm reports the first
# threshold and the square roots of the steps to the next ones, and fixes the mean of class 1 at week 1 at 0.
qty_col  <- c(dry = "#2a9152", moderate = "#d95a22")
qty_label <- c(dry = "Dry (0)", moderate = "++ or +++")
fit <- srf_groups$fit2
stopifnot(identical(as.integer(fit$n_class), c(1L, 7L)))
class_prob <- function(th) {
  tau <- cumsum(c(th[["thresh. parm1"]], th[["thresh. parm2"]]^2, th[["thresh. parm3"]]^2))
  L   <- rbind(c(0, th[["v_m1 class1"]], th[["v_m3 class1"]], th[["v_m6 class1"]]),
               th[["intercept class2"]] + c(0, th[["v_m1 class2"]], th[["v_m3 class2"]], th[["v_m6 class2"]]))
  100 * array(c(pnorm(tau[1] - L), 1 - pnorm(tau[2] - L)), c(2, 4, 2))      # class x visit x quantity
}
set_seed(2026)
sims <- apply(MASS::mvrnorm(settings$n_draws_groups, fit$best, vcov_lcmm(fit)), 1, class_prob, simplify = FALSE)
sims <- aperm(array(unlist(sims), c(2, 4, 2, length(sims))), c(4, 1, 2, 3))
typical <- expand.grid(class = 1:2, v = 1:4, q = 1:2)
typical <- bind_cols(typical, bind_rows(Map(function(k, v, q) post(sims[, k, v, q]), typical$class, typical$v, typical$q))) |>
  mutate(estimate = class_prob(fit$best)[cbind(class, v, q)], group = factor(if_else(class == fit$resp, "Responders", "Non-responders"), names(group_col)),
         visit_lab = visit_factor(followup[v], followup), quantity = factor(names(qty_col)[q], names(qty_col)))
p_typical <- ggplot(typical, aes(visit_lab, estimate, colour = quantity, fill = quantity, group = quantity)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
  facet_wrap(~ group, ncol = 1) +
  scale_colour_manual(values = qty_col, labels = qty_label, name = NULL, guide = guide_legend(ncol = 1)) +
  scale_fill_manual(values = qty_col, labels = qty_label, name = NULL, guide = guide_legend(ncol = 1)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = "Probability, %", title = "Typical course", tag = "D") +
  theme_pub() + x_angled

sankeys <- (sankey_panel("Responders") + labs(tag = "A")) + (sankey_panel("Non-responders") + guides(fill = "none")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
fig <- wrap_plots(A = sankeys, B = cst_panel("srf", "SRF classes", "B"), C = cst_panel("cst", "CST classes"),
                  D = dry_panel("srf", "C"), F = dry_panel("cst"), E = p_typical, design = "AAA\nBCE\nDFE", heights = c(1.28, 1.14, 1.14))
save_figure(fig, "fig3_response_groups", height = 215)

n_grade <- bind_rows(lapply(names(group_col), function(g) srf_counts(filter(sa, eye_id %in% srf$eye_id[srf$group == g])) |> mutate(group = g)))
both <- inner_join(srf, cst_groups$membership, by = "eye_id", suffix = c("", "_cst")) |> count(group_cst, group)
cl   <- with(course, paste(group, visit, sep = ", "))
write_values("fig3_response_groups",
  with(n_grade, values("A", paste(group, visit_lab, srf_labels[as.character(cat)], sep = ", "), "eyes", n)),
  values("B", cl, "eyes with CST", course$n_cst),
  values("B", cl, "mean CST", course$cst),
  values("C", cl, "eyes with an SRF grade", course$n_srf),
  values("C", cl, "% dry", course$dry),
  with(typical, bind_rows(
    values("D", paste(group, followup[v], quantity, sep = ", "), "%", estimate, "optimiser"),
    values("D", paste(group, followup[v], quantity, sep = ", "), "lower", lower, "monte_carlo", se_lower),
    values("D", paste(group, followup[v], quantity, sep = ", "), "upper", upper, "monte_carlo", se_upper))),
  with(both, values("not shown", paste(group_cst, "CST,", group), "eyes", n)))
