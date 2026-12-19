# 10_fig6_srf_transitions.R — Figure 6: probability of each SRF grade at the next visit by the current grade.
# Posterior medians of the transition model per interval; in parentheses the observed numbers of eyes.
#
# Models: 03_model_srf_transitions.R
# Output: results/<mode>/fig6_srf_transitions.{png,docx}, fig6_srf_transitions_values.csv

source("R/03_model_srf_transitions.R", encoding = "UTF-8")
source("R/functions/figures.R", encoding = "UTF-8")
source("R/functions/tables.R", encoding = "UTF-8")

step_label <- c(w1_m1 = "Week 1 to Month 1", m1_m3 = "Month 1 to Month 3", m3_m6 = "Month 3 to Month 6")
tp <- expand.grid(step = 1:3, from = 1:4, to = 1:4)
tp <- bind_cols(tp, bind_rows(Map(function(i, a, b) post(100 * transitions$P[, i, a, b]), tp$step, tp$from, tp$to)))
obs <- table(transition_dat$step, transition_dat$prev, transition_dat$srf_grade)
tp <- tp |>
  mutate(n = obs[cbind(step, from, to)], n_from = apply(obs, c(1, 2), sum)[cbind(step, from)],
         label = sprintf("%.0f%%\n(%d/%d)", median, n, n_from), step = factor(steps[step], steps, step_label),
         from = factor(grades[from], rev(grades)), to = factor(grades[to], grades))
fig <- ggplot(tp, aes(to, from, fill = median)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = label, colour = median > 55), size = txt, family = font, lineheight = 0.95, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_fill_gradient(low = "#F2F2F2", high = "#08306B", limits = c(0, 100), name = "Model Probability (%)") +
  facet_wrap(~ step) +
  guides(fill = guide_colourbar(theme = theme(legend.key.width = unit(40, "mm"), legend.key.height = unit(2.5, "mm"),
                                              legend.title.position = "left"))) +
  labs(x = "SRF Grade at the Next Visit", y = "SRF Grade at the Current Visit") +
  theme_pub() + theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.title = element_text(vjust = 1))
save_figure(fig, "fig6_srf_transitions", height = 78, tiff_dpi = NULL)

save_figure_docx("fig6_srf_transitions", height = 78,
  title = "Fig. 6 | Dry eyes mostly stay dry, and eyes with ++ or +++ seldom dry by the next visit.",
  intro = paste0(
    "Probability of each SRF grade at the next visit by the grade at the current visit, for the three intervals between ",
    sprintf("the follow-up visits (n = %s pairs of visits, from left to right; %d eyes, up to three pairs per eye). ",
            and_list(table(transition_dat$step)), n_distinct(transition_dat$eye)),
    "Percentages and colors are posterior medians from one Bayesian cumulative-logit model with the current grade and the ",
    "interval as predictors and a random intercept per eye. Parentheses give the number of eyes observed with that next ",
    "grade among all eyes with that current grade."),
  closing = paste0(grade_note, "SRF, subretinal fluid."))

lab <- with(tp, sprintf("%s, %s to %s", step, from, to))
write_values("fig6_srf_transitions",
  values("A", step_label[steps], "pairs of visits", table(transition_dat$step)),
  values("A", lab, "eyes", tp$n),
  values_post("A", lab, tp))
