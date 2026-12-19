# 08_fig4_week1_hint.R — Figure 4: the SRF grade at week 1 as an early hint of the later course.
#   A: course of a typical eye by its grade at week 1 (products of the transition probabilities)
#   B: no SRF at month 6 by the grade at week 1: direct model and visit-to-visit chain
#   C: better, same or worse grade at the next visit, mean of the three intervals
#   Median and 95% CrI; crosses: observed.
#
# Models: 03_model_srf_transitions.R
# Output: results/<mode>/fig4_week1_hint.{png,tif}, fig4_week1_hint_values.csv

source("R/03_model_srf_transitions.R", encoding = "UTF-8")
source("R/functions/figures.R", encoding = "UTF-8")

qty_col   <- c(dry = "#2a9152", moderate = "#d95a22")
qty_label <- c(dry = "Dry (0)", moderate = "++ or +++")

# ---- A: course by the grade at week 1 ---------------------------------------------------------------------
course <- bind_rows(lapply(1:4, function(g) bind_rows(lapply(0:3, function(i) {
  x   <- if (i > 0) 100 * transitions$course[, i, g, ]
  obs <- srf_wide[[followup[i + 1]]][srf_wide$week1 %in% g]
  bind_rows(dry = if (i > 0) post(x[, 1]) else post(100 * c(g == 1, g == 1)),
            moderate = if (i > 0) post(x[, 3] + x[, 4]) else post(100 * c(g >= 3, g >= 3)), .id = "quantity") |>
    mutate(week1 = g, visit = followup[i + 1], observed = if (i > 0) 100 * c(mean(obs == 1, na.rm = TRUE), mean(obs >= 3, na.rm = TRUE)) else NA)
})))) |> mutate(quantity = factor(quantity, names(qty_col)))
n_week1 <- tabulate(srf_wide$week1, 4)
facet   <- sprintf("%s at week 1\n(%d eyes)", c("Dry", grades[-1]), n_week1)
p_a <- ggplot(mutate(course, facet = factor(facet[week1], facet), visit_lab = visit_factor(visit, followup)),
              aes(visit_lab, median, colour = quantity, fill = quantity, group = quantity)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.3) +
  geom_point(aes(y = observed), shape = 4, size = 1.8, show.legend = FALSE, na.rm = TRUE) +
  facet_wrap(~ facet, nrow = 1) +
  scale_colour_manual(values = qty_col, labels = qty_label, name = NULL) +
  scale_fill_manual(values = qty_col, labels = qty_label, name = NULL) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = "Probability, %", tag = "A", caption = "×: observed") +
  theme_pub() + x_angled

# ---- B: no SRF at month 6 ------------------------------------------------------------------------------------
src_col <- c("Week 1 → month 6 model" = "black", "Visit-to-visit chain" = "grey60")
dr   <- draws_df(transitions$landmark)
X    <- model.matrix(~ w1, data.frame(w1 = factor(glev, levels = glev)))[, -1]
eta  <- b_draws(dr, X) %*% t(X)
dry6 <- bind_rows(lapply(1:4, function(g) bind_rows(
  post(100 * plogis(thr_draws(dr, 3)[, 1] - eta[, g]), n_chains(transitions$landmark)),
  post(100 * transitions$course[, 3, g, 1])) |>
    mutate(source = names(src_col), w1 = g, n = sum(landmark_dat$w1 == glev[g]), observed = 100 * mean(landmark_dat$m6[landmark_dat$w1 == glev[g]] == "0")))) |>
  mutate(source = factor(source, names(src_col)), grade = factor(grades[w1], grades))
one  <- distinct(dry6, grade, n, observed)
p_b <- ggplot(dry6, aes(grade, median, colour = source)) +
  geom_pointrange(aes(ymin = lower, ymax = upper), position = position_dodge(width = 0.5), size = 0.3) +
  geom_point(data = one, aes(grade, observed), inherit.aes = FALSE, shape = 4, size = 2, na.rm = TRUE) +
  geom_text(data = one, aes(grade, 104, label = sprintf("n = %d", n)), inherit.aes = FALSE, size = txt, family = font) +
  scale_colour_manual(values = src_col, name = NULL, guide = guide_legend(ncol = 1)) +
  scale_y_continuous(limits = c(0, 106), breaks = seq(0, 100, 25)) +
  labs(x = "SRF Grade at Week 1", y = "Dry at Month 6, %", tag = "B") +
  theme_pub()

# ---- C: next visit ----------------------------------------------------------------------------------------------
out_col <- c(Better = "#2a9152", Same = "#7f7f7f", Worse = "#961826")
from <- as.integer(transition_dat$prev); to <- as.integer(transition_dat$srf_grade)
next_visit <- bind_rows(lapply(1:4, function(g) {
  sets <- list(Better = seq_len(g - 1), Same = g, Worse = seq_len(4 - g) + g)
  bind_rows(lapply(names(sets)[lengths(sets) > 0], function(k)
    post(100 * rowMeans(sapply(1:3, function(i) rowSums(transitions$P[, i, g, sets[[k]], drop = FALSE])))) |>
      mutate(from = g, outcome = k, n_from = sum(from == g), observed = 100 * mean(to[.env$from == g] %in% sets[[k]]))))
})) |> mutate(outcome = factor(outcome, names(out_col)), grade = factor(grades[from], grades))
dodge <- position_dodge(width = 0.8)
p_c <- ggplot(next_visit, aes(grade, median, colour = outcome)) +
  geom_pointrange(aes(ymin = lower, ymax = upper), position = dodge, size = 0.3) +
  geom_point(aes(y = observed), position = dodge, shape = 4, size = 2, show.legend = FALSE) +
  geom_text(aes(y = upper + 6, label = sprintf("%.0f", median)), position = dodge, size = txt, family = font, show.legend = FALSE) +
  scale_colour_manual(values = out_col, name = "Next visit") +
  scale_y_continuous(limits = c(0, 106), breaks = seq(0, 100, 25)) +
  labs(x = "SRF Grade at a Visit", y = "Probability, %", tag = "C") +
  theme_pub()

save_figure(p_a / (p_b | p_c) + plot_layout(heights = c(1, 1.05)), "fig4_week1_hint", height = 165)

la <- with(course, paste("week 1", grades[week1], visit, quantity, sep = ", "))
lb <- with(dry6, paste("week 1", grade, source, sep = ", "))
lc <- with(next_visit, paste(grade, outcome, sep = ", "))
write_values("fig4_week1_hint",
  values("A", paste("week 1", grades), "eyes", n_week1),
  values_post("A", la[course$visit != "week1"], filter(course, visit != "week1")),
  values("A", la[course$visit != "week1"], "observed %", course$observed[course$visit != "week1"]),
  values("B", paste("week 1", one$grade), "eyes", one$n),
  values("B", paste("week 1", one$grade), "observed %", one$observed),
  values_post("B", lb, dry6),
  values_post("C", lc, next_visit),
  values("C", lc, "observed %", next_visit$observed),
  values("not shown", "interaction minus additive model", c("elpd difference", "SE"), transitions$loo[1:2], "monte_carlo", transitions$loo[3:4]))
