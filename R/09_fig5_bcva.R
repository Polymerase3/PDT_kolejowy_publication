# 09_fig5_bcva.R — Figure 5: visual acuity after PDT in responders and non-responders.
#   A: model mean per group and visit, 95% CrI (thick) and 99% CrI (thin), grey lines: posterior draws;
#      brackets where the 95% CrI of the difference between the groups excludes 0
#   B: % of eyes with a gain of at least one line (0.1 logMAR) from baseline, median and 95% CrI; crosses: observed
#
# Models: 04_model_bcva.R (BCVA and gain models, imputed groups)
# Output: results/<mode>/fig5_bcva.{png,tif}, fig5_bcva_values.csv

source("R/04_model_bcva.R", encoding = "UTF-8")
source("R/functions/figures.R", encoding = "UTF-8")

ch <- n_chains(bcva$main)
means <- bind_rows(lapply(visits, function(v) bind_rows(lapply(1:2, function(k) {
  x  <- bcva$mean[[v]][, k]
  q  <- c(0.005, 0.995)
  se <- unname(posterior::mcse_quantile(matrix(x, ncol = ch), q))
  mutate(post(x, ch), group = names(group_col)[k], visit = v, lower99 = quantile(x, q[1], names = FALSE), upper99 = quantile(x, q[2], names = FALSE),
         se_lower99 = se[1], se_upper99 = se[2])
}))))
diffs <- bind_rows(lapply(visits, function(v) mutate(post(bcva$mean[[v]][, 2] - bcva$mean[[v]][, 1], ch), visit = v)))

# ---- A ------------------------------------------------------------------------------------------------------
n_group <- distinct(bcva_dat, eye, srf_group) |> count(srf_group) |> pull(n)
leg     <- setNames(sprintf("%s (%d eyes)", names(group_col), n_group), names(group_col))
dx      <- c(Responders = -0.13, `Non-responders` = 0.13)
means   <- mutate(means, x = match(visit, visits) + dx[group], group = factor(group, names(group_col)))
set_seed(2026)
ids   <- sample(nrow(bcva$mean[[1]]), settings$n_draws_lines)
lines <- bind_rows(lapply(visits, function(v) bind_rows(lapply(1:2, function(k)
  tibble(group = names(group_col)[k], x = match(v, visits) + dx[k], draw = seq_along(ids), value = bcva$mean[[v]][ids, k])))))
# the axis is reversed, so the brackets lie below the intervals
br <- diffs |> filter(lower > 0 | upper < 0) |>
  left_join(summarise(means, y = max(upper99) + 0.03, .by = visit), by = "visit") |> mutate(xc = match(visit, visits))
p_a <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  geom_line(data = lines, aes(x, value, group = interaction(group, draw)), colour = "grey55", alpha = 0.035, linewidth = 0.25) +
  geom_linerange(data = means, aes(x, ymin = lower99, ymax = upper99, colour = group), linewidth = 0.45) +
  geom_linerange(data = means, aes(x, ymin = lower, ymax = upper, colour = group), linewidth = 1.4) +
  geom_point(data = means, aes(x, median, fill = group), shape = 21, colour = "white", size = 2.3, stroke = 0.5) +
  geom_segment(data = br, aes(x = xc + dx[[1]], xend = xc + dx[[2]], y = y, yend = y), linewidth = 0.35) +
  geom_segment(data = br, aes(x = xc + dx[[1]], xend = xc + dx[[1]], y = y, yend = y - 0.012), linewidth = 0.35) +
  geom_segment(data = br, aes(x = xc + dx[[2]], xend = xc + dx[[2]], y = y, yend = y - 0.012), linewidth = 0.35) +
  geom_text(data = br, aes(xc, y + 0.028, label = sprintf("Δ %.2f", median)), size = txt, family = font) +
  scale_x_continuous(breaks = seq_along(visits), labels = unname(visit_label), expand = expansion(add = 0.4)) +
  scale_y_reverse(sec.axis = sec_axis(~ 10^(-.x), name = "Decimal Acuity", breaks = c(0.5, 0.6, 0.8, 1, 1.25),
                                      labels = c("0.5", "0.6", "0.8", "1.0", "1.25"))) +
  scale_colour_manual(values = group_col, labels = leg, name = NULL) +
  scale_fill_manual(values = group_col, guide = "none") +
  labs(x = "Time After PDT", y = "BCVA, logMAR (Model Mean)", tag = "A") +
  theme_pub()

# ---- B --------------------------------------------------------------------------------------------------------
obs  <- gain_data(bcva_dat) |> summarise(observed = 100 * mean(gain), n = n(), .by = c(srf_group, visit))
gain <- bind_rows(lapply(followup, function(v) bind_rows(lapply(1:2, function(k)
  mutate(post(bcva$gain_pct[[v]][, k], n_chains(bcva$gain)), srf_group = groups[k], visit = v))))) |>
  left_join(obs, by = c("srf_group", "visit")) |>
  mutate(group = factor(unname(group_label[srf_group]), names(group_col)), visit_lab = visit_factor(visit, followup))
dodge <- position_dodge(width = 0.5)
p_b <- ggplot(gain, aes(visit_lab, median, colour = group)) +
  geom_pointrange(aes(ymin = lower, ymax = upper), position = dodge, size = 0.3, linewidth = 0.7) +
  geom_point(aes(y = observed), position = dodge, shape = 4, size = 2) +
  scale_colour_manual(values = group_col, labels = leg, name = NULL, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Time After PDT", y = "Gain of ≥ 1 Line, % of Eyes", tag = "B", caption = "×: observed") +
  theme_pub() + x_angled
save_figure((p_a | p_b) + plot_layout(widths = c(1.45, 1), guides = "collect") & theme(legend.position = "bottom"), "fig5_bcva", height = 100)

# ---- numbers ------------------------------------------------------------------------------------------------------
# effects of the BCVA model with imputed groups, and with each eye in its most likely group
effects <- function(fit) { dr <- draws_df(fit); bind_rows(lapply(c("b_age_c", "b_sexM"), function(p) mutate(post(dr[[p]], n_chains(fit)), term = p))) }
modal_diff <- { dr <- draws_df(bcva$modal); bind_rows(lapply(visits, function(v) {
  X <- group_x(v, visits); mutate(post(drop(b_draws(dr, X) %*% (X[2, ] - X[1, ])), n_chains(bcva$modal)), visit = v) })) }
lm <- paste(means$group, means$visit, sep = ", "); lg <- paste(gain$group, gain$visit, sep = ", ")
fx <- effects(bcva$main)
write_values("fig5_bcva",
  values("A", names(group_col), "eyes", n_group),
  values_post("A", lm, means),
  values("A", lm, "lower 99%", means$lower99, "monte_carlo", means$se_lower99),
  values("A", lm, "upper 99%", means$upper99, "monte_carlo", means$se_upper99),
  values_post("A", paste("non-responders minus responders,", diffs$visit), diffs),
  values("B", lg, "eyes", gain$n),
  values("B", lg, "observed %", gain$observed),
  values_post("B", lg, gain),
  values_post("not shown", c("age, per decade", "men minus women"), fx),
  values_post("not shown", paste("most likely group, non-responders minus responders,", modal_diff$visit), modal_diff))
