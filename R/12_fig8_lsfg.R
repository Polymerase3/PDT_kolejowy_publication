# 12_fig8_lsfg.R — Figure 8: ocular blood flow (LSFG) after PDT in responders and non-responders.
#   A: model mean per group and visit for four flow parameters
#   B: difference between the groups in the change from baseline to month 6, all 14 parameters
#   C: association with the SRF grade within the eye, all 14 parameters
# Models (brms) per parameter, in SD of the baseline values; priors: effects and intercept normal(0, 1), SDs exponential(1):
#   course:      y ~ visit x group + (1 | eye)            A, B
#   fluid:       y ~ visit + SRF grade (monotonic) + mean grade of the eye + (1 | eye), follow-up visits      C
#   likelihood:  Gaussian, or Student-t (nu ~ gamma(2, 0.1), at least 3) if its PSIS-LOO elpd for the course model
#                is higher by more than 2 SE
# Checks, see the values file: course model against y ~ visit + group + (1 | eye) by PSIS-LOO, in all eyes and in
# eyes with a group probability of at least 0.8.
#
# Models: 01_model_srf_groups.R (most likely group)
# Output: results/<mode>/fig8_lsfg.{png,docx}, fig8_lsfg_values.csv, fig8_lsfg_diagnostics.csv

source("R/01_model_srf_groups.R", encoding = "UTF-8")
source("R/functions/figures.R", encoding = "UTF-8")
source("R/functions/tables.R", encoding = "UTF-8")
suppressMessages({
  library(brms)
  library(tidyr)
  library(dplyr)
})

lsfg <- filter(measurements, section == "LSFG")
long <- readRDS(file.path(dir_data, "pdt_long.rds")) |>
  inner_join(srf_groups$membership, by = "eye_id") |>
  mutate(eye = eye_id, visit = factor(as.character(visit), levels = visits), group = factor(group, levels = groups),
         certain = pmax(prob_responder, prob_non_responder) >= 0.8)
var_data <- function(v) {
  x0  <- long[[v]][long$visit == "baseline"]
  mu0 <- mean(x0, na.rm = TRUE); sd0 <- sd(x0, na.rm = TRUE)
  course <- long |> transmute(eye, visit, group, certain, srf_grade, y = (.data[[v]] - mu0) / sd0) |> filter(!is.na(y))
  fluid  <- course |> filter(visit != "baseline", !is.na(srf_grade)) |>
    mutate(visit = factor(as.character(visit), levels = followup), srf_mean = mean(as.integer(srf_grade) - 1), .by = eye)
  list(course = course, fluid = fluid, mean = mu0, sd = sd0)
}
forms <- list(course = bf(y ~ visit * group + (1 | eye)), additive = bf(y ~ visit + group + (1 | eye)),
              fluid = bf(y ~ visit + mo(srf_grade) + srf_mean + (1 | eye)))
prior_lsfg <- function(family) c(prior(normal(0, 1), class = b), prior(normal(0, 1), class = Intercept), prior(exponential(1), class = sd),
                                 prior(exponential(1), class = sigma), if (family == "student") set_prior("gamma(2, 0.1)", class = "nu", lb = 3))
family_of <- function(family) if (family == "student") student() else gaussian()
fit_lsfg  <- function(form, family, data, loo = TRUE) {
  fit <- fit_brm(forms[[form]], data, family_of(family), prior_lsfg(family), settings$iter_lsfg, adapt_delta = 0.99)
  out <- fit_summary(fit)
  out$diag <- mutate(out$diag, model = form, family = family, .before = 1)
  if (loo) out$elpd <- loo_fit(fit)
  out
}

lsfg_fits <- cached("lsfg", list(as.data.frame(select(long, eye, visit, group, certain, srf_grade, all_of(lsfg$var))), settings, deparse(forms), deparse(fit_lsfg)), function() {
  vars <- setNames(lsfg$var, lsfg$var)
  kind <- expand.grid(form = names(forms), family = c("gaussian", "student"), stringsAsFactors = FALSE)
  compile_all(split(kind, seq_len(nrow(kind))), function(k) compile_brm(forms[[k$form]], var_data("mv")[[if (k$form == "fluid") "fluid" else "course"]],
    family_of(k$family), prior_lsfg(k$family)))
  both <- expand.grid(family = c("gaussian", "student"), var = lsfg$var, stringsAsFactors = FALSE)
  course <- par_lapply(split(both, seq_len(nrow(both))), function(t) fit_lsfg("course", t$family, var_data(t$var)$course), packages = c("brms", "dplyr"))
  chosen <- lapply(vars, function(v) {
    f <- setNames(course[both$var == v], both$family[both$var == v])
    d <- elpd_diff(f$student$elpd, f$gaussian$elpd)
    family <- if (d[["diff"]] > 2 * d[["se"]]) "student" else "gaussian"
    list(family = family, family_diff = d, course = f[[family]])
  })
  rest <- expand.grid(model = c("additive", "course, certain", "additive, certain", "fluid"), var = lsfg$var, stringsAsFactors = FALSE)
  fits <- par_lapply(split(rest, seq_len(nrow(rest))), function(t) {
    d <- var_data(t$var); family <- chosen[[t$var]]$family
    switch(t$model, additive = fit_lsfg("additive", family, d$course), fluid = fit_lsfg("fluid", family, d$fluid, loo = FALSE),
           fit_lsfg(sub(", certain", "", t$model), family, filter(d$course, certain)))
  }, packages = c("brms", "dplyr"))
  lapply(vars, function(v) c(chosen[[v]], setNames(fits[rest$var == v], rest$model[rest$var == v])))
})
check_diagnostics(bind_rows(lapply(lsfg$var, function(v) bind_rows(lapply(c("course", "additive", "course, certain", "additive, certain", "fluid"),
  function(m) mutate(lsfg_fits[[v]][[m]]$diag, var = v, model = m, .before = 1))))), "fig8_lsfg")

# ---- results --------------------------------------------------------------------------------------------------------
grid   <- expand.grid(group = factor(groups, levels = groups), visit = factor(visits, levels = visits))
X_grid <- model.matrix(~ visit * group, grid)
group_mean <- function(fit) b_draws(draws_df(fit), X_grid) %*% t(X_grid)              # draws x (group, visit)
change_diff <- function(fit, v) {
  mu <- group_mean(fit); at <- function(g, x) mu[, grid$group == g & grid$visit == x]
  post((at(groups[1], v) - at(groups[1], "baseline")) - (at(groups[2], v) - at(groups[2], "baseline")), n_chains(fit))
}
info  <- setNames(lapply(lsfg$var, var_data), lsfg$var)
means <- bind_rows(lapply(lsfg$var, function(v) {
  mu <- group_mean(lsfg_fits[[v]]$course)
  n  <- table(info[[v]]$course$group, info[[v]]$course$visit)
  bind_rows(lapply(seq_len(nrow(grid)), function(j) post(mu[, j] * info[[v]]$sd + info[[v]]$mean, n_chains(lsfg_fits[[v]]$course)))) |>
    mutate(var = v, group = grid$group, visit = grid$visit, n = as.integer(n[cbind(as.character(group), as.character(visit))]))
}))
contrast <- bind_rows(lapply(lsfg$var, function(v) bind_rows(lapply(followup, function(x) mutate(change_diff(lsfg_fits[[v]]$course, x), var = v, visit = x)))))
certain  <- bind_rows(lapply(lsfg$var, function(v) mutate(change_diff(lsfg_fits[[v]]$`course, certain`, "month6"), var = v)))
fluid    <- bind_rows(lapply(lsfg$var, function(v) { f <- lsfg_fits[[v]]$fluid; dr <- draws_df(f)
  bind_rows(within = post(dr$bsp_mosrf_grade, n_chains(f)), between = post(dr$b_srf_mean, n_chains(f)), .id = "part") |> mutate(var = v, n = f$diag$n_obs) }))
n_visits <- sapply(lsfg_fits[lsfg$var], function(x) x$course$diag$n_obs)

# ---- figure -------------------------------------------------------------------------------------------------------------
n_group   <- table(factor(srf_groups$membership$group, groups))
leg       <- setNames(sprintf("%s (n = %d)", group_label, n_group), names(group_label))
flow      <- c(mv = "MV, Retinal Flow", mt = "MT, Choroidal Flow", mbr = "MBR, Macula", onh_mbr = "MBR, Optic Nerve Head")
flow_text <- c(mv = "MV", mt = "MT", mbr = "macular MBR", onh_mbr = "ONH MBR")
dodge <- position_dodge(width = 0.45)
p_a <- ggplot(means |> filter(var %in% names(flow)) |> mutate(panel = factor(flow[var], flow), visit_lab = visit_factor(visit)),
              aes(visit_lab, median, colour = group, shape = group, group = group)) +
  geom_line(position = dodge, linewidth = 0.4) +
  geom_linerange(aes(ymin = lower, ymax = upper), position = dodge, linewidth = 0.5) +
  geom_point(position = dodge, size = 1.8) +
  facet_wrap(~ panel, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = unname(group_col), labels = leg, name = NULL) +
  scale_shape_manual(values = c(16, 17), labels = leg, name = NULL) +
  labs(x = NULL, y = "Model Mean (AU)") + theme_pub() + x_angled + theme(legend.position = "top")
effect_panel <- function(x, lab) ggplot(mutate(x, y = factor(lsfg$short[match(var, lsfg$var)], rev(lsfg$short))), aes(median, y)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 0.5) +
  geom_point(size = 1.8) + scale_x_continuous(labels = \(b) sub("-", "−", format(b))) +
  labs(x = lab, y = NULL) + theme_pub()
p_b <- effect_panel(filter(contrast, visit == "month6"), "Difference in Change to Month 6,\nResponders Minus Non-responders (SD)")
p_c <- effect_panel(filter(fluid, part == "within"), "Difference per SRF Grade Step\nWithin the Eye (SD)")
fig <- free(p_a, type = "label") / (p_b + p_c) + plot_layout(heights = c(1, 1.55)) + plot_annotation(tag_levels = "A")
save_figure(fig, "fig8_lsfg", height = 150, tiff_dpi = NULL)

# "28, 26, 25, 24 and 23 (MV and MT); ...": parameters grouped by their numbers of eyes
n_eyes <- function(g) means |> filter(group == g, var %in% names(flow)) |> arrange(match(var, names(flow)), visit) |>
  summarise(n = paste(n, collapse = ", "), .by = var) |> summarise(v = and_list(flow_text[var]), .by = n) |>
  with(paste(sprintf("%s (%s)", n, v), collapse = "; "))
n_fluid <- with(filter(fluid, part == "within"), n[match(lsfg$var, var)])
save_figure_docx("fig8_lsfg", height = 150,
  title = "Fig. 8 | Ocular blood flow falls after half-dose PDT in responders and non-responders alike.",
  intro = paste0("All eyes received half-dose PDT; there was no untreated control group. Responders and non-responders are the two groups of ",
                 "the course of SRF after PDT (latent class growth analysis)."),
  panels = c(
    A = paste0("Four LSFG flow parameters at each visit. Points are posterior medians of the model mean. Eyes measured at ",
               "baseline, week 1 and months 1, 3 and 6: responders, n = ", n_eyes("responder"), "; non-responders, n = ", n_eyes("non-responder"), "."),
    B = paste0("Difference between the groups in the change from baseline to month 6 for all 14 LSFG parameters. Visits, n = ", n_list(n_visits, lsfg$short), "."),
    C = paste0("Difference per one step of the SRF grade between follow-up visits of the same eye. Follow-up visits, n = ", n_list(n_fluid, lsfg$short), ".")),
  closing = paste0(
    "Bayesian mixed models with a random intercept per eye: visit, group and their interaction in A and B; visit, SRF ",
    "grade and the eye's mean grade in C. In B and C, points are posterior medians in SD of the baseline ",
    "values. Bars are 95% credible intervals; no multiplicity correction was applied. ", grade_note,
    abbr_note(c("ATI", "AU", "BOS", "BOT", "FAI", "FR", "LSFG", "MBR", "MT", "MV", "ONH", "PDT", "RI", "RR", "SRF"))))

loo_values <- bind_rows(lapply(lsfg$var, function(v) {
  e <- function(m) lsfg_fits[[v]][[m]]$elpd
  d <- list(`Student-t minus Gaussian` = lsfg_fits[[v]]$family_diff, `course minus additive` = elpd_diff(e("course"), e("additive")),
            `course minus additive, certain group` = elpd_diff(e("course, certain"), e("additive, certain")))
  bind_rows(lapply(names(d), function(k) values("not shown", lsfg$short[lsfg$var == v], paste0(k, c(", elpd", ", SE")), d[[k]][1:2], "monte_carlo", d[[k]][3:4])))
}))
short <- function(v) lsfg$short[match(v, lsfg$var)]
write_values("fig8_lsfg",
  with(means, values(if_else(var %in% names(flow), "A", "not shown"), paste(short(var), group, visit, sep = ", "), "eyes", n)),
  bind_rows(lapply(split(means, means$var %in% names(flow)), function(x) values_post(if (x$var[1] %in% names(flow)) "A" else "not shown", paste(short(x$var), x$group, x$visit, sep = ", "), x))),
  values("B", short(lsfg$var), "visits", n_visits),
  with(filter(contrast, visit == "month6"), values_post("B", paste(short(var), "change to month6, responders minus non-responders"), filter(contrast, visit == "month6"))),
  with(filter(contrast, visit != "month6"), values_post("not shown", sprintf("%s change to %s, responders minus non-responders", short(var), visit), filter(contrast, visit != "month6"))),
  values_post("not shown", paste(short(certain$var), "change to month6, eyes with a certain group"), certain),
  values("C", short(lsfg$var), "follow-up visits", n_fluid),
  with(filter(fluid, part == "within"), values_post("C", paste(short(var), "per SRF grade step within the eye"), filter(fluid, part == "within"))),
  with(filter(fluid, part == "between"), values_post("not shown", paste(short(var), "per mean SRF grade between eyes"), filter(fluid, part == "between"))),
  loo_values)
