# 11_fig7_next_visit.R — Figure 7: what predicts the SRF grade at the next visit?
#   A: one model per measurement (19): SRF grade at the next visit ~ current SRF state + interval + measurement
#      (per SD) + (1 | eye). Odds ratio of a higher grade, median, 50% and 95% CrI.
#   B, C: prediction in eyes the model has not seen (10-fold cross-validation by eye): % of grades predicted
#      exactly, and AUC for no SRF. Models with the interval only (M0), SRF (M1), and SRF with CST (M2), BCVA (M3)
#      or both (M4); "no change" predicts the current grade. 95% intervals: bootstrap of the eyes.
# All models (brms): cumulative logit, pairs of consecutive visits including baseline -> week 1. At baseline SRF was
# present but not graded, so "baseline" is its own state. Priors: effects and thresholds normal(0, 2.5), measurements
# per SD normal(0, 1.5), SD of the eyes exponential(1).
# Not in the figure: variance explained (latent R2) and odds ratios of CST and BCVA of M0 to M4, see the values file.
#
# Input : data/processed/pdt_long.rds
# Output: results/<mode>/fig7_next_visit.{png,docx}, fig7_next_visit_values.csv, fig7_next_visit_diagnostics.csv

source("R/functions/setup.R", encoding = "UTF-8")
source("R/functions/figures.R", encoding = "UTF-8")
source("R/functions/tables.R", encoding = "UTF-8")
suppressMessages({
  library(brms)
  library(tidyr)
  library(dplyr)
})

# ---- pairs of consecutive visits ---------------------------------------------------------------------------
all_steps <- c("bl_w1", steps)
state <- readRDS(file.path(dir_data, "pdt_long.rds")) |>
  transmute(eye = eye_id, visit = as.character(visit), grade = as.integer(srf_grade),
            state = if_else(visit == "baseline", "baseline", glev[as.integer(srf_grade)]), across(all_of(measurements$var)))
pairs <- bind_rows(lapply(seq_along(all_steps), function(i)
  inner_join(filter(state, visit == visits[i]), state |> filter(visit == visits[i + 1]) |> select(eye, y = grade), by = "eye") |>
    mutate(step = all_steps[i]))) |>
  filter(!is.na(state), !is.na(y)) |>
  # the level "baseline" also carries the interval baseline -> week 1
  mutate(prev = factor(state, levels = c(glev, "baseline")), s_m1m3 = as.integer(step == "m1_m3"), s_m3m6 = as.integer(step == "m3_m6"),
         step = factor(step, levels = all_steps), srf_next = factor(grades[y], levels = grades, ordered = TRUE))
z <- function(x) as.numeric(scale(x))

prior_next <- function(per_sd) c(prior(normal(0, 2.5), class = b), prior(normal(0, 2.5), class = Intercept), prior(exponential(1), class = sd),
                                 do.call(c, lapply(per_sd, function(v) set_prior("normal(0, 1.5)", class = "b", coef = v))))
fit_next <- function(formula, data, per_sd) fit_brm(formula, data, cumulative("logit"), prior_next(per_sd), settings$iter_next_visit, adapt_delta = 0.995)

# ---- A: one model per measurement -----------------------------------------------------------------------------
effects <- cached("next_visit_effects", list(as.data.frame(pairs), settings), function() {
  f <- bf(srf_next ~ prev + s_m1m3 + s_m3m6 + x + (1 | eye))
  compile_brm(f, mutate(pairs, x = 0), cumulative("logit"), prior_next("x"))
  par_lapply(setNames(measurements$var, measurements$var), function(v) {
    dat <- pairs |> transmute(eye, prev, s_m1m3, s_m3m6, srf_next, x = .data[[v]]) |> filter(!is.na(x)) |> mutate(x = z(x))
    fit_summary(fit_next(f, dat, "x"))
  }, packages = c("brms", "dplyr"))
})
odds_ratio <- function(fit, term) {
  b <- draws_df(fit)[[term]]; ch <- n_chains(fit)
  p50 <- quantile(b, c(0.25, 0.75), names = FALSE); se50 <- unname(posterior::mcse_quantile(matrix(b, ncol = ch), c(0.25, 0.75)))
  post(b, ch) |> mutate(across(starts_with("se_"), \(s) s * exp(get(sub("se_", "", cur_column())))), across(c(median, lower, upper), exp),
                        l50 = exp(p50[1]), u50 = exp(p50[2]), se_l50 = se50[1] * exp(p50[1]), se_u50 = se50[2] * exp(p50[2]))
}
eff <- bind_cols(measurements, bind_rows(lapply(measurements$var, function(v) mutate(odds_ratio(effects[[v]], "b_x"), n_pairs = effects[[v]]$diag$n_obs))))

# ---- B, C: prediction of eyes the model has not seen ---------------------------------------------------------------
dat <- pairs |> filter(!is.na(cst), !is.na(logmar)) |> mutate(cst_z = z(cst), bcva_z = z(logmar))
set_seed(2026)
n_folds <- 10
fold <- loo::kfold_split_grouped(K = n_folds, x = dat$eye)
models <- list(
  M0 = list(f = bf(srf_next ~ step + (1 | eye)), per_sd = NULL),
  M1 = list(f = bf(srf_next ~ prev + s_m1m3 + s_m3m6 + (1 | eye)), per_sd = NULL),
  M2 = list(f = bf(srf_next ~ prev + s_m1m3 + s_m3m6 + cst_z + (1 | eye)), per_sd = "cst_z"),
  M3 = list(f = bf(srf_next ~ prev + s_m1m3 + s_m3m6 + bcva_z + (1 | eye)), per_sd = "bcva_z"),
  M4 = list(f = bf(srf_next ~ prev + s_m1m3 + s_m3m6 + cst_z + bcva_z + (1 | eye)), per_sd = c("cst_z", "bcva_z")))
prediction <- cached("next_visit_prediction", list(as.data.frame(dat), fold, settings), function() {
  tasks <- expand.grid(fold = 0:n_folds, model = names(models), stringsAsFactors = FALSE)      # fold 0: all data
  compile_all(models, function(m) compile_brm(m$f, dat, cumulative("logit"), prior_next(m$per_sd)))
  out <- par_lapply(split(tasks, seq_len(nrow(tasks))), function(t) {
    spec <- models[[t$model]]
    if (t$fold == 0) {
      fit <- fit_next(spec$f, dat, spec$per_sd)
      vf  <- apply(posterior_linpred(fit, re_formula = NA), 1, var)
      ve  <- as_draws_df(fit)$sd_eye__Intercept^2
      return(c(fit_summary(fit), list(r2 = cbind(marginal = vf, conditional = vf + ve) / (vf + ve + pi^2 / 3))))
    }
    fit  <- fit_next(spec$f, dat[fold != t$fold, ], spec$per_sd)
    set_seed(2026)                                   # a new eye gets an intercept drawn from the fitted normal distribution
    ep   <- posterior_epred(fit, newdata = dat[fold == t$fold, ], allow_new_levels = TRUE, sample_new_levels = "gaussian")
    half <- rep(rep(1:4, each = 2), each = dim(ep)[1] / 8) * 2 - rep(1:0, each = dim(ep)[1] / 8)    # 8 half chains, for the Monte Carlo error
    list(probs = apply(ep, c(2, 3), mean), batches = lapply(1:8, function(h) apply(ep[half == h, , , drop = FALSE], c(2, 3), mean)),
         diag = fit_summary(fit)$diag)
  }, packages = c("brms", "dplyr"))
  lapply(split(out, factor(tasks$model, names(models))), function(m) {
    P <- matrix(NA_real_, nrow(dat), 4); B <- rep(list(P), 8)
    for (k in seq_len(n_folds)) {
      P[fold == k, ] <- m[[k + 1]]$probs
      for (h in 1:8) B[[h]][fold == k, ] <- m[[k + 1]]$batches[[h]]
    }
    list(P = P, batches = B, full = m[[1]], diag = bind_rows(lapply(m, `[[`, "diag")) |> mutate(part = c("all data", paste("fold", 1:n_folds))))
  })
})
check_diagnostics(bind_rows(
  bind_rows(lapply(names(effects), function(v) mutate(effects[[v]]$diag, model = v, part = "all data"))),
  bind_rows(lapply(names(prediction), function(m) mutate(prediction[[m]]$diag, model = m)))) |> relocate(model, part), "fig7_next_visit")

y         <- dat$y
follow_up <- dat$step != "bl_w1"
no_change <- matrix(0, nrow(dat), 4)
no_change[cbind(which(follow_up), as.integer(dat$prev[follow_up]))] <- 1
auc <- function(score, case) (sum(rank(score)[case]) - sum(case) * (sum(case) + 1) / 2) / (sum(case) * sum(!case))
metrics  <- function(P, idx) c(accuracy = mean(max.col(P, ties.method = "first")[idx] == y[idx]), auc_dry = auc(P[idx, 1], y[idx] == 1))
preds    <- c(lapply(prediction, `[[`, "P"), list(no_change = no_change))
subsets  <- list(all = rep(TRUE, nrow(dat)), follow_up = follow_up)
eye_rows <- split(seq_len(nrow(dat)), dat$eye)
set_seed(2026)
boot_eyes <- replicate(settings$n_boot_eyes, unlist(eye_rows[sample(length(eye_rows), replace = TRUE)], use.names = FALSE), simplify = FALSE)
# estimate, bootstrap interval, and the Monte Carlo error from the spread of the same quantity over the 8 half chains
# (at least what one changed prediction would do)
summarise_metric <- function(s, f, shown) {
  keep <- subsets[[s]]
  est  <- f(preds, which(keep))
  bs   <- sapply(boot_eyes, function(b) f(preds, b[keep[b]]))
  one  <- c(accuracy = 1 / sum(keep), auc_dry = 0.002)
  mc   <- apply(sapply(1:8, function(h) f(c(lapply(prediction, function(m) m$batches[[h]]), list(no_change = no_change)), which(keep))), 1, sd) / sqrt(8)
  tibble(subset = s, metric = names(est), n = sum(keep), estimate = est, lower = apply(bs, 1, quantile, 0.025, names = FALSE, na.rm = TRUE),
         upper = apply(bs, 1, quantile, 0.975, names = FALSE, na.rm = TRUE), mcse = pmax(mc, one[names(est)] / 2))
}
pred <- bind_rows(lapply(names(subsets), function(s) bind_rows(lapply(names(preds), function(m)
  if (m == "no_change" && s == "all") NULL else mutate(summarise_metric(s, function(p, i) metrics(p[[m]], i)), model = m)))))
# no grade was recorded at baseline, so "no change" exists only for the follow-up pairs
dif <- summarise_metric("all", function(p, i) metrics(p$M4, i) - metrics(p$M1, i))

# ---- figure ------------------------------------------------------------------------------------------------------------
p_a <- ggplot(mutate(eff, y = factor(short, rev(short)), section = factor(section, unique(section))), aes(median, y)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 0.4) +
  geom_linerange(aes(xmin = l50, xmax = u50), linewidth = 1.2) +
  geom_point(size = 1.8) +
  facet_grid(section ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10(breaks = c(0.5, 0.7, 1, 1.5, 2), labels = \(x) format(x, drop0trailing = TRUE)) +
  labs(x = "OR of a Higher SRF Grade at the\nNext Visit per 1 SD (Log Scale)", y = NULL) +
  theme_pub() + theme(strip.text.y = element_blank(), panel.spacing.y = unit(3, "mm"))
model_label  <- c(M0 = "Interval Only", M1 = "SRF", M2 = "SRF + CST", M3 = "SRF + BCVA", M4 = "SRF + CST + BCVA", no_change = "No Change")
subset_label <- c(all = sprintf("All Pairs of Visits (n = %d)", nrow(dat)), follow_up = sprintf("Follow-up Pairs (n = %d)", sum(follow_up)))
pred_panel <- function(m, k, x) {
  dodge <- position_dodge(width = 0.55, orientation = "y", reverse = TRUE)
  ggplot(pred |> filter(metric == m) |> mutate(y = factor(model_label[model], rev(model_label)), subset = factor(subset, names(subsets))),
         aes(k * estimate, y, colour = subset, shape = subset)) +
    geom_linerange(aes(xmin = k * lower, xmax = k * upper), linewidth = 0.5, position = dodge) +
    geom_point(size = 1.8, position = dodge) +
    scale_colour_manual(values = c("black", "grey55"), labels = subset_label, name = NULL) +
    scale_shape_manual(values = c(16, 17), labels = subset_label, name = NULL) +
    labs(x = x, y = NULL) + theme_pub()
}
fig <- p_a + (pred_panel("accuracy", 100, "Grade Predicted Exactly (%)") / pred_panel("auc_dry", 1, "AUC for a Dry Macula at the Next Visit") +
                plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.direction = "vertical")) +
  plot_layout(widths = c(1, 1)) + plot_annotation(tag_levels = "A")
save_figure(fig, "fig7_next_visit", height = 118, tiff_dpi = NULL)

dif_ci <- function(m, k, digits, unit) with(filter(dif, metric == m), sprintf("%s%s (95%% CI, %s to %s)", fmt_num(k * estimate, digits), unit,
                                                                              fmt_num(k * lower, digits), fmt_num(k * upper, digits)))
save_figure_docx("fig7_next_visit", height = 118,
  title = "Fig. 7 | The current SRF grade predicts the next one, and CST and BCVA add little.",
  panels = c(
    A = paste0("Odds ratio of a higher SRF grade at the next visit per 1 SD of each measurement at the current ",
               "visit, from one Bayesian cumulative-logit model per measurement, adjusted for the current SRF grade and the ",
               "interval, with a random intercept per eye. Points are posterior medians; thick and thin bars are 50% and 95% ",
               "credible intervals. Pairs of visits, n = ", n_list(eff$n_pairs, eff$short), ". No multiplicity correction was applied."),
    B = "Percentage of next-visit SRF grades predicted exactly by models with the predictors named on the axis.",
    C = "AUC for a dry macula (grade 0) at the next visit, from the same models."),
  closing = paste0(
    sprintf("In B and C, n = %d pairs of %d eyes; the %d follow-up pairs leave out the pairs from baseline to ", nrow(dat), n_distinct(dat$eye), sum(follow_up)),
    "week 1, because SRF was present but not graded at baseline. Each eye was predicted by models fitted without it ",
    sprintf("(10-fold cross-validation). Bars are 95%% bootstrap intervals (%d resamples of eyes). ", settings$n_boot_eyes),
    "Interval Only uses no measurement, and No Change takes the current grade as the prediction. Difference between ",
    sprintf("SRF + CST + BCVA and SRF in all pairs: %s in exact grades and %s in AUC. ",
            dif_ci("accuracy", 100, 1, " percentage points"), dif_ci("auc_dry", 1, 2, "")),
    grade_note, abbr_note(c("ATI", "AUC", "BCVA", "BOS", "BOT", "CCT", "CST", "FAI", "FR", "MBR", "MT", "MV", "ONH", "OR", "RI", "RR", "SRF", "WMV"))))

# ---- numbers ----------------------------------------------------------------------------------------------------------------
metric_values <- function(panel, label, x) bind_rows(lapply(c("estimate", "lower", "upper"), function(s)
  values(panel, label, s, x[[s]], "monte_carlo", x$mcse)))
r2 <- bind_rows(lapply(names(models), function(m) bind_rows(lapply(c("marginal", "conditional"), function(k)
  mutate(post(prediction[[m]]$full$r2[, k], n_chains(prediction[[m]]$full)), label = sprintf("%s, %s R2", model_label[[m]], k))))))
coefs <- bind_rows(lapply(names(models)[3:5], function(m) bind_rows(lapply(models[[m]]$per_sd, function(v)
  mutate(odds_ratio(prediction[[m]]$full, paste0("b_", v)), label = sprintf("%s, OR per SD of %s", model_label[[m]], c(cst_z = "CST", bcva_z = "BCVA")[[v]]))))))
write_values("fig7_next_visit",
  values("A", eff$short, "pairs of visits", eff$n_pairs),
  values_post("A", eff$short, eff),
  values("A", eff$short, "lower 50%", eff$l50, "monte_carlo", eff$se_l50),
  values("A", eff$short, "upper 50%", eff$u50, "monte_carlo", eff$se_u50),
  values("B, C", subset_label, "eyes", c(n_distinct(dat$eye), n_distinct(dat$eye[follow_up]))),
  metric_values("B, C", paste(model_label[pred$model], pred$subset, pred$metric, sep = ", "), pred),
  metric_values("legend", paste("SRF + CST + BCVA minus SRF,", dif$metric), dif),
  values_post("not shown", r2$label, r2),
  values_post("not shown", coefs$label, coefs))
