# 04_model_bcva.R — visual acuity (BCVA) after PDT in responders and non-responders.
#
# BCVA model (brms): logMAR ~ visit x group + age + sex + (1 + months | eye), Gaussian; logMAR 0 (decimal 1.0,
#   the ceiling of the chart) is left-censored. Priors: effects normal(0, 0.3), intercept normal(0, 1), SDs
#   exponential(1), correlation lkj(2).
# Gain model: gain of at least one line (0.1 logMAR) from baseline, yes / no ~ visit x group + age + sex +
#   (1 | eye), logistic. Priors: effects normal(0, 1.5), intercept normal(0, 2.5), SD exponential(1).
# The group of an eye is uncertain, so it is drawn 20 times from the group probabilities of the latent class
#   model; each dataset is fitted and the posterior draws are pooled. Check: each eye in its most likely group.
# Eyes with known age and sex. Means and percentages are averaged over the age and sex of these eyes, and the
#   percentages also over the random intercept of the eye.
#
# Input : data/processed/pdt_long.rds, srf_groups (01_model_srf_groups.R)
# Object: bcva, a list with
#           main, modal, gain   draws of the parameters and convergence
#           mean         draws of the mean logMAR per group and visit
#           gain_pct     draws of the % of eyes with a gain per group and visit
#         bcva_dat (most likely group), bcva_imputed (one dataset per draw of the groups), gain_data()
# Used by: Figures 1 and 5, Table 4 (loaded with source())

source("R/01_model_srf_groups.R", encoding = "UTF-8")
suppressMessages({
  library(brms)
  library(tidyr)
  library(dplyr)
})

# age per decade, centred on all rows of the data
bcva_all <- readRDS(file.path(dir_data, "pdt_long.rds")) |>
  mutate(eye = eye_id, age_c = (age - mean(age, na.rm = TRUE)) / 10) |>
  filter(!is.na(logmar)) |>
  mutate(visit = factor(as.character(visit), levels = visits), months = unname(visit_months[as.character(visit)]),
         cens = if_else(logmar == 0, "left", "none"))
bcva_known <- filter(bcva_all, !is.na(age_c), !is.na(sex))

# groups drawn from their probabilities
set_seed(2026)
group_draws <- lapply(seq_len(settings$n_imputations), function(i)
  groups[apply(as.matrix(srf_groups$membership[, c("prob_responder", "prob_non_responder")]), 1, function(p) sample(1:2, 1, prob = p))])
with_group <- function(x, g) inner_join(x, tibble(eye = srf_groups$membership$eye_id, srf_group = factor(g, levels = groups)), by = "eye")
imputed    <- function(x) lapply(group_draws, function(g) with_group(x, g))
bcva_dat     <- with_group(bcva_known, srf_groups$membership$group)
bcva_imputed <- imputed(bcva_known)

# gain of one line: 0.095 is 0.1 after rounding (decimal 0.8 to 1.0 is 0.097)
gain_data <- function(x) x |>
  filter(visit != "baseline") |>
  inner_join(x |> filter(visit == "baseline") |> select(eye, logmar_base = logmar), by = "eye") |>
  transmute(eye, visit = factor(as.character(visit), levels = followup), srf_group, age_c, sex,
            gain = as.integer(logmar_base - logmar >= 0.095))

prior_bcva <- function(s = 1) c(
  set_prior(sprintf("normal(0, %g)", 0.3 * s), class = "b"), set_prior(sprintf("normal(0, %g)", s), class = "Intercept"),
  set_prior(sprintf("exponential(%g)", 1 / s), class = "sd"), set_prior(sprintf("exponential(%g)", 1 / s), class = "sigma"),
  set_prior("lkj(2)", class = "cor"))
prior_gain <- function(s = 1) c(
  set_prior(sprintf("normal(0, %g)", 1.5 * s), class = "b"), set_prior(sprintf("normal(0, %g)", 2.5 * s), class = "Intercept"),
  set_prior(sprintf("exponential(%g)", 1 / s), class = "sd"))
f_bcva <- bf(logmar | cens(cens) ~ visit * srf_group + age_c + sex + (1 + months | eye))
f_gain <- bf(gain ~ visit * srf_group + age_c + sex + (1 | eye))

# design rows of both groups at one visit; effects of age and sex of the modelled eyes
group_x   <- function(v, levels) model.matrix(~ visit * srf_group, data.frame(visit = factor(v, levels = levels), srf_group = factor(groups, levels = groups)))
age_sex_x <- function(dat) model.matrix(~ age_c + sex, distinct(dat, eye, age_c, sex))[, -1]
# % with a gain: draws x groups
gain_pct <- function(dr, v, age_sex = NULL) {
  X   <- group_x(v, followup)
  eta <- b_draws(dr, X) %*% t(X)
  off <- if (is.null(age_sex)) matrix(0, nrow(dr), 1) else b_draws(dr, age_sex) %*% t(age_sex)
  100 * sapply(1:2, function(k) {
    p <- 0
    for (z in z_nodes) p <- p + rowMeans(plogis(eta[, k] + off + dr$sd_eye__Intercept * z))
    p / length(z_nodes)
  })
}

bcva <- cached("bcva", list(lapply(bcva_imputed, as.data.frame), as.data.frame(bcva_dat), settings, deparse(gain_data), deparse(gain_pct)), function() {
  n     <- length(bcva_imputed)
  tasks <- c(lapply(bcva_imputed, function(x) list(model = "main", data = x)),
             lapply(bcva_imputed, function(x) list(model = "gain", data = gain_data(x))),
             list(list(model = "modal", data = bcva_dat)))
  compile_all(1:2, function(i) if (i == 1) compile_brm(f_bcva, bcva_imputed[[1]], gaussian(), prior_bcva()) else
    compile_brm(f_gain, gain_data(bcva_imputed[[1]]), bernoulli(), prior_gain()))
  fits <- par_lapply(tasks, function(t) fit_summary(
    if (t$model == "gain") fit_brm(f_gain, t$data, bernoulli(), prior_gain(), settings$iter_bcva, adapt_delta = 0.95) else
      fit_brm(f_bcva, t$data, gaussian(), prior_bcva(), if (t$model == "main") settings$iter_bcva else settings$iter_bcva_modal,
              adapt_delta = 0.95)), packages = c("brms", "dplyr"))
  out <- list(main = pool_fits(fits[1:n]), gain = pool_fits(fits[n + 1:n]), modal = fits[[2 * n + 1]])

  dr <- draws_df(out$main); Z <- age_sex_x(bcva_dat)
  off <- rowMeans(b_draws(dr, Z) %*% t(Z))
  out$mean <- sapply(visits, function(v) { X <- group_x(v, visits); b_draws(dr, X) %*% t(X) + off }, simplify = FALSE)
  dr <- draws_df(out$gain); Z <- age_sex_x(gain_data(bcva_dat))
  out$gain_pct <- sapply(followup, function(v) gain_pct(dr, v, Z), simplify = FALSE)
  out
})
check_diagnostics(bind_rows(lapply(c("main", "modal", "gain"), function(m) mutate(bcva[[m]]$diag, model = m, .before = 1))), "model_bcva")
