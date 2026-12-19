# 03_model_srf_transitions.R — how the SRF grade changes from one follow-up visit to the next.
#
# Transition model (brms, cumulative logit): grade(t) ~ previous grade + interval + (1 | eye), for the
#   intervals week 1 -> month 1 -> month 3 -> month 6 and pairs of consecutive observed visits. Compared by
#   PSIS-LOO with a model in which the effect of the previous grade differs between the intervals.
# Direct model: grade at month 6 ~ grade at week 1 (cumulative logit, one row per eye), a check of the chain.
# Priors: effects and thresholds normal(0, 2.5), SD of the eyes exponential(1).
# Transition probabilities are averaged over the random intercept of the eye. The course from week 1 is the
# product of the transition matrices with the same eye effect in all intervals, averaged in the same way.
#
# Input : data/processed/pdt_long.rds
# Object: transitions, a list with
#           additive, interaction, landmark   draws of the parameters and convergence
#           loo          elpd difference, interaction minus additive
#           P            transition probabilities: draw x interval x grade now x grade next
#           course       draw x month 1 / 3 / 6 x grade at week 1 x grade then
# Used by: Figures 1, 4 and 6, Table 4 (loaded with source())

source("R/functions/setup.R", encoding = "UTF-8")
suppressMessages({
  library(brms)
  library(tidyr)
  library(dplyr)
})

srf_wide <- readRDS(file.path(dir_data, "pdt_long.rds")) |>
  filter(visit %in% followup, !is.na(srf_grade)) |>
  transmute(eye = eye_id, visit = as.character(visit), g = as.integer(srf_grade)) |>      # 1 = 0 ... 4 = +++
  pivot_wider(names_from = visit, values_from = g)
transition_dat <- bind_rows(lapply(seq_along(steps), function(i) srf_wide |>
    transmute(eye, step = steps[i], from = .data[[followup[i]]], to = .data[[followup[i + 1]]]) |>
    filter(!is.na(from), !is.na(to)))) |>
  mutate(prev = factor(glev[from], levels = glev), step = factor(step, levels = steps),
         srf_grade = factor(grades[to], levels = grades, ordered = TRUE))
landmark_dat <- srf_wide |>
  filter(!is.na(week1), !is.na(month6)) |>
  transmute(eye, w1 = factor(glev[week1], levels = glev), m6 = factor(grades[month6], levels = grades, ordered = TRUE))

# priors with every SD multiplied by s (s = 1: main model, 0.5 and 2: Table 4)
prior_transition <- function(s = 1, eye_sd = TRUE) c(
  set_prior(sprintf("normal(0, %g)", 2.5 * s), class = "b"), set_prior(sprintf("normal(0, %g)", 2.5 * s), class = "Intercept"),
  if (eye_sd) set_prior(sprintf("exponential(%g)", 1 / s), class = "sd"))

cat_prob <- function(eta, th) {            # P(grade) from the linear predictor and the thresholds
  cum <- plogis(outer(-eta, th, `+`))
  cbind(cum[, 1], cum[, 2] - cum[, 1], cum[, 3] - cum[, 2], 1 - cum[, 3])
}
transition_grid <- expand.grid(prev = factor(glev, levels = glev), step = factor(steps, levels = steps))

transitions <- cached("transitions", list(as.data.frame(transition_dat), as.data.frame(landmark_dat), settings), function() {
  specs <- list(
    additive    = list(f = bf(srf_grade ~ prev + step + (1 | eye)), data = transition_dat, prior = prior_transition(), loo = TRUE),
    interaction = list(f = bf(srf_grade ~ prev * step + (1 | eye)), data = transition_dat, prior = prior_transition(), loo = TRUE),
    landmark    = list(f = bf(m6 ~ w1), data = landmark_dat, prior = prior_transition(eye_sd = FALSE), loo = FALSE))
  compile_all(specs, function(s) compile_brm(s$f, s$data, cumulative("logit"), s$prior))
  fits <- par_lapply(specs, function(s) {
    fit <- fit_brm(s$f, s$data, cumulative("logit"), s$prior, settings$iter_transitions, adapt_delta = 0.99)
    out <- fit_summary(fit)
    out$diag$n_eyes <- n_distinct(s$data$eye)
    if (s$loo) out$elpd <- loo_fit(fit)
    out
  }, packages = c("brms", "dplyr"))

  dr <- draws_df(fits$additive)
  set_seed(2026)
  dr <- dr[sort(sample(nrow(dr), settings$n_draws_chain)), ]
  X  <- model.matrix(~ prev + step, transition_grid)[, -1]
  B  <- b_draws(dr, X); thr <- thr_draws(dr, 3); sd_eye <- dr$sd_eye__Intercept
  P <- course <- array(0, c(nrow(dr), 3, 4, 4))
  for (s in seq_len(nrow(dr))) {
    eta <- drop(X %*% B[s, ])
    for (z in z_nodes) {
      p <- cat_prob(eta + sd_eye[s] * z, thr[s, ])
      M <- diag(4)
      for (i in 1:3) {
        Ti <- p[transition_grid$step == steps[i], ]
        M  <- M %*% Ti
        P[s, i, , ]      <- P[s, i, , ] + Ti / length(z_nodes)
        course[s, i, , ] <- course[s, i, , ] + M / length(z_nodes)
      }
    }
  }
  c(fits, list(loo = elpd_diff(fits$interaction$elpd, fits$additive$elpd), P = P, course = course))
})
check_diagnostics(bind_rows(lapply(c("additive", "interaction", "landmark"), function(m) mutate(transitions[[m]]$diag, model = m, .before = 1))),
                  "model_srf_transitions")
