# 16_table4_sensitivity.R — Table 4: do the results of Figures 3, 4 and 5 hold if one choice of the model is changed?
#   Figure 3     response groups: age and sex as predictors of the group or of the SRF grade; one eye per patient
#   Figure 4A, C transition model (no SRF at month 6 by the grade at week 1); Figure 4B direct model
#   Figure 5A    BCVA, change from baseline to month 6; Figure 5B gain of at least one line at month 6
# Changes: SD of every prior halved (narrower) or doubled (broader); age and sex added (Figure 4) or removed (Figure 5);
#   one eye per patient (the right eye of patients with both eyes); effect of the previous grade differs between the
#   intervals (4A); each eye in its most likely group (5); ordinal model of the chart lines instead of logMAR (5A).
#
# Models: 01_model_srf_groups.R, 03_model_srf_transitions.R, 04_model_bcva.R and the variants fitted here
# Output: results/<mode>/table4_sensitivity.docx, table4_sensitivity_values.csv, table4_sensitivity_diagnostics.csv

source("R/01_model_srf_groups.R", encoding = "UTF-8")
source("R/03_model_srf_transitions.R", encoding = "UTF-8")
source("R/04_model_bcva.R", encoding = "UTF-8")
source("R/functions/tables.R", encoding = "UTF-8")

# ---- data --------------------------------------------------------------------------------------------------------
eye_tab <- readRDS(file.path(dir_data, "pdt_long.rds")) |>
  mutate(eye_side = eye, eye = eye_id, age_c = (age - mean(age, na.rm = TRUE)) / 10) |> distinct(eye, eye_side, patient_id, age_c, sex)
drop_eye <- eye_tab |> filter(n() > 1, .by = patient_id) |> filter(eye_side == "OL") |> pull(eye)
known    <- eye_tab$eye[!is.na(eye_tab$age_c) & !is.na(eye_tab$sex)]
one_eye  <- function(x) filter(x, !eye %in% drop_eye)
with_cov <- function(x) x |> inner_join(select(eye_tab, eye, age_c, sex), by = "eye") |> filter(eye %in% known)
# chart lines from the best to the worst
va_lines  <- sort(unique(bcva_all$visus_dec), decreasing = TRUE)
va_logmar <- -log10(va_lines) + 0
with_line <- function(x) mutate(x, va_line = factor(as.character(visus_dec), levels = as.character(va_lines), ordered = TRUE))

# ---- variants of the Bayesian models --------------------------------------------------------------------------------
prior_lines <- c(prior(normal(0, 1.5), class = b), prior(normal(0, 2.5), class = Intercept), prior(exponential(1), class = sd), prior(lkj(2), class = cor))
f_tr <- bf(srf_grade ~ prev + step + (1 | eye)); f_lm <- bf(m6 ~ w1)
cml  <- cumulative("logit")
# data: one dataset, or a list with one per draw of the groups. init_r: range of the random starting values (Stan: 2); with 2,
# single chains of these two models got stuck far from the others
specs <- list(
  "4A|narrower" = list(f = f_tr, family = cml, prior = prior_transition(0.5), data = transition_dat),
  "4A|broader"  = list(f = f_tr, family = cml, prior = prior_transition(2), data = transition_dat),
  "4A|agesex"   = list(f = bf(srf_grade ~ prev + step + age_c + sex + (1 | eye)), family = cml, prior = prior_transition(), data = with_cov(transition_dat)),
  "4A|oneeye"   = list(f = f_tr, family = cml, prior = prior_transition(), data = one_eye(transition_dat)),
  "4B|narrower" = list(f = f_lm, family = cml, prior = prior_transition(0.5, eye_sd = FALSE), data = landmark_dat),
  "4B|broader"  = list(f = f_lm, family = cml, prior = prior_transition(2, eye_sd = FALSE), data = landmark_dat),
  "4B|agesex"   = list(f = bf(m6 ~ w1 + age_c + sex), family = cml, prior = prior_transition(eye_sd = FALSE), data = with_cov(landmark_dat)),
  "4B|oneeye"   = list(f = f_lm, family = cml, prior = prior_transition(eye_sd = FALSE), data = one_eye(landmark_dat)),
  "5A|narrower" = list(f = f_bcva, family = gaussian(), prior = prior_bcva(0.5), data = bcva_imputed),
  "5A|broader"  = list(f = f_bcva, family = gaussian(), prior = prior_bcva(2), data = bcva_imputed, init_r = 0.5),
  "5A|agesex"   = list(f = bf(logmar | cens(cens) ~ visit * srf_group + (1 + months | eye)), family = gaussian(), prior = prior_bcva(), data = imputed(bcva_all)),
  "5A|oneeye"   = list(f = f_bcva, family = gaussian(), prior = prior_bcva(), data = lapply(bcva_imputed, one_eye), init_r = 0.5),
  "5A|lines"    = list(f = bf(va_line ~ visit * srf_group + age_c + sex + (1 + months | eye)), family = cml, prior = prior_lines, data = lapply(bcva_imputed, with_line)),
  "5B|narrower" = list(f = f_gain, family = bernoulli(), prior = prior_gain(0.5), data = lapply(bcva_imputed, gain_data)),
  "5B|broader"  = list(f = f_gain, family = bernoulli(), prior = prior_gain(2), data = lapply(bcva_imputed, gain_data)),
  "5B|agesex"   = list(f = bf(gain ~ visit * srf_group + (1 | eye)), family = bernoulli(), prior = prior_gain(), data = lapply(imputed(bcva_all), gain_data)),
  "5B|oneeye"   = list(f = f_gain, family = bernoulli(), prior = prior_gain(), data = lapply(lapply(bcva_imputed, one_eye), gain_data)),
  "5B|modal"    = list(f = f_gain, family = bernoulli(), prior = prior_gain(), data = gain_data(bcva_dat)))
datasets <- function(s) if (is.data.frame(s$data)) list(s$data) else s$data

# ---- key result of each model: draws x columns of the table ----------------------------------------------------------------
cov_x   <- function(eyes) model.matrix(~ age_c + sex, filter(eye_tab, eye %in% eyes))[, -1]
age_sex <- function(dr, eyes) if ("b_age_c" %in% names(dr)) { Z <- cov_x(eyes); b_draws(dr, Z) %*% t(Z) } else matrix(0, nrow(dr), 1)
with_diff <- function(x) cbind(x, x[, 1] - x[, 2])                          # responders minus non-responders
# 4A: % without SRF at month 6 by the grade at week 1, with the draws of 03_model_srf_transitions.R
dry_chain <- function(dr, eyes, rhs = ~ prev + step) {
  set_seed(2026)
  dr  <- dr[sort(sample(nrow(dr), settings$n_draws_chain)), ]
  X   <- model.matrix(rhs, transition_grid)[, -1]
  eta <- b_draws(dr, X) %*% t(X); thr <- thr_draws(dr, 3); off <- age_sex(dr, eyes)
  100 * t(vapply(seq_len(nrow(dr)), function(s) {
    u   <- as.vector(outer(off[s, ], dr$sd_eye__Intercept[s] * z_nodes, `+`))
    cum <- lapply(1:3, function(j) plogis(thr[s, j] - outer(u, eta[s, ], `+`)))           # (eye, node) x (grade, interval)
    p   <- list(cum[[1]], cum[[2]] - cum[[1]], cum[[3]] - cum[[2]], 1 - cum[[3]])
    at  <- function(i, to) p[[to]][, transition_grid$step == steps[i], drop = FALSE]
    v   <- at(3, 1)
    for (i in 2:1) v <- Reduce(`+`, lapply(1:4, function(to) at(i, to) * v[, to]))
    colMeans(v)
  }, numeric(4)))
}
dry_direct <- function(dr, eyes) {
  X <- model.matrix(~ w1, data.frame(w1 = factor(glev, levels = glev)))[, -1]
  eta <- b_draws(dr, X) %*% t(X); off <- age_sex(dr, eyes)
  100 * sapply(1:4, function(g) rowMeans(plogis(thr_draws(dr, 3)[, 1] - eta[, g] - off)))
}
logmar_change <- function(dr) { X <- group_x("month6", visits) - group_x("baseline", visits); with_diff(b_draws(dr, X) %*% t(X)) }
# change in expected logMAR on the chart, averaged over the eye effects, age and sex
lines_change <- function(dr, eyes) {
  dr  <- dr[seq(1, nrow(dr), by = settings$thin_lines), ]
  thr <- thr_draws(dr, length(va_lines) - 1); off <- age_sex(dr, eyes)
  expected <- function(v) {
    X <- group_x(v, visits)[, -1]; eta <- b_draws(dr, X) %*% t(X); m <- visit_months[[v]]
    sd_v <- sqrt(dr$sd_eye__Intercept^2 + m^2 * dr$sd_eye__months^2 + 2 * m * dr$cor_eye__Intercept__months * dr$sd_eye__Intercept * dr$sd_eye__months)
    sapply(1:2, function(k) {
      e <- tail(va_logmar, 1)                               # sum p_k x_k = x_K - sum_k P(Y <= k) (x_{k+1} - x_k)
      for (j in seq_len(ncol(thr))) {
        p <- 0
        for (z in z_nodes) p <- p + rowMeans(plogis(thr[, j] - eta[, k] - off - sd_v * z))
        e <- e - p / length(z_nodes) * (va_logmar[j + 1] - va_logmar[j])
      }
      e
    })
  }
  with_diff(expected("month6") - expected("baseline"))
}
# odds ratio of a better line at month 6 vs. baseline
lines_or <- function(dr) { X <- (group_x("month6", visits) - group_x("baseline", visits))[, -1]; exp(with_diff(-b_draws(dr, X) %*% t(X))) }
key_result <- function(name, fit, eyes) {
  fig <- sub("\\|.*", "", name); variant <- sub(".*\\|", "", name); dr <- draws_df(fit)
  x <- switch(fig,
    "4A" = dry_chain(dr, eyes, if (variant == "interval") ~ prev * step else ~ prev + step),
    "4B" = dry_direct(dr, eyes),
    "5A" = if (variant == "lines") lines_change(dr, eyes) else logmar_change(dr),
    "5B" = with_diff(gain_pct(dr, "month6", if ("b_age_c" %in% names(dr)) cov_x(eyes))))
  ch <- if (fig == "4A") 1 else n_chains(fit)
  bind_rows(lapply(seq_len(ncol(x)), function(j) post(x[, j], ch))) |>
    mutate(figure = fig, variant = variant, column = seq_len(ncol(x)), n_eyes = length(eyes), .before = 1)
}

sens_code   <- lapply(list(key_result, dry_chain, dry_direct, logmar_change, lines_change, lines_or, gain_pct), deparse)
sensitivity <- cached("sensitivity", list(lapply(specs, function(s) lapply(datasets(s), as.data.frame)), settings, sens_code), function() {
  compile_all(specs, function(s) compile_brm(s$f, datasets(s)[[1]], s$family, s$prior))
  tasks <- unlist(lapply(names(specs), function(nm) lapply(datasets(specs[[nm]]), function(x) c(specs[[nm]][c("f", "family", "prior", "init_r")], list(name = nm, data = x)))), recursive = FALSE)
  fits  <- par_lapply(tasks, function(t) do.call(function(...) fit_summary(
    fit_brm(t$f, t$data, t$family, t$prior, settings$iter_sensitivity, adapt_delta = 0.99, ...)), if (!is.null(t$init_r)) list(init_r = t$init_r) else list()),
    packages = c("brms", "dplyr"))
  fits <- lapply(split(fits, factor(sapply(tasks, `[[`, "name"), names(specs))), pool_fits)
  eyes <- lapply(specs, function(s) unique(datasets(s)[[1]]$eye))
  list(results = bind_rows(lapply(names(specs), function(nm) key_result(nm, fits[[nm]], eyes[[nm]]))),
       lines_or = { x <- lines_or(draws_df(fits[["5A|lines"]])); bind_rows(lapply(1:3, function(j) post(x[, j], n_chains(fits[["5A|lines"]])))) },
       diag = bind_rows(lapply(names(specs), function(nm) mutate(fits[[nm]]$diag, model = nm, n_eyes = length(eyes[[nm]]), .before = 1))))
})
check_diagnostics(sensitivity$diag, "table4_sensitivity")
main <- list("4A|main" = list(transitions$additive, unique(transition_dat$eye)), "4A|interval" = list(transitions$interaction, unique(transition_dat$eye)),
             "4B|main" = list(transitions$landmark, landmark_dat$eye), "5A|main" = list(bcva$main, unique(bcva_dat$eye)),
             "5A|modal" = list(bcva$modal, unique(bcva_dat$eye)), "5B|main" = list(bcva$gain, unique(gain_data(bcva_dat)$eye)))
sens <- bind_rows(sensitivity$results, lapply(names(main), function(nm) key_result(nm, main[[nm]][[1]], main[[nm]][[2]])))

# ---- variants of the response groups ----------------------------------------------------------------------------------------------
srf_known <- srf_dat[srf_dat$eye_id %in% known, ]
srf_one   <- srf_dat[!srf_dat$eye_id %in% drop_eye, ]
group_fits <- cached("srf_groups_sensitivity", list(srf_known, srf_one, deparse(fit_lcga)), function() {
  fixed <- y ~ v_m1 + v_m3 + v_m6 + age_c + male
  par_lapply(list(known = list(srf_known), group = list(srf_known, classmb = ~ age_c + male), grade = list(srf_known, fixed = fixed), oneeye = list(srf_one)), function(a) {
    set_seed(2026)
    m <- do.call(fit_lcga, c(list(k = 2, data = a[[1]], starts = 30), a[-1]))
    m[c("best", "V", "pprob", "loglik", "BIC", "conv", "ng")]
  }, packages = c("lcmm", "dplyr"))
})
all_eyes    <- sort(unique(srf_dat$eye_id))
main_group  <- setNames(srf_groups$membership$group, srf_groups$membership$eye_id)
group_sizes <- bind_rows(tibble(variant = "main", n_eyes = length(main_group), responders = sum(main_group == groups[1]), same = n_eyes),
  lapply(names(group_fits), function(v) { m <- group_fits[[v]]
    g <- if_else(m$pprob$class == responder_class(m, if (v == "oneeye") srf_one else srf_known), groups[1], groups[2])
    tibble(variant = v, n_eyes = length(g), responders = sum(g == groups[1]), same = sum(g == main_group[all_eyes[m$pprob$num]])) }))
lr_test <- function(v) { x <- 2 * (group_fits[[v]]$loglik - group_fits$known$loglik); df <- length(group_fits[[v]]$best) - length(group_fits$known$best)
  list(chisq = x, df = df, p = pchisq(x, df, lower.tail = FALSE)) }
tests <- list(group = lr_test("group"), grade = lr_test("grade"))
wald  <- function(v) { m <- group_fits[[v]]; i <- grep("^(age_c|male)", names(m$best)); se <- sqrt(diag(vcov_lcmm(m))[i])
  tibble(term = c("age, per decade", "men minus women"), estimate = unname(m$best[i]), se = se) }
# the group model gives the log odds of class 1 against class 2; here of being a non-responder
wald_group <- wald("group") |> mutate(estimate = if (responder_class(group_fits$group, srf_known) == 1) -estimate else estimate)
wald_grade <- wald("grade")

# ---- table ------------------------------------------------------------------------------------------------------------------------------
cols  <- paste0("c", 1:4)
cells <- function(x) as_tibble(as.list(setNames(x, cols[seq_along(x)])))
block <- function(label, labels) bind_cols(tibble(type = "block", characteristic = label), cells(labels))
# no "−0.00" after rounding
ci_text <- function(x, digits) gsub("−(0(\\.0+)?)(?![0-9.])", "\\1", sprintf("%s (%s to %s)", fmt_num(x$median, digits),
  fmt_num(x$lower, digits), fmt_num(x$upper, digits)), perl = TRUE)
rows  <- function(fig, labels, digits) bind_rows(lapply(names(labels), function(v) { x <- filter(sens, figure == fig, variant == v)
  bind_cols(tibble(type = "row", characteristic = labels[[v]], eyes = as.character(x$n_eyes[1])), cells(ci_text(x, digits))) }))
priors  <- c(main = "Main model", narrower = "Narrower priors", broader = "Broader priors")
g_label <- c(main = "Main model", group = "Age and sex as predictors of the group", grade = "Age and sex as predictors of the SRF grade", oneeye = "One eye per patient")
week1 <- paste("Week 1:", grades); resp <- c("Responders", "Non-responders", "Difference")
tab <- bind_rows(
  block("Fig. 3: response groups (number of eyes)", c("Responders", "Non-responders", "Same group as in Fig. 3")),
  lapply(names(g_label), function(v) with(filter(group_sizes, variant == v), tibble(type = "row", characteristic = g_label[[v]], eyes = as.character(n_eyes),
    c1 = as.character(responders), c2 = as.character(n_eyes - responders), c3 = if (v == "main") "—" else sprintf("%d of %d (%.0f%%)", same, n_eyes, 100 * same / n_eyes)))),
  block("Fig. 4A, C: dry macula at month 6, transition model (%)", week1),
  rows("4A", c(priors, agesex = "Adjusted for age and sex", oneeye = "One eye per patient", interval = "Effect of the previous grade differs by interval"), 0),
  block("Fig. 4B: dry macula at month 6, direct model (%)", week1),
  rows("4B", c(priors, agesex = "Adjusted for age and sex", oneeye = "One eye per patient"), 0),
  block("Fig. 5A: BCVA at month 6 vs. baseline (logMAR)", resp),
  rows("5A", c(priors, agesex = "Not adjusted for age and sex", oneeye = "One eye per patient", modal = "Each eye in its most likely group",
               lines = "BCVA as chart lines (ordinal model)"), 2),
  block("Fig. 5B: gain of at least one line at month 6 (% of eyes)", resp),
  rows("5B", c(priors, agesex = "Not adjusted for age and sex", oneeye = "One eye per patient", modal = "Each eye in its most likely group"), 0)) |>
  select(type, characteristic, eyes, all_of(cols))

test_text <- function(t) sprintf("χ² = %.1f, df = %d, p = %s", t$chisq, t$df, formatC(t$p, format = "fg", digits = if (t$p < 0.01) 1 else 2))
or_text   <- function(j) with(sensitivity$lines_or[j, ], sprintf("%.2f (95%% CrI, %.2f to %.2f)", median, lower, upper))
age_z     <- wald_grade$estimate[1] / wald_grade$se[1]
age_text  <- if (abs(age_z) < 1.96) "" else sprintf(" (%s SRF at older age)", if (age_z > 0) "more" else "less")
grade_n   <- function(x) sprintf("n = %d", x)
n_w1 <- tabulate(srf_wide$week1, 4); n_lm <- tabulate(landmark_dat$w1, 4)
save_table(tab, "table4_sensitivity",
  header = c(characteristic = "Model", eyes = "Eyes, n", setNames(rep("Result (95% CrI)", 4), cols)),
  widths = c(3.5, 0.6, 1.45, 1.45, 1.6, 1.4),
  title = paste("Table 4 | The results of the main figures hold under other priors and after adjustment for age and sex, but the",
                "gain in visual acuity of responders is smaller on the scale of the chart lines."),
  intro = paste("Each row changes one choice of the model shown in the figure. Results are posterior medians (95% CrI), and",
                "numbers of eyes for Fig. 3. Difference, responders minus non-responders; a negative change in logMAR is an",
                "improvement. All eyes were treated; there was no untreated control group."),
  notes = c(
    paste0("Narrower and broader priors, SD of every prior halved or doubled. Main normal priors of the effects, SD 2.5 ",
           sprintf("(Fig. 4, log-odds), 0.3 (Fig. 5A, logMAR) and 1.5 (Fig. 5B, log-odds). Age or sex is missing for %d of the %d ", nrow(eye_tab) - length(known), nrow(eye_tab)),
           sprintf("eyes. One eye per patient, right eye of the %d patients with both eyes included. No multiplicity correction was applied.", length(drop_eye))),
    paste0("Fig. 3: latent class growth analysis, maximum likelihood without priors. Two-sided likelihood-ratio tests of age ",
           "and sex: as predictors of the group, ", test_text(tests$group), "; as predictors of the SRF grade, ", test_text(tests$grade), age_text, "."),
    paste0(sprintf("Fig. 4: week-1 SRF grade 0, no SRF (n = %d eyes); +, trace (n = %d); ++, up to the amount at qualification (n = %d); ", n_w1[1], n_w1[2], n_w1[3]),
           sprintf("+++, more than that amount (n = %d). The direct model has n = %s eyes, those also graded at month 6.", n_w1[4], and_list(n_lm))),
    paste0(sprintf("Fig. 5: group of each eye drawn %d times from its posterior class probabilities, except for the most likely ", settings$n_imputations),
           "group. The Gaussian models also estimate change beyond logMAR 0, the ceiling of the chart (left-censoring); the ",
           "ordinal model gives the change in expected logMAR on the chart. Its odds ratio of a better line at month 6 vs. ",
           "baseline was ", or_text(1), " in responders and ", or_text(2), " in non-responders. One line, 0.1 logMAR."),
    abbr_note(c("BCVA", "CrI", "logMAR", "SRF"))))

column <- ifelse(sens$figure %in% c("4A", "4B"), week1[sens$column], resp[sens$column])
write_values("table4_sensitivity",
  with(group_sizes, bind_rows(values("Fig. 3", variant, "eyes", n_eyes), values("Fig. 3", variant, "responders", responders), values("Fig. 3", variant, "same group", same))),
  bind_rows(lapply(names(tests), function(v) bind_rows(
    values("legend", paste("likelihood-ratio test, age and sex predict the", v), c("chisq", "p"), unlist(tests[[v]][c("chisq", "p")]), "optimiser"),
    with(if (v == "group") wald_group else wald_grade, bind_rows(values("not shown", paste(v, term), "estimate", estimate, "optimiser"), values("not shown", paste(v, term), "SE", se, "optimiser")))))),
  with(distinct(sens, figure, variant, n_eyes), values(paste("Fig.", figure), variant, "eyes", n_eyes)),
  bind_rows(lapply(unique(sens$figure), function(f) values_post(paste("Fig.", f), paste(sens$variant, column, sep = ", ")[sens$figure == f], filter(sens, figure == f)))),
  values_post("legend", paste("odds ratio of a better line,", c(resp[1:2], "ratio")), sensitivity$lines_or))
