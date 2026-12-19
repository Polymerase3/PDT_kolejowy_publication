# 13_table1_visits.R — Table 1: demographics and all measurements at the five visits, with a test of change over the visits.
#   Continuous variables: median (Q1–Q3); linear mixed model of the ranks, rank ~ visit + (1 | eye), F-test with
#     Kenward–Roger degrees of freedom (lme4, lmerTest, pbkrtest)
#   SRF present / SRF grade: n (%); logistic (lme4) / cumulative-logit (ordinal) mixed model ~ visit + (1 | eye), four
#     follow-up visits, likelihood-ratio test
#   q: p adjusted across all variables (Benjamini–Hochberg). Marginal R2 (Nakagawa & Schielzeth): share of the variance
#     explained by visit, for SRF on the latent logit scale
#
# Input : data/processed/pdt_long.rds
# Output: results/<mode>/table1_visits.docx, table1_visits_values.csv

source("R/functions/setup.R", encoding = "UTF-8")
source("R/functions/tables.R", encoding = "UTF-8")
suppressMessages({
  library(tidyr)
  library(dplyr)
})

d    <- readRDS(file.path(dir_data, "pdt_long.rds")) |> mutate(eye_id = factor(eye_id))
eyes <- filter(d, visit == "baseline")
pat  <- distinct(d, patient_id, sex, age)
stopifnot(nrow(pat) == n_distinct(d$patient_id))            # one age and sex per patient
fu   <- d |> filter(visit != "baseline") |> mutate(visit = droplevels(visit))

# ---- tests ---------------------------------------------------------------------------------------------------
r2_marginal <- function(eta, var_eye, var_res) var(eta) / (var(eta) + var_eye + var_res)
rank_test <- function(v) {
  dv  <- d |> filter(!is.na(.data[[v]])) |> mutate(r = rank(.data[[v]]))
  fit <- lmerTest::lmer(r ~ visit + (1 | eye_id), data = dv)
  a   <- anova(fit, ddf = "Kenward-Roger")
  tibble(var = v, statistic = a$`F value`, df1 = a$NumDF, df2 = a$DenDF, p = a$`Pr(>F)`,
         r2 = r2_marginal(as.vector(model.matrix(fit) %*% lme4::fixef(fit)), as.data.frame(lme4::VarCorr(fit))$vcov[1], sigma(fit)^2))
}
srf_any_test <- function() {
  ds <- filter(fu, !is.na(srf_any))
  m1 <- lme4::glmer(srf_any ~ visit + (1 | eye_id), data = ds, family = binomial)
  m0 <- lme4::glmer(srf_any ~ 1 + (1 | eye_id), data = ds, family = binomial)
  lr <- anova(m0, m1)
  tibble(var = "srf_any", statistic = lr$Chisq[2], df1 = lr$Df[2], df2 = NA, p = lr$`Pr(>Chisq)`[2],
         r2 = r2_marginal(as.vector(model.matrix(m1) %*% lme4::fixef(m1)), as.data.frame(lme4::VarCorr(m1))$vcov[1], pi^2 / 3))
}
srf_grade_test <- function() {
  ds <- filter(fu, !is.na(srf_grade))
  m1 <- ordinal::clmm(srf_grade ~ visit + (1 | eye_id), data = ds, link = "logit")
  m0 <- ordinal::clmm(srf_grade ~ 1 + (1 | eye_id), data = ds, link = "logit")
  lr <- 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m0)))
  df <- attr(logLik(m1), "df") - attr(logLik(m0), "df")
  X  <- model.matrix(~ visit, data = ds)[, -1]
  tibble(var = "srf_grade", statistic = lr, df1 = df, df2 = NA, p = pchisq(lr, df, lower.tail = FALSE),
         r2 = r2_marginal(as.vector(X %*% m1$beta[colnames(X)]), m1$ST$eye_id[1, 1]^2, pi^2 / 3))
}
tests <- bind_rows(lapply(measurements$var, rank_test), srf_any_test(), srf_grade_test()) |> mutate(q = p.adjust(p, "BH"))

# ---- rows ----------------------------------------------------------------------------------------------------------
quart  <- function(x) quantile(x, c(0.5, 0.25, 0.75), names = FALSE, na.rm = TRUE)
med_q  <- function(x, digits) { q <- fmt_num(quart(x), digits); sprintf("%s (%s–%s)", q[1], q[2], q[3]) }
n_each <- function(n) paste("n =", paste(n, collapse = ", "))
n_at   <- function(v) tapply(!is.na(d[[v]]), d$visit, sum)
row_of <- function(label, cells = NULL, test = NULL, type = "row") {
  t <- if (!is.null(test)) filter(tests, var == test)
  out <- as_tibble(setNames(as.list(rep("", 5)), visits))
  if (!is.null(cells)) out[names(cells)] <- as.list(unname(cells))
  bind_cols(tibble(type = type, characteristic = label), out,
            if (is.null(t)) tibble(p = "", q = "", r2 = "") else
              tibble(p = fmt_p(t$p), q = fmt_p(t$q), r2 = if (t$r2 < 0.005) "<0.01" else sprintf("%.2f", t$r2)))
}
cont_rows <- function(s) bind_rows(row_of(section_label[[s]], type = "section"), lapply(which(measurements$section == s), function(i) {
  v <- measurements$var[i]
  row_of(sprintf("%s, %s", measurements$label[i], n_each(n_at(v))), tapply(d[[v]], d$visit, med_q, digits = measurements$digits[i]), v)
}))
n_any <- n_at("srf_any"); n_grade <- n_at("srf_grade")[followup]
k_any <- tapply(d$srf_any == 1, d$visit, sum, na.rm = TRUE)
k_grade <- sapply(grades, function(g) tapply(d$srf_grade == g, d$visit, sum, na.rm = TRUE)[followup])
tab <- bind_rows(
  row_of("Demographics", type = "section"),
  row_of("Eyes (patients), n", c(baseline = sprintf("%d (%d)", nrow(eyes), nrow(pat)))),
  row_of(sprintf("Age (years), n = %d patients", sum(!is.na(pat$age))), c(baseline = med_q(pat$age, 0))),
  row_of(sprintf("Male sex, n (%%), n = %d patients", sum(!is.na(pat$sex))), c(baseline = n_pct(sum(pat$sex == "M", na.rm = TRUE), sum(!is.na(pat$sex))))),
  row_of("Right eye, n (%)", c(baseline = n_pct(sum(eyes$eye == "OP"), nrow(eyes)))),
  cont_rows("BCVA"), cont_rows("OCT"),
  row_of("Subretinal fluid", type = "section"),
  row_of(sprintf("SRF present, n (%%), %s", n_each(n_any)), setNames(n_pct(k_any, n_any), visits), "srf_any"),
  row_of(sprintf("SRF grade, n (%%), %s", n_each(n_grade)), test = "srf_grade"),
  lapply(grades, function(g) row_of(if (g == "0") "0 (dry)" else g, c(baseline = "—", setNames(n_pct(k_grade[, g], n_grade), followup)), type = "level")),
  cont_rows("LSFG"))

n_both <- sum(table(as.character(eyes$patient_id)) == 2)
save_table(tab, "table1_visits",
  header = c(characteristic = "Characteristic", visit_label, p = "p", q = "q", r2 = "Marginal R²"),
  widths = c(2.75, rep(1.08, 5), 0.55, 0.55, 0.85), italic = c("p", "q"),
  title = paste("Table 1 | Subretinal fluid, retinal and choroidal thickness, and ocular blood flow decrease after",
                "half-dose photodynamic therapy, while median visual acuity stays the same."),
  intro = sprintf(paste("Demographics and measurements of %d eyes of %d patients at baseline and at four visits after",
                        "treatment. All eyes were treated; there was no untreated control group."), nrow(eyes), nrow(pat)),
  notes = c(
    paste0("Values are median (Q1–Q3) or n (%) of the eyes measured. n, number of eyes measured at baseline, week 1 ",
           "and months 1, 3 and 6, in this order (SRF grade, from week 1). Eyes are the unit of analysis, and the ",
           sprintf("visits are repeated measurements of the same eyes; %d patients contribute both eyes. Age and sex ", n_both),
           sprintf("are per patient and are missing for %d and %d patients.", sum(is.na(pat$age)), sum(is.na(pat$sex)))),
    paste0("p, overall test of visit, without a direction. Continuous variables: F-test (Kenward–Roger) in a linear ",
           "mixed model of the ranks, all five visits. SRF present and SRF grade: likelihood-ratio test in a logistic ",
           "and a cumulative-logit mixed model, four follow-up visits. All models have a random intercept per eye. ",
           sprintf("q, p adjusted by the Benjamini–Hochberg method across all %d variables. Marginal R² (effect size), ", nrow(tests)),
           "share of the variance explained by visit, on the ranks or, for SRF, on the latent logit scale."),
    paste0("SRF was present in all eyes at baseline (inclusion criterion) but was not graded (—). ", grade_note,
           "LogMAR 0 (decimal 1.0) is the ceiling of the chart."),
    abbr_note(c("AU", "ATI", "BCVA", "BOS", "BOT", "CST", "FAI", "FR", "LSFG", "logMAR", "MBR", "MT", "MV", "OCT", "ONH", "Q1–Q3", "RI", "RR", "SRF"))))

iterative <- tests$var %in% c("srf_any", "srf_grade")
write_values("table1_visits",
  values("demographics", "all", c("eyes", "patients", "patients with both eyes", "age, n", "sex, n", "men", "right eyes"),
         c(nrow(eyes), nrow(pat), n_both, sum(!is.na(pat$age)), sum(!is.na(pat$sex)), sum(pat$sex == "M", na.rm = TRUE), sum(eyes$eye == "OP"))),
  values("demographics", "age", c("median", "Q1", "Q3"), quart(pat$age)),
  bind_rows(lapply(measurements$var, function(v) bind_rows(lapply(visits, function(x) { y <- d[[v]][d$visit == x]
    values("measurements", paste(v, x, sep = ", "), c("n", "median", "Q1", "Q3"), c(sum(!is.na(y)), quart(y))) })))),
  values("SRF", visits, "n", n_any), values("SRF", visits, "SRF present", k_any),
  values("SRF", paste("grade", rep(grades, each = 4), rep(followup, 4), sep = ", "), "eyes", as.vector(k_grade)),
  bind_rows(lapply(c("statistic", "df1", "df2", "p", "q", "r2"), function(s)
    values("tests", tests$var, s, tests[[s]], if_else(iterative | s %in% c("df2", "p", "q", "r2", "statistic"), "optimiser", "exact")))) |> filter(!is.na(value)))
