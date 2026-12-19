# 14_table2_baseline.R — Table 2: baseline characteristics of responders and non-responders (most likely group).
#   Median (Q1–Q3) per group; Mann–Whitney test; AUC, the probability that a responder has the higher value, with
#   DeLong 95% CI (pROC); Ansari–Bradley test of the spread; Benjamini–Hochberg q across the 19 measurements, per test.
#   Sex: Fisher's exact test.
#
# Models: 01_model_srf_groups.R
# Output: results/<mode>/table2_baseline.docx, table2_baseline_values.csv

source("R/01_model_srf_groups.R", encoding = "UTF-8")
source("R/functions/tables.R", encoding = "UTF-8")

d    <- readRDS(file.path(dir_data, "pdt_long.rds"))
base <- d |> filter(visit == "baseline") |> inner_join(srf_groups$membership, by = "eye_id") |>
  mutate(group = factor(group, levels = groups), responder = as.integer(group == "responder"))
n_eyes <- as.vector(table(base$group))

compare <- function(x, digits) {
  ok <- !is.na(x); g <- split(x[ok], base$group[ok])
  a  <- as.numeric(pROC::ci.auc(pROC::roc(base$responder[ok], x[ok], levels = c(0, 1), direction = "<", quiet = TRUE), method = "delong"))
  q  <- lapply(g, quantile, c(0.5, 0.25, 0.75), names = FALSE)
  txt <- sapply(q, function(z) { z <- fmt_num(z, digits); sprintf("%s (%s–%s)", z[1], z[2], z[3]) })
  tibble(n1 = length(g[[1]]), n2 = length(g[[2]]), cell1 = txt[[1]], cell2 = txt[[2]], auc = a[2], auc_lower = a[1], auc_upper = a[3],
         p = wilcox.test(g[[1]], g[[2]], exact = FALSE)$p.value, p_spread = ansari.test(g[[1]], g[[2]], exact = FALSE)$p.value,
         median1 = q[[1]][1], q1_1 = q[[1]][2], q3_1 = q[[1]][3], median2 = q[[2]][1], q1_2 = q[[2]][2], q3_2 = q[[2]][3])
}
uni <- bind_cols(measurements, bind_rows(Map(function(v, k) compare(base[[v]], k), measurements$var, measurements$digits))) |>
  mutate(q = p.adjust(p, "BH"), q_spread = p.adjust(p_spread, "BH"))
age   <- compare(base$age, 0)
sex   <- table(base$group, base$sex)                        # K female, M male
p_sex <- fisher.test(sex)$p.value

# ---- table -------------------------------------------------------------------------------------------------------
auc_text <- function(x) sprintf("%s (%s–%s)", fmt_num(x$auc, 2), fmt_num(x$auc_lower, 2), fmt_num(x$auc_upper, 2))
n_pat <- tapply(base$patient_id, base$group, n_distinct)
demo  <- tibble(type = "row",
  characteristic = c("Eyes (patients), n", sprintf("Age, years, n = %d / %d", age$n1, age$n2), sprintf("Female, n (%%), n = %d / %d", sum(sex[1, ]), sum(sex[2, ]))),
  responder = c(sprintf("%d (%d)", n_eyes[1], n_pat[[1]]), age$cell1, n_pct(sex[1, "K"], sum(sex[1, ]))),
  non_responder = c(sprintf("%d (%d)", n_eyes[2], n_pat[[2]]), age$cell2, n_pct(sex[2, "K"], sum(sex[2, ]))),
  auc = c("", auc_text(age), ""), p = c("", fmt_p(age$p), fmt_p(p_sex)), q = "", p_spread = "", q_spread = "")
rows <- uni |> transmute(type = "row", characteristic = sprintf("%s, n = %d / %d", label, n1, n2), responder = cell1, non_responder = cell2,
                         auc = auc_text(uni), p = fmt_p(p), q = fmt_p(q), p_spread = fmt_p(p_spread), q_spread = fmt_p(q_spread))
tab  <- bind_rows(tibble(type = "section", characteristic = "Demographics"), demo,
                  lapply(names(section_label), function(s) bind_rows(tibble(type = "section", characteristic = section_label[[s]]), rows[uni$section == s, ])))

save_table(tab, "table2_baseline",
  header = c(characteristic = "Characteristic", responder = sprintf("Responders (n = %d)", n_eyes[1]),
             non_responder = sprintf("Non-responders (n = %d)", n_eyes[2]), auc = "AUC (95% CI)", p = "p", q = "q", p_spread = "p spread", q_spread = "q spread"),
  widths = c(2.7, 1.6, 1.6, 1.3, rep(0.62, 4)), italic = c("p", "q", "p_spread", "q_spread"), margins = c(top = 0.5, side = 0.75),
  title = paste("Table 2 | No baseline measurement differs significantly between responders and non-responders to half-dose",
                "photodynamic therapy after correction for multiple testing."),
  intro = paste0(sprintf(paste("Baseline values of %d eyes of %d patients. Responders and non-responders are the two groups of the",
                               "course of SRF over the four follow-up visits (latent class growth analysis), each eye in its most",
                               "likely group."), nrow(base), n_distinct(base$patient_id)),
                 unclassified_note(n_distinct(d$eye_id) - nrow(base), "classified")),
  notes = c(
    paste0("Values are median (Q1–Q3) or n (%). n, number of eyes measured (responders / non-responders). Eyes are the ",
           sprintf("unit of analysis; %d patients contribute both eyes. Age and sex are those of the patient of each eye ", sum(table(base$patient_id) == 2)),
           sprintf("and are missing for %d and %d eyes.", sum(is.na(base$age)), sum(is.na(base$sex)))),
    paste0("AUC, probability that a responder has a higher value than a non-responder (0.5, no difference), with DeLong ",
           "95% CI. p, two-sided Mann–Whitney test (sex, two-sided Fisher's exact test). p spread, two-sided ",
           "Ansari–Bradley test of a difference in dispersion. q and q spread, p and p spread adjusted by the ",
           sprintf("Benjamini–Hochberg method, each across all %d measurements; demographics were not adjusted. ", nrow(uni)),
           "LogMAR 0 (decimal 1.0) is the ceiling of the chart."),
    abbr_note(c("AU", "ATI", "AUC", "BCVA", "BOS", "BOT", "CI", "CST", "FAI", "FR", "LSFG", "logMAR", "MBR", "MT", "MV", "OCT", "ONH", "Q1–Q3", "RI", "RR", "SRF"))))

stats <- function(x, label, cols) bind_rows(lapply(cols, function(s) values("table", label, s, x[[s]])))
cols  <- c("n1", "n2", "median1", "q1_1", "q3_1", "median2", "q1_2", "q3_2", "auc", "auc_lower", "auc_upper", "p")
write_values("table2_baseline",
  values("table", "all", c("responders", "non-responders", "patients, responders", "patients, non-responders"), c(n_eyes, n_pat)),
  stats(age, "age", cols),
  values("table", "sex", c("women, responders", "women, non-responders", "p"), c(sex[, "K"], p_sex)),
  stats(uni, uni$var, c(cols, "p_spread", "q", "q_spread")))
