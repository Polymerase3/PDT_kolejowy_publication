# 15_table3_class_selection.R — Table 3: how many latent classes? SRF course (1 to 5 classes) and CST (1 to 5 classes).
#   Bootstrap of the SRF model: eyes resampled with replacement, 1 to 3 classes fitted (10 random starts), number of
#   classes selected by BIC; the original eyes classified with the two-class model of each resample and compared with
#   the groups used in the article (adjusted Rand index).
# Not in the table: models with a random intercept of the eye, see the values file.
#
# Models: 01_model_srf_groups.R, 02_model_cst_groups.R
# Output: results/<mode>/table3_class_selection.docx, table3_class_selection_values.csv

source("R/01_model_srf_groups.R", encoding = "UTF-8")
source("R/02_model_cst_groups.R", encoding = "UTF-8")
source("R/functions/tables.R", encoding = "UTF-8")

n_eyes <- nrow(srf_groups$membership)
n_boot <- settings$n_boot_groups
boot   <- cached("srf_groups_bootstrap", list(srf_dat, n_boot, deparse(fit_lcga)), function()
  par_lapply(seq_len(n_boot), function(b) {
    set_seed(1000 + b)
    draw <- sample(max(srf_dat$num), replace = TRUE)
    bdat <- bind_rows(lapply(seq_along(draw), function(i) mutate(srf_dat[srf_dat$num == draw[i], ], num = i))) |> as.data.frame()
    fits <- lapply(1:3, fit_lcga, data = bdat, starts = 10)
    # a model that did not converge has no classes
    class2 <- if (fits[[2]]$conv == 1) { p <- lcmm::predictClass(fits[[2]], newdata = srf_dat, subject = "num"); p$class[order(p$num)] }
    list(stats = tibble(b = b, K = 1:3, BIC = sapply(fits, `[[`, "BIC"), conv = sapply(fits, `[[`, "conv")), class2 = class2)
  }, packages = c("lcmm", "dplyr")))
boot_stats <- bind_rows(lapply(boot, `[[`, "stats"))
selected   <- boot_stats |> filter(conv == 1) |> slice_min(BIC, n = 1, by = b)
n_selected <- tabulate(selected$K, 3)
rand <- unlist(lapply(boot, function(x) if (!is.null(x$class2)) mclust::adjustedRandIndex(x$class2, srf_groups$membership$group)))
rand <- quantile(rand, c(0.5, 0.25, 0.75), names = FALSE)

# ---- table -----------------------------------------------------------------------------------------------------
class_rows <- function(s, label, limit, bootstrap) bind_rows(
  tibble(type = "section", characteristic = label),
  s |> transmute(type = "row", characteristic = paste0(K, if_else(K == 1, " class", " classes"), if_else(limit, "†", "")),
                 loglik = fmt_num(loglik, 1), n_par = as.character(n_par), bic = fmt_num(BIC, 1),
                 entropy = if_else(K == 1, "", fmt_num(entropy, 2)), min_prob = if_else(K == 1, "", fmt_num(min_prob, 2)), sizes, boot = bootstrap))
tab <- bind_rows(
  class_rows(srf_groups$selection, "SRF grade, latent class growth analysis", srf_groups$selection$conv != 1, c(n_selected, "—", "—")),
  class_rows(cst_groups$selection, "CST, finite mixture model", !cst_groups$selection$converged, ""))
used  <- c(3, 10)                                          # the groups of Figure 3: 2 classes of SRF, 3 of CST
limit <- c(srf_groups$selection$conv != 1, !cst_groups$selection$converged)
# CST models with a lower BIC than the three classes used, and the size of their smallest class
lower <- filter(cst_groups$selection, BIC < BIC[K == 3]) |> mutate(smallest = as.integer(sub(".* / ", "", sizes)))
save_table(tab, "table3_class_selection", bold_rows = used,
  header = c(characteristic = "Model", loglik = "Log-likelihood", n_par = "Parameters", bic = "BIC", entropy = "Entropy",
             min_prob = "Lowest mean posterior probability", sizes = "Eyes per class", boot = sprintf("Selected in bootstrap, n of %d", n_boot)),
  widths = c(2.2, 1.05, 0.95, 0.85, 0.8, 1.35, 1.7, 1.2),
  title = paste("Table 3 | The Bayesian information criterion supports two classes of the course of subretinal fluid, and three",
                "classes were used for central subfield thickness."),
  intro = paste(sprintf("Latent class models fitted by maximum likelihood to n = %d eyes: SRF grades at the four follow-up visits, or", n_eyes),
                "log CST at all five visits. Bold, number of classes used in the article: responders and non-responders (SRF),",
                "and thin, medium and thick (CST)."),
  notes = c(
    paste0("A lower BIC is better; it can be compared within SRF and within CST, but not between them. Entropy, ",
           "separation of the classes (1, perfect). Lowest mean posterior probability, mean probability of the assigned ",
           "class in the least certain class. Eyes per class, each eye in its most likely class, from the largest to the smallest class.",
           unclassified_note(n_distinct(readRDS(file.path(dir_data, "pdt_long.rds"))$eye_id) - n_eyes, "included")),
    paste0(sprintf("Selected in bootstrap, number of %d resamples of the eyes in which the model with 1, 2 or 3 classes had the ", n_boot),
           sprintf("lowest BIC; 4 and 5 classes were not fitted (—). %d of the %d bootstrap fits did not converge. ", sum(boot_stats$conv != 1), nrow(boot_stats)),
           "Agreement of the two groups in the resamples with the original groups: median adjusted Rand index, ",
           sprintf("%.2f (interquartile range, %.2f–%.2f; 1, identical; 0, chance).", rand[1], rand[2], rand[3])),
    if (nrow(lower)) paste(sprintf("CST: the BIC was lower with %d classes than with 3, but the smallest class had only %d %s.", lower$K, lower$smallest,
                                   if_else(lower$smallest == 1, "eye", "eyes")), collapse = " "),
    if (any(limit)) "†, the model reached the iteration limit before it converged.",
    abbr_note(c("BIC", "CST", "SRF"))))

stats <- function(panel, label, s) bind_rows(lapply(c("loglik", "n_par", "BIC", "entropy", "min_prob"), function(k)
  values(panel, paste0(label, ", K = ", s$K), k, s[[k]], if (k == "n_par") "exact" else "optimiser"))) |> filter(!is.na(value))
write_values("table3_class_selection",
  stats("table", "SRF", srf_groups$selection), stats("table", "CST", cst_groups$selection),
  stats("not shown", "SRF, random intercept", srf_groups$intercept),
  values("table", paste("selected in bootstrap, K =", 1:3), "resamples", n_selected),
  values("legend", "bootstrap fits not converged", "fits", sum(boot_stats$conv != 1)),
  values("legend", "adjusted Rand index", c("median", "Q1", "Q3"), rand, "optimiser"))
