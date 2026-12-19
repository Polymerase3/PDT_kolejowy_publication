# helpers.R — random numbers, parallel tasks, cached models, Bayesian fits, posterior summaries and
# the files with the numbers of each figure and table.

# ---- random numbers and parallel tasks ----------------------------------------------------------
set_seed <- function(seed) set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

# lapply() over separate R processes (also on Windows). `f` has to call set_seed() if it uses random
# numbers: then the result does not depend on the number of processes.
par_lapply <- function(x, f, packages = NULL, workers = n_workers) {
  future::plan(future::multisession, workers = min(length(x), workers))
  on.exit(future::plan(future::sequential))
  future.apply::future_lapply(x, f, future.seed = TRUE, future.packages = packages, future.scheduling = Inf)
}

# ---- cache ----------------------------------------------------------------------------------------
# The value of fun() is stored in results/<mode>/models/ and computed again only if `inputs` (data and
# settings), the code of fun or this file changed. Stored models contain the data: never publish them.
cached <- function(name, inputs, fun) {
  file <- file.path(dir_mod, paste0(name, ".rds"))
  key  <- rlang::hash(list(inputs, deparse(fun), readLines("R/functions/helpers.R", encoding = "UTF-8")))
  if (file.exists(file)) { x <- readRDS(file); if (identical(x$key, key)) return(x$value) }
  t0    <- Sys.time()
  value <- fun()
  saveRDS(list(key = key, value = value), file)
  message(sprintf("%s: %.1f min", name, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  value
}

# ---- Bayesian models (brms, rstan) -------------------------------------------------------------------
# A model is compiled once per formula and prior and then used for all its datasets. Scripts that fit
# models in several processes compile them first.
compile_brm <- function(formula, data, family, prior) {
  key  <- rlang::hash(list(as.character(brms::stancode(formula, data = data, family = family, prior = prior)), deparse(formula$formula)))
  file <- file.path(dir_mod, "compiled", paste0(key, ".rds"))
  if (!file.exists(file)) {
    dir.create(dirname(file), showWarnings = FALSE)
    empty <- brms::brm(formula, data = data, family = family, prior = prior, chains = 0, backend = "rstan", silent = 2, refresh = 0)
    tmp <- tempfile(tmpdir = dirname(file))
    saveRDS(empty, tmp)
    file.rename(tmp, file)
  }
  file
}
# the compiler needs up to 3 GB of memory per model, so only two models are compiled at the same time
compile_all <- function(x, f) par_lapply(x, f, packages = c("brms", "dplyr"), workers = min(n_workers, 2))
# 4 chains, seed 2026
fit_brm <- function(formula, data, family, prior, iter, adapt_delta, ...) {
  model <- readRDS(compile_brm(formula, data, family, prior))
  update(model, newdata = data, recompile = FALSE, chains = 4, iter = iter, warmup = settings$warmup, thin = 1, cores = 1,
         seed = 2026, control = list(adapt_delta = adapt_delta), silent = 2, refresh = 0, ...)
}

# parameter draws (iteration x chain x parameter) and convergence of a fit
fit_summary <- function(fit) {
  draws <- posterior::as_draws_array(fit, variable = "^(b_|bsp_|sd_|cor_|sigma|nu)", regex = TRUE)
  s  <- posterior::summarise_draws(draws, "rhat", "ess_bulk", "ess_tail")
  np <- brms::nuts_params(fit)
  list(draws = draws,
       diag = tibble::tibble(n_obs = nrow(fit$data), n_eyes = length(unique(fit$data$eye)),
                             max_rhat = max(s$rhat, na.rm = TRUE), min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
                             min_ess_tail = min(s$ess_tail, na.rm = TRUE),
                             divergences = sum(np$Value[np$Parameter == "divergent__"])))
}
# fits of the same model to the imputed datasets: draws pooled, worst diagnostics over the datasets
pool_fits <- function(fits) {
  dg <- dplyr::bind_rows(lapply(fits, `[[`, "diag"))
  list(draws = do.call(posterior::bind_draws, c(lapply(fits, `[[`, "draws"), along = "chain")),
       diag = tibble::tibble(n_obs = dg$n_obs[1], n_eyes = dg$n_eyes[1], max_rhat = max(dg$max_rhat),
                             min_ess_bulk = min(dg$min_ess_bulk), min_ess_tail = min(dg$min_ess_tail),
                             divergences = sum(dg$divergences)))
}
# the criteria every model of the full analysis has to meet; the demo has too few iterations for them
check_diagnostics <- function(diag, name) {
  diag <- dplyr::mutate(diag, pass = max_rhat < 1.01 & min_ess_bulk > 400 & min_ess_tail > 400 & divergences == 0)
  readr::write_csv(diag, file.path(dir_res, paste0(name, "_diagnostics.csv")))
  if (mode == "full" && !all(diag$pass))
    warning(sprintf("%s: %d of %d models do not meet the convergence criteria, see %s_diagnostics.csv",
                    name, sum(!diag$pass), nrow(diag), name), call. = FALSE)
  invisible(diag)
}
# PSIS-LOO; up to 5 observations with Pareto k > 0.7 are refitted without them
loo_fit <- function(fit) {
  set_seed(2026)
  l <- suppressWarnings(brms::loo(fit))
  n_bad <- sum(l$diagnostics$pareto_k > 0.7)
  if (n_bad > 0 && n_bad <= 5) l <- suppressWarnings(suppressMessages(brms::loo(fit, reloo = TRUE)))
  l$pointwise[, c("elpd_loo", "mcse_elpd_loo")]
}
# difference of two models on the same observations, its standard error, and the Monte Carlo errors of both
elpd_diff <- function(a, b) {
  x <- a[, 1] - b[, 1]; mc <- sqrt(a[, 2]^2 + b[, 2]^2); n <- length(x); se <- sqrt(n * var(x))
  c(diff = sum(x), se = se, mcse_diff = sqrt(sum(mc^2)), mcse_se = sqrt(sum(((x - mean(x)) * n / ((n - 1) * se) * mc)^2)))
}

# draws of coefficients for the columns of a design matrix (chains one after the other)
draws_df <- function(fit) posterior::as_draws_df(fit$draws)
n_chains <- function(fit) posterior::nchains(fit$draws)
b_draws  <- function(dr, X) {
  nm <- gsub("-", "M", sub("(Intercept)", "Intercept", colnames(X), fixed = TRUE), fixed = TRUE)
  as.matrix(as.data.frame(dr)[, paste0("b_", nm), drop = FALSE])
}
thr_draws <- function(dr, k) as.matrix(as.data.frame(dr)[, sprintf("b_Intercept[%d]", seq_len(k)), drop = FALSE])
# a normal random effect is averaged over 20 equally weighted normal quantiles
z_nodes <- qnorm((seq_len(20) - 0.5) / 20)

# posterior median and 95% CrI with their Monte Carlo standard errors; x: chains one after the other
post <- function(x, chains = 1) {
  x  <- unname(x)
  q  <- quantile(x, c(0.5, 0.025, 0.975), names = FALSE)
  se <- if (diff(range(x)) < 1e-12) rep(0, 3) else
    unname(posterior::mcse_quantile(matrix(x, ncol = chains), c(0.5, 0.025, 0.975)))
  tibble::tibble(median = q[1], lower = q[2], upper = q[3], se_median = se[1], se_lower = se[2], se_upper = se[3])
}

# ---- files with the numbers ----------------------------------------------------------------------------
# One row per number: panel ("not shown" = reported only here), label, statistic, value and how exactly it
# can be reproduced on another system (tools/compare_results.R):
#   exact        counts and closed formulas
#   optimiser    models fitted by an iterative algorithm that stops at a tolerance
#   monte_carlo  posterior or simulated quantities; mcse = Monte Carlo standard error
values <- function(panel, label, statistic, value, type = "exact", mcse = NA_real_)
  tibble::tibble(panel = panel, label = as.character(label), statistic = statistic, value = as.numeric(value), type = type,
                 mcse = as.numeric(mcse))
# rows of post(): x has the columns median, lower, upper and se_*
values_post <- function(panel, label, x, prefix = "") dplyr::bind_rows(lapply(c("median", "lower", "upper"), function(s)
  values(panel, label, paste0(prefix, s), x[[s]], "monte_carlo", x[[paste0("se_", s)]])))
write_values <- function(item, ...) {
  v <- dplyr::bind_rows(...)
  stopifnot(!anyDuplicated(v[c("panel", "label", "statistic")]))
  v$value <- signif(v$value, 10)
  v$mcse  <- signif(v$mcse, 4)
  readr::write_csv(v, file.path(dir_res, paste0(item, "_values.csv")))
  message("wrote ", item)
}

# ---- text ------------------------------------------------------------------------------------------------
fmt_num  <- function(x, digits) sub("^-", "−", formatC(x, format = "f", digits = digits))
fmt_p    <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", ifelse(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p))))
n_pct    <- function(k, n) sprintf("%d (%.0f)", k, 100 * k / n)
plural   <- function(n, word) paste(n, if (n == 1) word else paste0(word, "s"))
and_list <- function(x) sub(", ([^,]*)$", " and \\1", paste(x, collapse = ", "))
abbr_note <- function(used) paste0(paste(used, abbreviations[used], sep = ", ", collapse = "; "), ".")
grade_note <- paste0("SRF grades are relative to the amount at qualification: 0, no SRF; +, trace; ++, up to that amount; ",
                     "+++, more than that amount. ")
