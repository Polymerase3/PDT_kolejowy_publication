# 02_model_cst_groups.R — latent classes of central subfield thickness (CST) over the five visits.
#
# Finite mixture without a random effect of the eye: log(CST) ~ Normal(mean per class and visit, SD per
# visit shared by the classes); the visits of an eye are independent given its class and missing visits are
# skipped. EM algorithm, 1000 random starts per number of classes, 1 to 5 classes. Three classes are used:
# thin, medium and thick, in the order of the mean CST at baseline.
#
# Input : data/processed/pdt_long.rds
# Object: cst_groups, a list with
#           selection    fit statistics per number of classes
#           membership   class (thin, medium, thick) per eye
# Used by: Figure 3, Table 3 (loaded with source())

source("R/functions/setup.R", encoding = "UTF-8")
suppressMessages({
  library(tidyr)
  library(dplyr)
})
cst_names <- c("Thin", "Medium", "Thick")

# eyes with at least one CST and one SRF grade at follow-up (the eyes of 01_model_srf_groups.R)
cst_matrix <- function() {
  d <- readRDS(file.path(dir_data, "pdt_long.rds"))
  keep <- d |> summarise(ok = any(!is.na(srf_grade)) & any(!is.na(cst)), .by = eye_id) |> filter(ok) |> pull(eye_id) |> sort()
  m <- tapply(d$cst, list(d$eye_id, d$visit), function(x) x[1])
  log(m[keep, visits])
}

em_fit <- function(K, Y, starts) {
  n <- nrow(Y)
  run <- function(R) {
    ll_old <- -Inf
    for (it in 1:3000) {
      mu <- matrix(sapply(1:K, function(k) colSums(R[, k] * Y, na.rm = TRUE) / colSums(R[, k] * !is.na(Y))), ncol = K)
      s  <- sqrt(sapply(seq_len(ncol(Y)), function(v) {
        o <- !is.na(Y[, v])
        sum(R[o, , drop = FALSE] * outer(Y[o, v], mu[v, ], "-")^2) / sum(o)
      }))
      L <- matrix(log(colMeans(R)), n, K, byrow = TRUE)
      for (k in 1:K) L[, k] <- L[, k] + rowSums(dnorm(Y, rep(mu[, k], each = n), rep(s, each = n), log = TRUE), na.rm = TRUE)
      top <- apply(L, 1, max)
      ll  <- sum(top + log(rowSums(exp(L - top))))
      R   <- exp(L - top); R <- R / rowSums(R)
      if (abs(ll - ll_old) < 1e-9) break
      ll_old <- ll
    }
    list(ll = ll, R = R, converged = it < 3000)
  }
  if (K == 1) return(run(matrix(1, n, 1)))
  runs <- lapply(seq_len(starts), function(i) { R <- matrix(rexp(n * K), n, K); run(R / rowSums(R)) })
  runs[[which.max(sapply(runs, `[[`, "ll"))]]
}

cst_y      <- cst_matrix()
cst_groups <- cached("cst_groups", list(cst_y, deparse(em_fit)), function() {
  # 20 parts of 50 starts, each with its own seed; one class needs no starts
  parts <- bind_rows(tibble(K = 1, part = 1), expand.grid(K = 2:5, part = 1:20))
  runs  <- par_lapply(seq_len(nrow(parts)), function(i) { set_seed(2025 + parts$part[i]); em_fit(parts$K[i], cst_y, starts = 50) })
  fits  <- lapply(split(runs, parts$K), function(r) r[[which.max(sapply(r, `[[`, "ll"))]])
  selection <- bind_rows(lapply(1:5, function(K) {
    f <- fits[[K]]; class <- max.col(f$R, ties.method = "first"); n_par <- (K - 1) + 5 * K + 5
    tibble(K = K, loglik = f$ll, n_par = n_par, BIC = -2 * f$ll + n_par * log(nrow(cst_y)), converged = f$converged,
           entropy = if (K > 1) 1 + sum(f$R * log(pmax(f$R, 1e-300))) / (nrow(f$R) * log(K)) else NA,
           min_prob = if (K > 1) min(sapply(1:K, function(j) mean(f$R[class == j, j]))) else NA,
           sizes = paste(sort(tabulate(class, K), decreasing = TRUE), collapse = " / "))
  }))
  class <- max.col(fits[[3]]$R, ties.method = "first")
  base  <- tapply(exp(cst_y[, "baseline"]), factor(class, 1:3), mean, na.rm = TRUE)
  list(selection = selection, membership = tibble(eye_id = rownames(cst_y), group = cst_names[rank(base)[class]]))
})
