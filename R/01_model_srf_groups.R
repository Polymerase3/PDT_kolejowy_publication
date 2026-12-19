# 01_model_srf_groups.R — responders and non-responders: latent classes of the SRF course after PDT.
#
# Latent class growth analysis (lcmm, maximum likelihood): SRF grade (0 < + < ++ < +++) at week 1 and
# months 1, 3 and 6, threshold link, visit as categories with class-specific effects, and no random effect
# of the eye, so that the classes carry the differences between eyes. 1 to 5 classes, 30 random starts.
# Two classes are used; responders are the class that is more often dry at month 6.
# Check: the same model with a random intercept per eye (1 to 3 classes).
#
# Input : data/processed/pdt_long.rds
# Object: srf_groups, a list with
#           selection    fit statistics per number of classes
#           membership   group and group probabilities per eye
#           fit2         estimates and covariance of the two-class model (Figure 3D)
#           intercept    fit statistics of the models with a random intercept
# Used by: Figures 1, 3, 5 and 8, Tables 2, 3 and 4 (loaded with source())

source("R/functions/setup.R", encoding = "UTF-8")
suppressMessages({
  library(tidyr)
  library(dplyr)
})

# lcmm needs a numeric subject; week 1 is the reference visit
srf_data <- function() {
  d <- readRDS(file.path(dir_data, "pdt_long.rds")) |>
    filter(visit %in% followup, !is.na(srf_grade)) |>
    transmute(eye_id, visit = factor(as.character(visit), levels = followup), y = as.integer(srf_grade) - 1L,
              age_c = (age - mean(age, na.rm = TRUE)) / 10, male = as.integer(sex == "M"))
  eyes <- sort(unique(d$eye_id))
  d |>
    mutate(num = match(eye_id, eyes), v_m1 = as.integer(visit == "month1"), v_m3 = as.integer(visit == "month3"),
           v_m6 = as.integer(visit == "month6")) |>
    arrange(num, visit) |>
    as.data.frame()
}

# lcmm reads its data by name from the global environment.
# random: ~ -1 (no random effect) or ~ 1; fixed: additional predictors of the grade; classmb: predictors of the class
fit_lcga <- function(k, data, starts, random = ~ -1, fixed = y ~ v_m1 + v_m3 + v_m6, classmb = ~ 1) {
  assign("lcga_data", data, envir = globalenv())
  suppressMessages(library(lcmm))
  m1 <- eval(bquote(lcmm(.(fixed), random = .(random), subject = "num", link = "thresholds", data = lcga_data, verbose = FALSE)))
  if (k == 1) return(m1)
  eval(bquote(gridsearch(rep = .(starts), maxiter = 15, minit = m1,
    lcmm(.(fixed), mixture = ~ v_m1 + v_m3 + v_m6, classmb = .(classmb), random = .(random), subject = "num",
         link = "thresholds", ng = .(k), data = lcga_data, verbose = FALSE))))
}
# class that is more often dry at month 6 (weighted by the class probabilities)
responder_class <- function(m, data) {
  x <- data[data$visit == "month6", ]
  which.max(sapply(seq_len(m$ng), function(k) {
    w <- m$pprob[[paste0("prob", k)]][match(x$num, m$pprob$num)]
    sum(w * (x$y == 0)) / sum(w)
  }))
}
# covariance matrix of the estimates; lcmm stores its upper triangle
vcov_lcmm <- function(m) {
  V <- matrix(0, length(m$best), length(m$best))
  V[upper.tri(V, diag = TRUE)] <- m$V
  V[lower.tri(V)] <- t(V)[lower.tri(V)]
  V
}
entropy       <- function(P) if (ncol(P) > 1) 1 + sum(P * log(pmax(P, 1e-300))) / (nrow(P) * log(ncol(P))) else NA
min_mean_prob <- function(P, class) if (ncol(P) > 1) min(sapply(seq_len(ncol(P)), function(j) mean(P[class == j, j]))) else NA
class_sizes   <- function(class, k) paste(sort(tabulate(class, k), decreasing = TRUE), collapse = " / ")
lcga_stats <- function(m) {
  P <- as.matrix(m$pprob[, -(1:2), drop = FALSE])
  tibble(K = m$ng, loglik = m$loglik, n_par = length(m$best), BIC = m$BIC, conv = m$conv, entropy = entropy(P),
         min_prob = min_mean_prob(P, m$pprob$class), sizes = class_sizes(m$pprob$class, m$ng))
}

srf_dat    <- srf_data()
srf_groups <- cached("srf_groups", list(srf_dat, deparse(fit_lcga)), function() {
  tasks <- c(lapply(1:5, function(k) list(k = k, random = ~ -1)), lapply(1:3, function(k) list(k = k, random = ~ 1)))
  fits  <- par_lapply(rev(tasks), function(t) {        # the longest fits first
    set_seed(2026)
    fit_lcga(t$k, srf_dat, starts = 30, random = t$random)
  }) |> rev()
  m    <- fits[[2]]
  pp   <- m$pprob[order(m$pprob$num), ]
  resp <- responder_class(m, srf_dat)
  list(selection  = bind_rows(lapply(fits[1:5], lcga_stats)),
       intercept  = bind_rows(lapply(fits[6:8], lcga_stats)),
       membership = tibble(eye_id = sort(unique(srf_dat$eye_id))[pp$num], group = if_else(pp$class == resp, groups[1], groups[2]),
                           prob_responder = pp[[paste0("prob", resp)]], prob_non_responder = pp[[paste0("prob", 3 - resp)]]),
       fit2       = list(best = m$best, V = m$V, n_class = m$N[1:2], resp = resp, loglik = m$loglik, BIC = m$BIC, conv = m$conv,
                         n_par = length(m$best)))
})
stopifnot(srf_groups$fit2$conv == 1)
