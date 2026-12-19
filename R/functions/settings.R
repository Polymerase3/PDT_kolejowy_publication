# settings.R — numbers that differ between the demo and the full analysis, and the names, labels and
# colours used by all scripts.

# ---- sampling ---------------------------------------------------------------------------------
# The demo lowers iterations, imputations, replicates and draws, and nothing else.
settings_by_mode <- list(
  full = list(
    warmup = 1000,             # per chain, all Bayesian models; always 4 chains
    iter_transitions = 3000,   # transition and landmark models
    iter_bcva = 5000,          # BCVA and gain models, imputed groups
    iter_bcva_modal = 3000,    # BCVA model, most likely group
    iter_next_visit = 5000,    # one model per measurement (Figure 7A), prediction models (Figure 7B, C)
    iter_lsfg = 5000,          # Figure 8
    iter_sensitivity = 5000,   # Table 4
    n_imputations = 20,        # draws of the response group of each eye
    n_boot_groups = 100,       # bootstrap of the number of SRF classes (Table 3)
    n_boot_eyes = 2000,        # bootstrap of the prediction metrics (Figure 7B, C)
    n_draws_chain = 2000,      # posterior draws for the products of transition matrices
    n_draws_groups = 4000,     # parameter draws for the intervals of Figure 3D
    n_draws_lines = 1000,      # grey lines of Figure 5A
    thin_lines = 20),          # every 20th draw in the ordinal model of the chart lines (Table 4)
  demo = list(
    warmup = 300, iter_transitions = 600, iter_bcva = 600, iter_bcva_modal = 600, iter_next_visit = 600,
    iter_lsfg = 600, iter_sensitivity = 600, n_imputations = 3, n_boot_groups = 8, n_boot_eyes = 200,
    n_draws_chain = 600, n_draws_groups = 1000, n_draws_lines = 200, thin_lines = 4))

# Parallel R processes. Every task sets its own seed, so the number does not change the results.
n_workers <- as.integer(Sys.getenv("N_WORKERS", "4"))

# ---- study ------------------------------------------------------------------------------------
visits       <- c("baseline", "week1", "month1", "month3", "month6")
followup     <- visits[-1]
visit_label  <- c(baseline = "Baseline", week1 = "Week 1", month1 = "Month 1", month3 = "Month 3", month6 = "Month 6")
visit_months <- c(baseline = 0, week1 = 7 / 30.44, month1 = 1, month3 = 3, month6 = 6)

grades <- c("0", "+", "++", "+++")       # SRF grade
glev   <- paste0("g", 0:3)               # the same as factor levels of a predictor
steps  <- c("w1_m1", "m1_m3", "m3_m6")   # intervals between the follow-up visits

groups      <- c("responder", "non-responder")
group_label <- c(responder = "Responders", `non-responder` = "Non-responders")

# measured variables; digits = decimals of median and quartiles in the tables
measurements <- tibble::tribble(
  ~var,          ~label,                             ~short,        ~digits, ~section,
  "logmar",      "BCVA (logMAR)",                    "BCVA",        2,       "BCVA",
  "cst",         "CST (µm)",                         "CST",         0,       "OCT",
  "cst_min",     "CST minimum (µm)",                 "CST min",     0,       "OCT",
  "wmv",         "Whole macula volume (mm³)",        "WMV",         2,       "OCT",
  "cct",         "Central choroidal thickness (µm)", "CCT",         0,       "OCT",
  "mv",          "MV, retinal flow (AU)",            "MV",          1,       "LSFG",
  "mt",          "MT, choroidal flow (AU)",          "MT",          1,       "LSFG",
  "mv_mt",       "MV − MT, inner retina (AU)",       "MV − MT",     1,       "LSFG",
  "mbr",         "MBR, macula (AU)",                 "MBR",         1,       "LSFG",
  "fluctuation", "Fluctuation",                      "Fluctuation", 1,       "LSFG",
  "skew",        "Skew",                             "Skew",        1,       "LSFG",
  "bos",         "BOS",                              "BOS",         1,       "LSFG",
  "bot",         "BOT",                              "BOT",         1,       "LSFG",
  "rr",          "RR (rising rate)",                 "RR",          1,       "LSFG",
  "fr",          "FR (falling rate)",                "FR",          1,       "LSFG",
  "fai",         "FAI",                              "FAI",         1,       "LSFG",
  "ati",         "ATI",                              "ATI",         1,       "LSFG",
  "ri",          "RI",                               "RI",          2,       "LSFG",
  "onh_mbr",     "ONH MBR (AU)",                     "ONH MBR",     1,       "LSFG")
section_label <- c(BCVA = "Visual acuity", OCT = "OCT", LSFG = "Blood flow (LSFG)")

abbreviations <- c(
  ATI = "acceleration time index", AU = "arbitrary units",
  AUC = "area under the receiver operating characteristic curve", BCVA = "best-corrected visual acuity",
  BIC = "Bayesian information criterion", BOS = "blowout score", BOT = "blowout time",
  CCT = "central choroidal thickness", CI = "confidence interval", CrI = "credible interval",
  CST = "central subfield thickness", FAI = "flow acceleration index", FR = "falling rate",
  logMAR = "logarithm of the minimum angle of resolution", LSFG = "laser speckle flowgraphy",
  MBR = "mean blur rate", MT = "MBR of the tissue area", MV = "MBR of the vessel area",
  OCT = "optical coherence tomography", ONH = "optic nerve head", OR = "odds ratio",
  PDT = "photodynamic therapy", `Q1–Q3` = "first and third quartile", RI = "resistivity index",
  RR = "rising rate", SRF = "subretinal fluid", WMV = "whole macula volume")
