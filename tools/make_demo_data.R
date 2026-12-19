# make_demo_data.R — writes data/demo/demo_input.xlsx, invented data in the format of the real input.
#
# Every number below was typed by hand: typical values of optical coherence tomography and laser speckle
# flowgraphy from the literature, and an invented course after treatment. The script does not read the
# data of the study, and nothing in it was computed from them. All names and IDs are invented.
# Every continuous value has three decimals and never ends in 0. The values of the study have at most two, so no
# invented value can equal one of them. Codes (sex, eye, SRF grade) and chart lines are the same by necessity.
#
# Usage: Rscript tools/make_demo_data.R

suppressMessages({
  library(dplyr)
  library(writexl)
})
set.seed(21, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

at_least <- function(limit, x) { x[x < limit] <- limit; x }
at_most  <- function(limit, x) { x[x > limit] <- limit; x }

n_patients <- 76
both_eyes  <- 5                         # patients with both eyes
no_srf     <- 2                         # eyes without SRF at baseline: excluded by script 00
visits     <- 5                         # baseline, week 1, months 1, 3 and 6

eyes <- bind_rows(
  tibble(patient = seq_len(n_patients), eye = sample(c("OP", "OL"), n_patients, replace = TRUE)),
  tibble(patient = sample(n_patients, both_eyes), eye = NA)) |>
  mutate(eye = if_else(is.na(eye), if_else(eye[match(patient, patient)] == "OP", "OL", "OP"), eye)) |>
  arrange(patient, desc(eye))
n   <- nrow(eyes)
sex <- sample(c("M", "K"), n_patients, replace = TRUE, prob = c(0.7, 0.3))
age <- at_most(75, at_least(28, rnorm(n_patients, 48, 9)))
sex[c(11, 40)] <- NA; age[c(11, 40, 63)] <- NA      # unknown demographics

# three decimals, the last one not 0
three_decimals <- function(x) {
  i <- round(x * 1000)
  (i + (i %% 10 == 0)) / 1000
}

# ---- invented course of the subretinal fluid ----------------------------------------------------------
responder <- runif(n) < 0.55
thick     <- runif(n) < 0.25                        # a group of eyes with a thick retina
eye_srf   <- rnorm(n, 0, 0.4)
trend     <- rbind(c(1.1, 0.3, -0.3, -0.6), c(2.0, 1.9, 1.7, 1.6))     # responders, non-responders
srf <- t(sapply(seq_len(n), function(i) {
  latent <- trend[if (responder[i]) 1 else 2, ] + eye_srf[i] + rnorm(4, 0, 0.75)
  c("0", "+", "++", "+++")[findInterval(latent, c(0.3, 1.1, 2.6)) + 1]
}))
srf <- cbind(ifelse(seq_len(n) %in% sample(n, no_srf), "0", "1"), srf)
fluid <- cbind(2, matrix(match(srf[, -1], c("0", "+", "++", "+++")) - 1, n))

# ---- invented measurements ----------------------------------------------------------------------------------
eye_effect <- function(sd) matrix(rnorm(n, 0, sd), n, visits)
noise      <- function(sd) matrix(rnorm(n * visits, 0, sd), n, visits)
drop_after <- function(by) matrix(rep(c(0, 0.6, 0.8, 0.9, 1) * by, each = n), n, visits)

cst     <- at_least(150, 235 + 38 * fluid + 110 * thick + eye_effect(22) + noise(14))
cst_min <- at_least(120, cst - 28 + noise(9))
wmv     <- at_least(6, 7.9 + 0.0045 * (cst - 235) + eye_effect(0.35) + noise(0.10))
cct     <- at_least(180, 430 - drop_after(45) + eye_effect(75) + noise(16))
mt      <- at_least(3, 11 - drop_after(1.6) + eye_effect(2.4) + noise(0.9))
mv      <- at_least(6, mt * 1.2 + 9 + eye_effect(2.0) + noise(1.1))
mv      <- three_decimals(mv); mt <- three_decimals(mt)
mv_mt   <- three_decimals(mv - mt)
lsfg <- list(
  mbr         = at_least(4, 13 - drop_after(1.5) + eye_effect(2.6) + noise(1.0)),
  fluctuation = at_least(3, 13 + eye_effect(2.2) + noise(1.4)),
  skew        = at_least(5, 11.5 + eye_effect(1.1) + noise(0.8)),
  bos         = at_most(94, 77 + eye_effect(4) + noise(2.2)),
  bot         = at_most(75, 50 + eye_effect(3.5) + noise(2.0)),
  rr          = at_least(8, 12.6 + eye_effect(0.8) + noise(0.6)),
  fr          = at_least(8, 13.2 + eye_effect(0.8) + noise(0.6)),
  fai         = at_least(0.4, 2.4 + eye_effect(0.6) + noise(0.4)),
  ati         = at_least(15, 30 + eye_effect(3) + noise(2)),
  ri          = at_most(0.7, at_least(0.1, 0.34 + eye_effect(0.05) + noise(0.03))),
  onh_mbr     = at_least(8, 24 - drop_after(0.6) + eye_effect(3.8) + noise(1.4)))

# decimal visual acuity: the lines of the chart, 1.0 is the highest
lines   <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
gain    <- rbind(c(0, 0.02, 0.06, 0.10, 0.12), c(0, 0, 0.01, 0.01, 0))[ifelse(responder, 1, 2), ]
logmar  <- 0.17 + at_most(0.5, abs(eye_effect(0.16))) - gain + noise(0.045)
visus   <- matrix(lines[max.col(-abs(outer(as.vector(logmar), -log10(lines), `-`)), ties.method = "first")], n)

block <- function(v) {
  x <- list(visus[, v], three_decimals(cst[, v]), three_decimals(cst_min[, v]), three_decimals(wmv[, v]), srf[, v],
            three_decimals(cct[, v]), mv[, v], mt[, v], mv_mt[, v], three_decimals(lsfg$mbr[, v]), rep(NA_real_, n))
  more <- unname(lapply(lsfg[-1], function(x) three_decimals(x[, v])))
  c(x, more)
}
blocks <- lapply(seq_len(visits), block)

# ---- missing visits and measurements ----------------------------------------------------------------------------
oct <- 2:6; flow <- 7:21                             # positions in a block
for (v in seq_len(visits)) {
  missed   <- if (v == 1) integer() else sample(n, c(0, 5, 6, 7, 8)[v])      # whole visit missed
  no_oct   <- if (v == 1) integer() else sample(n, 2)
  no_flow  <- sample(n, 7)
  no_visus <- sample(n, 1)
  for (j in 1:21) blocks[[v]][[j]][missed] <- NA
  for (j in setdiff(oct, if (v == 1) 5)) blocks[[v]][[j]][no_oct] <- NA
  for (j in flow) blocks[[v]][[j]][no_flow] <- NA
  blocks[[v]][[1]][no_visus] <- NA
}
for (v in 2:visits) blocks[[v]][[5]][n] <- NA        # one eye without any SRF grade at follow-up
blocks[[3]][[5]][7] <- "1"                           # SRF present, grade not recorded

# ---- headings as in the real workbook ---------------------------------------------------------------------------------
oct_head  <- c("Visus", "Central subfield thickness CST [um]", "Central subfield thickness CST [um] minimum",
               "whole macula volume", "subretinal fluid", "Central choroid thickness [um] CCT", "MV(retinal flow) macula",
               "MT ( choroidal flow)- macula", "MV-MT (inner retina) macula")
first_head <- c(oct_head, "MBR (mean blood rate )  - macula", "waveform parameters macula", "fluctuation macula", "Skew macula",
                "BOS macula", "BOT macula", "Raisiing rate macula", "Fallling rate macula", "FAI macula", "ATI macula",
                "RI macula", "ONH (optic disc head )  - MBR [AU]")
later_head <- c(oct_head, "MBR - macula", "waveform parameters macula", "fluctuation", "Skew", "BOS", "BOT", "Raisiing rate",
                "Fallling rate", "FAI", "ATI", "RI", "ONH - MBR")
visit_head <- c("tydzien po", "miesiąc po", "3 miesięce po", "6 miesięcy po")

p    <- eyes$patient
cols <- c(list(sprintf("DEMO_%03d_%s", p, eyes$eye), sprintf("Demosurname%03d", p), sprintf("Demoname%03d", p), sex[p],
               three_decimals(age)[p], eyes$eye), blocks[[1]])
for (v in 2:visits) cols <- c(cols, list(rep(NA_real_, n)), blocks[[v]])
head <- c("eye_id", "Nazwisko", "Imię", "Płeć", "Wiek (gdy PDT)", "oko", first_head,
          unlist(lapply(visit_head, function(h) c(h, later_head))))
stopifnot(length(cols) == length(head), length(head) == 115)

# the headings repeat, so they are written as the first row and all cells as text
as_text <- function(x) if (is.numeric(x)) ifelse(is.na(x), NA_character_, format(x, trim = TRUE, digits = 10, scientific = FALSE, drop0trailing = TRUE)) else x
cells   <- sapply(cols, function(x) vapply(x, as_text, "", USE.NAMES = FALSE))
sheet   <- setNames(as.data.frame(rbind(head, cells)), paste0("c", seq_along(head)))
dir.create("data/demo", recursive = TRUE, showWarnings = FALSE)
write_xlsx(list(Arkusz1 = sheet), "data/demo/demo_input.xlsx", col_names = FALSE, format_headers = FALSE)
message(sprintf("data/demo/demo_input.xlsx: %d eyes of %d invented patients", n, n_patients))
