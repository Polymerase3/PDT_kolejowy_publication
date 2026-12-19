# 00_clean_data.R — reads the input workbook and writes the data used by all other scripts:
# names replaced by IDs, one row per eye and visit, derived variables, excluded eyes marked.
# The only script that reads the input file. Implausible single values were corrected in the
# workbook before this step (kinds of correction: README.md).
#
# Usage : Rscript R/00_clean_data.R [input.xlsx]     without a file: data/demo/demo_input.xlsx
# Input : sheet "Arkusz1", one row per eye, one block of columns per visit (data/README.md)
# Output: data/processed/pdt_long.rds    included eyes, one row per eye and visit
#         data/processed/eyes.rds        all eyes with the reason of exclusion
#         data/processed/mode.txt        "demo" or "full"
#         data/key/pseudonym_key.csv     names and IDs; personal data, never share

reading_input <- TRUE
source("R/functions/setup.R", encoding = "UTF-8")
rm(reading_input)
suppressMessages({
  library(readxl)
  library(readr)
  library(stringr)
  library(dplyr)
})

demo_file <- "data/demo/demo_input.xlsx"
input <- commandArgs(trailingOnly = TRUE)
input <- if (length(input)) input[1] else demo_file
if (!file.exists(input)) stop("Input file not found: ", input)
is_demo <- unname(tools::md5sum(input)) == unname(tools::md5sum(demo_file))

# ---- format of the workbook -----------------------------------------------------------------------
id_vars     <- c("eye_id", "surname", "first_name", "sex", "age", "eye")
block_start <- c(baseline = 7, week1 = 29, month1 = 51, month3 = 73, month6 = 95)   # first column of each visit
block_vars  <- c("visus_dec", "cst", "cst_min", "wmv", "srf_raw", "cct", "mv", "mt", "mv_mt", "mbr", "waveform_header",
                 "fluctuation", "skew", "bos", "bot", "rr", "fr", "fai", "ati", "ri", "onh_mbr")
numeric_vars <- setdiff(block_vars, c("srf_raw", "waveform_header"))
# what the heading of each column has to contain (capital letters do not matter)
id_pattern    <- c("eye_id", "nazwisko", "imi", "p.e", "wiek", "oko")
block_pattern <- c("visus", "cst \\[um\\]$", "cst \\[um\\] minimum", "macula volume", "subretinal fluid", "cct", "^mv\\(retinal",
                   "^mt \\(", "^mv-mt", "^mbr", "waveform", "^fluctuation", "^skew", "^bos", "^bot", "raisiing rate",
                   "fallling rate", "^fai", "^ati", "^ri", "^onh")

if (!"Arkusz1" %in% excel_sheets(input)) stop("The workbook has no sheet \"Arkusz1\".")
raw <- read_excel(input, sheet = "Arkusz1", col_names = FALSE, col_types = "text", .name_repair = "minimal")
n_col <- max(block_start) + length(block_vars) - 1
if (ncol(raw) < n_col) stop(sprintf("The sheet has %d columns, expected %d (data/README.md).", ncol(raw), n_col))
expected <- tibble(col = c(seq_along(id_vars), unlist(lapply(block_start, function(b) b + seq_along(block_vars) - 1))),
                   pattern = c(id_pattern, rep(block_pattern, length(visits))))
heading <- coalesce(as.character(unlist(raw[1, expected$col])), "")
wrong   <- which(!str_detect(str_to_lower(heading), expected$pattern))
if (length(wrong)) stop("Unexpected heading in column ", paste(sprintf("%d (\"%s\")", expected$col[wrong], heading[wrong]), collapse = ", "),
                        "; see data/README.md.")
raw <- raw[-1, ]
for (j in setdiff(expected$col, c(1:4, 6, block_start + match("srf_raw", block_vars) - 1))) {
  x <- raw[[j]]
  if (any(!is.na(x) & is.na(suppressWarnings(as.numeric(x))))) stop(sprintf("Column %d (\"%s\") has text instead of numbers.", j, heading[match(j, expected$col)]))
}
check_codes <- function(x, codes, what) if (!all(x %in% c(codes, NA)))
  stop(sprintf("%s: unexpected code(s) %s", what, paste(setdiff(x, c(codes, NA)), collapse = ", ")))

# ---- names -> IDs -------------------------------------------------------------------------------------
eyes <- tibble(row = seq_len(nrow(raw)), surname = raw[[2]], first_name = raw[[3]], sex = raw[[4]],
               age = as.numeric(raw[[5]]), eye = str_squish(raw[[6]])) |>      # also removes non-breaking spaces
  mutate(name       = str_squish(str_to_lower(paste(surname, coalesce(first_name, "")))),
         patient_id = sprintf("P%03d", match(name, unique(name))),
         eye_id     = paste(patient_id, eye, sep = "_"))
check_codes(eyes$sex, c("K", "M"), "Sex")            # K female, M male
check_codes(eyes$eye, c("OP", "OL"), "Eye")          # OP right, OL left
if (anyDuplicated(eyes$eye_id)) stop("Two rows with the same patient and eye: rows ",
                                     paste(1 + which(eyes$eye_id %in% eyes$eye_id[duplicated(eyes$eye_id)]), collapse = ", "))
dir.create("data/key", recursive = TRUE, showWarnings = FALSE)
write_csv(select(eyes, patient_id, eye_id, surname, first_name), "data/key/pseudonym_key.csv")
eyes <- select(eyes, -surname, -first_name, -name)

# ---- one row per eye and visit --------------------------------------------------------------------------
long <- bind_rows(lapply(visits, function(v) {
  block <- raw[, block_start[[v]] + seq_along(block_vars) - 1]
  names(block) <- block_vars
  bind_cols(tibble(row = seq_len(nrow(raw)), visit = v), block)
})) |>
  select(-waveform_header) |>                        # a heading without data
  mutate(across(all_of(numeric_vars), as.numeric))
check_codes(long$srf_raw, c("0", "1", grades), "Subretinal fluid")

# ---- derived variables --------------------------------------------------------------------------------------
# SRF is only present / absent (1 / 0) at baseline and graded at follow-up; a 1 at follow-up has no grade
long <- long |>
  mutate(srf_any   = case_when(srf_raw == "0" ~ 0L, srf_raw %in% c("1", "+", "++", "+++") ~ 1L),
         srf_grade = factor(if_else(visit == "baseline" | srf_raw == "1", NA_character_, srf_raw), levels = grades, ordered = TRUE),
         logmar    = -log10(visus_dec) + 0) |>       # + 0 turns -0 (decimal acuity 1.0) into 0
  mutate(logmar_change = logmar - logmar[visit == "baseline"], .by = row)

# ---- eligibility: subretinal fluid at baseline ----------------------------------------------------------------
eyes <- eyes |>
  left_join(long |> filter(visit == "baseline") |> select(row, srf_baseline = srf_any), by = "row") |>
  mutate(exclusion_reason = if_else(srf_baseline %in% 0L, "no SRF at baseline (SRF = 0)", NA_character_),
         included = is.na(exclusion_reason)) |>
  select(-srf_baseline)

# ---- write ------------------------------------------------------------------------------------------------------
pdt_long <- long |>
  inner_join(eyes |> filter(included) |> select(row, patient_id, eye_id, eye, sex, age), by = "row") |>
  mutate(visit = factor(visit, levels = visits), eye = factor(eye, levels = c("OL", "OP")), sex = factor(sex, levels = c("K", "M"))) |>
  select(patient_id, eye_id, eye, sex, age, visit, visus_dec, logmar, logmar_change, cst, cst_min, wmv, cct,
         srf_raw, srf_any, srf_grade, mv, mt, mv_mt, mbr, fluctuation, skew, bos, bot, rr, fr, fai, ati, ri, onh_mbr) |>
  arrange(patient_id, eye, visit)

dir.create(dir_data, recursive = TRUE, showWarnings = FALSE)
saveRDS(pdt_long, file.path(dir_data, "pdt_long.rds"))
saveRDS(select(eyes, patient_id, eye_id, eye, sex, age, included, exclusion_reason), file.path(dir_data, "eyes.rds"))
writeLines(if (is_demo) "demo" else "full", file.path(dir_data, "mode.txt"))
message(sprintf("%s data: %d eyes of %d patients; included: %d eyes of %d patients", if (is_demo) "demo" else "full",
                nrow(eyes), n_distinct(eyes$patient_id), sum(eyes$included), n_distinct(eyes$patient_id[eyes$included])))
