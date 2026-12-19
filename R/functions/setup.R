# setup.R — loaded first by every script: fixed locale, time zone and random numbers, mode, paths.
if (!file.exists("run_all.R")) stop("Run the scripts from the main folder of the repository (the one with run_all.R).")
Sys.setenv(TZ = "UTC")
invisible(Sys.setlocale("LC_COLLATE", "C"))
options(warn = 1, future.globals.maxSize = 4 * 1024^3)

dir_data <- "data/processed"
# 00_clean_data.R writes the mode: "demo" (invented data of data/demo/) or "full" (any other input file)
read_mode <- function() {
  f <- file.path(dir_data, "mode.txt")
  if (!file.exists(f)) stop("No cleaned data: run R/00_clean_data.R first.")
  readLines(f)
}

source("R/functions/settings.R", encoding = "UTF-8")
source("R/functions/helpers.R", encoding = "UTF-8")

if (!exists("reading_input")) {          # 00_clean_data.R runs before there is a mode
  mode     <- read_mode()
  settings <- settings_by_mode[[mode]]
  dir_res  <- file.path("results", mode)
  dir_mod  <- file.path(dir_res, "models")
  dir.create(dir_mod, recursive = TRUE, showWarnings = FALSE)
}
set_seed(2026)
