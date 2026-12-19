# check_rules.R — rules of this repository that can be checked without the data of the study:
#   - one script per figure and table, numbered without gaps; every script and every result named in README.md
#   - no data files except the demo data; none that looks like patient data in the demo
#   - no co-author lines and no links to chat sessions in the files and in the commit messages
#   - the system information in README.md belongs to renv.lock
#
# Usage: Rscript tools/check_rules.R      (inside the git repository)

problems <- character()
check    <- function(ok, text) { message(if (ok) "ok   " else "FAIL ", text); if (!ok) problems <<- c(problems, text) }
git      <- function(...) system2("git", c(...), stdout = TRUE)
tracked  <- git("-c", "core.quotepath=off", "ls-files")
readme   <- paste(readLines("README.md", encoding = "UTF-8"), collapse = "\n")

scripts <- sort(grep("^R/[^/]+$", tracked, value = TRUE))
check(all(grepl("^R/[0-9]{2}_[a-z0-9_]+[.]R$", scripts)) && identical(as.integer(substr(basename(scripts), 1, 2)), seq_along(scripts) - 1L),
      "scripts numbered 00, 01, 02, ... without gaps")
items <- sub("^R/[0-9]{2}_(fig[0-9]+|table[0-9]+)_.*", "\\1", grep("_(fig|table)[0-9]+_", scripts, value = TRUE))
check(!anyDuplicated(items) && setequal(items, c(paste0("fig", 1:8), paste0("table", 1:4))), "one script per figure and table (Figures 1-8, Tables 1-4)")
check(all(vapply(basename(scripts), grepl, TRUE, x = readme, fixed = TRUE)), "every script described in README.md")

data_files <- grep("[.](xlsx?|csv|rds|rdata|sav|docx?|pdf|png|tiff?)$", tracked, value = TRUE, ignore.case = TRUE)
check(all(data_files == "data/demo/demo_input.xlsx" | grepl("^expected/demo/[a-z0-9_]+[.]csv$", data_files)), "no data or result files except the demo")
demo <- suppressMessages(readxl::read_excel("data/demo/demo_input.xlsx", sheet = "Arkusz1", col_types = "text", .name_repair = "minimal"))
check(all(grepl("^DEMO_", demo[[1]])) && all(grepl("^Demosurname", demo[[2]])) && all(grepl("^Demoname", demo[[3]])), "demo data have invented names and IDs")

# the words are put together here, so that this file does not contain them
words <- c(paste0("co-authored", "-by"), paste0("generated ", "with"), paste0("/code/", "session"), paste0("/share", "/"))
has   <- function(x) any(vapply(words, function(w) any(grepl(w, x, ignore.case = TRUE)), TRUE))
text  <- setdiff(tracked, c(data_files, grep("^fonts/", tracked, value = TRUE)))
check(!any(vapply(text, function(f) has(readLines(f, warn = FALSE, encoding = "UTF-8")), TRUE)), "no co-author lines or session links in the files")
check(!has(git("log", "--all", "--format=%an%n%ae%n%cn%n%ce%n%B")), "no co-author lines or session links in the commits")

lock <- jsonlite::fromJSON("renv.lock", simplifyVector = FALSE)
check(grepl(paste("R version", lock$R$Version), readme, fixed = TRUE) &&
        all(vapply(lock$Packages, function(p) grepl(sprintf("| %s | %s |", p$Package, p$Version), readme, fixed = TRUE), TRUE)), "system information in README.md belongs to renv.lock")
if (length(problems)) quit(status = 1)
