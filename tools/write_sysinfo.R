# write_sysinfo.R — writes the system information at the end of README.md: R, system, libraries and all packages with
# their versions. Run it in the container after a change of renv.lock or of the Dockerfile:
#   docker run --rm -v "$PWD:/repo" --entrypoint Rscript IMAGE tools/write_sysinfo.R

lock <- jsonlite::fromJSON("renv.lock", simplifyVector = FALSE)
pkg  <- vapply(lock$Packages, `[[`, "", "Version")
inst <- vapply(names(pkg), function(p) as.character(packageVersion(p)), "")
norm <- function(v) gsub("-", ".", v, fixed = TRUE)
if (any(norm(pkg) != norm(inst))) stop("installed and locked versions differ: ", paste(names(pkg)[norm(pkg) != norm(inst)], collapse = ", "))
os   <- sub('^PRETTY_NAME="(.*)"$', "\\1", grep("^PRETTY_NAME=", readLines("/etc/os-release"), value = TRUE))
base <- sub("^.*(rocker/r-ver:[^ ]*).*$", "\\1", grep("^FROM", readLines("Dockerfile"), value = TRUE))
line <- function(cmd) system(cmd, intern = TRUE)[1]
rows <- c(System = paste0(os, ", x86-64"), R = R.version.string, `Base image` = paste0("`", base, "`"),
          `C library` = line("ldd --version"), `C++ compiler` = line("g++ --version"),
          BLAS = paste0("`", extSoftVersion()[["BLAS"]], "`"), LAPACK = paste0("`", La_library(), "` (", La_version(), ")"),
          `Package source` = lock$R$Repositories[[1]]$URL, Locale = paste0("`", Sys.getlocale("LC_CTYPE"), "`, sorting `C`"), `Time zone` = Sys.timezone(),
          `Random numbers` = paste(RNGkind(), collapse = ", "))
ord  <- order(tolower(names(pkg)), method = "radix")
info <- c("| | |", "|---|---|", sprintf("| %s | %s |", names(rows), rows), "",
          sprintf("<details>\n<summary>All %d R packages (from <code>renv.lock</code>)</summary>\n", length(pkg)),
          "| Package | Version |", "|---|---|", sprintf("| %s | %s |", names(pkg)[ord], pkg[ord]), "", "</details>")
readme <- readLines("README.md", encoding = "UTF-8")
at <- match(c("<!-- sysinfo: start -->", "<!-- sysinfo: end -->"), readme)
con <- file("README.md", "w", encoding = "UTF-8")
writeLines(c(readme[seq_len(at[1])], info, readme[at[2]:length(readme)]), con)
close(con)
message("system information written: ", length(pkg), " packages")
