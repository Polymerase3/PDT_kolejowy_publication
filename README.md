# Half-dose photodynamic therapy for central serous chorioretinopathy: analysis code

[![Repository status](https://img.shields.io/badge/repo_status-active-brightgreen)](#status-of-the-repository)
[![runs](https://github.com/Polymerase3/PDT_kolejowy_publication/actions/workflows/run-demo.yml/badge.svg?branch=main)](https://github.com/Polymerase3/PDT_kolejowy_publication/actions/workflows/run-demo.yml)
[![reproducible](https://github.com/Polymerase3/PDT_kolejowy_publication/actions/workflows/reproducibility.yml/badge.svg?branch=main)](https://github.com/Polymerase3/PDT_kolejowy_publication/actions/workflows/reproducibility.yml)
[![R 4.5.2](https://img.shields.io/badge/R-4.5.2-276DC3?logo=r)](#system-information)
![DOI](https://img.shields.io/badge/DOI-after_the_first_release-lightgrey)

Code of the analysis in the article on subretinal fluid (SRF), visual acuity and ocular blood flow after half-dose
photodynamic therapy (PDT). One script makes one figure or table. The repository contains no patient data, only
invented demo data in the same format, with which everything runs.

## Run it

**Container** (needs only [Docker](https://docs.docker.com/get-docker/) and 12 GB of memory, or 8 GB with
`-e N_WORKERS=1`). The only argument is the input file; without it, the demo data are analysed. The results are written to the folder `results`.

```bash
# demo data
docker run --rm -v "$PWD/results:/repo/results" ghcr.io/polymerase3/pdt_kolejowy_publication:v1.0.0

# full data: the folder "data" holds the workbook (format: data/README.md)
docker run --rm -v "$PWD/data:/data:ro" -v "$PWD/results:/repo/results" \
  ghcr.io/polymerase3/pdt_kolejowy_publication:v1.0.0 /data/input.xlsx
```

On Linux, add `--user "$(id -u):$(id -g)"` to own the result files.

Each [release](https://github.com/Polymerase3/PDT_kolejowy_publication/releases) also has the container as a file:
`docker load --input container-v1.0.0.tar.gz`, then use the image name `analysis`.

**Without the container** (R 4.5.2, the same memory and a C++ compiler: Rtools on Windows, the Xcode command line tools on macOS), in the
folder of the repository:

```bash
Rscript -e 'renv::restore()'     # installs the package versions of renv.lock
Rscript run_all.R                # demo data; with an input file: Rscript run_all.R input.xlsx
```

On a Mac, first run `export RENV_CONFIG_PPM_ENABLED=FALSE`, so that `rstan` is built from source and fits the other packages; with
Homebrew also `export LIBRARY_PATH="$(brew --prefix)/lib"`, so that the compiler finds the libraries for `gdtools`.

The demo takes about 40 minutes with the default of 4 parallel processes. The full analysis took about 2.5 hours with 5 to
16 processes and needs up to 16 GB of memory then (`-e N_WORKERS=16` in `docker run`, or the environment variable `N_WORKERS`).

## Scripts

`run_all.R` runs the scripts in this order. A figure or table script can also be run alone after `00_clean_data.R`: it
loads the models it needs with `source()`, and a model that was already fitted is read from disk.

| Script | Makes | Uses the models of |
|---|---|---|
| [`00_clean_data.R`](R/00_clean_data.R) | cleaned data for all other scripts | – |
| [`01_model_srf_groups.R`](R/01_model_srf_groups.R) | responders and non-responders | – |
| [`02_model_cst_groups.R`](R/02_model_cst_groups.R) | thin, medium and thick retina | – |
| [`03_model_srf_transitions.R`](R/03_model_srf_transitions.R) | SRF from visit to visit | – |
| [`04_model_bcva.R`](R/04_model_bcva.R) | visual acuity by response group | 01 |
| [`05_fig1_study_design.R`](R/05_fig1_study_design.R) | **Figure 1**, study design and eyes analysed | 01, 03, 04 |
| [`06_fig2_srf_course.R`](R/06_fig2_srf_course.R) | **Figure 2**, SRF at every visit | – |
| [`07_fig3_response_groups.R`](R/07_fig3_response_groups.R) | **Figure 3**, responders and non-responders | 01, 02 |
| [`08_fig4_week1_hint.R`](R/08_fig4_week1_hint.R) | **Figure 4**, SRF at week 1 and the later course | 03 |
| [`09_fig5_bcva.R`](R/09_fig5_bcva.R) | **Figure 5**, visual acuity by response group | 04 |
| [`10_fig6_srf_transitions.R`](R/10_fig6_srf_transitions.R) | **Figure 6**, transition probabilities | 03 |
| [`11_fig7_next_visit.R`](R/11_fig7_next_visit.R) | **Figure 7**, prediction of SRF at the next visit | own |
| [`12_fig8_lsfg.R`](R/12_fig8_lsfg.R) | **Figure 8**, ocular blood flow | 01, own |
| [`13_table1_visits.R`](R/13_table1_visits.R) | **Table 1**, all measurements at the five visits | own |
| [`14_table2_baseline.R`](R/14_table2_baseline.R) | **Table 2**, baseline by response group | 01 |
| [`15_table3_class_selection.R`](R/15_table3_class_selection.R) | **Table 3**, number of latent classes | 01, 02, own |
| [`16_table4_sensitivity.R`](R/16_table4_sensitivity.R) | **Table 4**, sensitivity analyses | 01, 03, 04, own |

Results in `results/demo/` or `results/full/`: the figures as PNG (Figures 1–5 also as TIFF for the journal, Figures 6–8
also as Word file with the legend), the tables as Word files, and for each of them `*_values.csv` with every number shown
and with the checks that the article does not show. `*_diagnostics.csv` has the convergence of the Bayesian models.

## Analyses

| Question | Model | Package | Shown in |
|---|---|---|---|
| Which eyes respond to PDT? | Latent class growth analysis of the SRF grade at four follow-up visits, threshold link, 1–5 classes, number of classes by BIC, 100 bootstrap resamples | lcmm | Fig. 1, 3, 5, 8; Tables 2–4 |
| Do the eyes form groups by retinal thickness? | Finite mixture of log CST at five visits, EM algorithm (own code), 1–5 classes, 1000 random starts | base R | Fig. 3; Table 3 |
| How does SRF change from visit to visit? | Bayesian cumulative-logit model: SRF grade ~ previous grade + interval + (1 \| eye) | brms | Fig. 1, 4, 6; Table 4 |
| Does SRF at week 1 tell the state at month 6? | Product of the transition matrices; Bayesian cumulative-logit model: grade at month 6 ~ grade at week 1 | brms | Fig. 4; Table 4 |
| Does visual acuity improve more in responders? | Bayesian mixed model of logMAR, left-censored at the ceiling of the chart: visit × group + age + sex + (1 + months \| eye); groups drawn 20 times from their probabilities | brms | Fig. 1, 5; Table 4 |
| Who gains at least one line? | Bayesian logistic mixed model, same predictors, (1 \| eye) | brms | Fig. 5; Table 4 |
| Which measurement predicts SRF at the next visit? | Bayesian cumulative-logit models: next grade ~ current SRF + interval + measurement + (1 \| eye); 10-fold cross-validation by eye | brms, loo | Fig. 7 |
| Does blood flow follow the course of SRF? | Bayesian mixed models of 14 LSFG parameters: visit × group + (1 \| eye), and visit + SRF grade + mean grade of the eye + (1 \| eye); Gaussian or Student-t by PSIS-LOO | brms, loo | Fig. 8 |
| What changes over the visits? | Mixed models of the ranks, F-test (Kenward–Roger); logistic and cumulative-logit mixed models, likelihood-ratio test; Benjamini–Hochberg | lme4, lmerTest, pbkrtest, ordinal | Table 1 |
| Do the groups differ at baseline? | Mann–Whitney, Ansari–Bradley and Fisher's exact test, AUC with DeLong 95% CI; Benjamini–Hochberg | stats, pROC | Table 2 |
| Do the results depend on choices of the analysis? | Other priors, age and sex, one eye per patient, most likely group, ordinal model of the chart lines | brms, lcmm | Table 4 |

Formulas, priors, number of iterations and seeds: head of each script and
[`R/functions/settings.R`](R/functions/settings.R).

## Data

[`data/README.md`](data/README.md) describes the format of the input data.

- **Cleaning in the code** (`00_clean_data.R`): names replaced by IDs, one row per eye and visit, logMAR from decimal
  visual acuity, eyes without SRF at baseline excluded.
- **Cleaning before the code**: implausible single entries, such as typing errors and shifted or copied cells, were
  corrected or removed in the workbook. These corrections contain patient data and are not shown here.
- **Demo data**: invented by [`tools/make_demo_data.R`](tools/make_demo_data.R) without use of the study data. Demo
  results have no medical meaning, and the titles of the figures and tables describe the study, not the demo.

## Reproducibility

| Where | Promise | Check |
|---|---|---|
| Container, x86-64 | the same files, bit by bit | SHA-256 of all values, figures and tables on two Linux hosts ([workflow](.github/workflows/reproducibility.yml)) |
| R on Linux, macOS and Windows without the container | the same numbers within a tolerance: counts and closed formulas 10⁻⁶; iterative fits 10⁻³; Bayesian results 5 Monte Carlo standard errors | all numbers against [`expected/demo`](expected/demo) ([workflow](.github/workflows/run-demo.yml)) |

Outside the container, Bayesian results cannot be the same bit by bit: Stan guarantees this only for the same compiler,
libraries, operating system and processor
([Stan Reference Manual](https://mc-stan.org/docs/reference-manual/reproducibility.html)). Therefore the numbers in the
article come from the container. It fixes the packages (`renv.lock`), the system libraries, the font, the linear algebra
library and the seeds. The number of parallel processes (`N_WORKERS`, default 4) does not change the results.

On computers with an ARM processor (such as Apple M1 to M5) the container runs in emulation, which is slower.

## Status of the repository

Active until the article is published, then archived (read-only) with a DOI from Zenodo.

## License and citation

Code: © 2026 Mateusz F. Kolek, [GPL, version 3 or later](LICENSE). Font in `fonts/`:
[AGPL with font exception](fonts/LICENSE-NimbusSans.txt). Citation: [`CITATION.cff`](CITATION.cff).

## System information

The container, written by [`tools/write_sysinfo.R`](tools/write_sysinfo.R).

<!-- sysinfo: start -->
| | |
|---|---|
| System | Ubuntu 24.04.4 LTS, x86-64 |
| R | R version 4.5.2 (2025-10-31) |
| Base image | `rocker/r-ver:4.5.2@sha256:fd4ccdd3a4a6f7ef805e2daeee2a0fe3bf126bc231f36351223baecf5a595a4c` |
| C library | ldd (Ubuntu GLIBC 2.39-0ubuntu8.7) 2.39 |
| C++ compiler | g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0 |
| BLAS | `/usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0` |
| LAPACK | `/usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0` (3.12.0) |
| Package source | https://packagemanager.posit.co/cran/2025-11-15 |
| Locale | `en_US.UTF-8`, sorting `C` |
| Time zone | UTC |
| Random numbers | Mersenne-Twister, Inversion, Rejection |

<details>
<summary>All 155 R packages (from <code>renv.lock</code>)</summary>

| Package | Version |
|---|---|
| abind | 1.4-8 |
| askpass | 1.2.1 |
| backports | 1.5.0 |
| base64enc | 0.1-3 |
| bayesplot | 1.14.0 |
| BH | 1.87.0-1 |
| bit | 4.6.0 |
| bit64 | 4.6.0-1 |
| boot | 1.3-32 |
| bridgesampling | 1.1-2 |
| brms | 2.23.0 |
| Brobdingnag | 1.2-9 |
| broom | 1.0.10 |
| bslib | 0.9.0 |
| cachem | 1.1.0 |
| callr | 3.7.6 |
| cellranger | 1.1.0 |
| checkmate | 2.3.3 |
| cli | 3.6.5 |
| clipr | 0.8.0 |
| coda | 0.19-4.1 |
| codetools | 0.2-20 |
| cowplot | 1.2.0 |
| cpp11 | 0.5.2 |
| crayon | 1.5.3 |
| data.table | 1.17.8 |
| Deriv | 4.2.0 |
| desc | 1.4.3 |
| digest | 0.6.38 |
| distributional | 0.5.0 |
| doBy | 4.7.0 |
| doParallel | 1.0.17 |
| dplyr | 1.1.4 |
| evaluate | 1.0.5 |
| farver | 2.1.2 |
| fastmap | 1.2.0 |
| flextable | 0.9.10 |
| fontawesome | 0.5.3 |
| fontBitstreamVera | 0.1.1 |
| fontLiberation | 0.1.0 |
| fontquiver | 0.2.1 |
| foreach | 1.5.2 |
| fs | 1.6.6 |
| future | 1.67.0 |
| future.apply | 1.20.0 |
| gdtools | 0.4.4 |
| generics | 0.1.4 |
| ggalluvial | 0.12.5 |
| ggplot2 | 4.0.0 |
| ggridges | 0.5.7 |
| globals | 0.18.0 |
| glue | 1.8.0 |
| gridExtra | 2.3 |
| gtable | 0.3.6 |
| highr | 0.11 |
| hms | 1.1.4 |
| htmltools | 0.5.8.1 |
| inline | 0.3.21 |
| isoband | 0.2.7 |
| iterators | 1.0.14 |
| jquerylib | 0.1.4 |
| jsonlite | 2.0.0 |
| knitr | 1.50 |
| labeling | 0.4.3 |
| lattice | 0.22-7 |
| lazyeval | 0.2.2 |
| lcmm | 2.2.1 |
| lifecycle | 1.0.4 |
| listenv | 0.10.0 |
| lme4 | 1.1-37 |
| lmerTest | 3.1-3 |
| loo | 2.8.0 |
| magrittr | 2.0.4 |
| marqLevAlg | 2.0.8 |
| MASS | 7.3-65 |
| Matrix | 1.7-4 |
| matrixStats | 1.5.0 |
| mclust | 6.1.2 |
| memoise | 2.0.1 |
| mgcv | 1.9-3 |
| microbenchmark | 1.5.0 |
| mime | 0.13 |
| minqa | 1.2.8 |
| modelr | 0.1.11 |
| mvtnorm | 1.3-3 |
| nleqslv | 3.3.5 |
| nlme | 3.1-168 |
| nloptr | 2.2.1 |
| numDeriv | 2016.8-1.1 |
| officer | 0.7.0 |
| openssl | 2.3.4 |
| ordinal | 2023.12-4.1 |
| parallelly | 1.45.1 |
| patchwork | 1.3.2 |
| pbkrtest | 0.5.5 |
| pillar | 1.11.1 |
| pkgbuild | 1.4.8 |
| pkgconfig | 2.0.3 |
| plyr | 1.8.9 |
| posterior | 1.6.1 |
| prettyunits | 1.2.0 |
| pROC | 1.19.0.1 |
| processx | 3.8.6 |
| progress | 1.2.3 |
| ps | 1.9.1 |
| purrr | 1.2.0 |
| QuickJSR | 1.8.1 |
| R6 | 2.6.1 |
| ragg | 1.5.0 |
| rappdirs | 0.3.3 |
| rbibutils | 2.4 |
| RColorBrewer | 1.1-3 |
| Rcpp | 1.1.0 |
| RcppEigen | 0.3.4.0.2 |
| RcppParallel | 5.1.11-1 |
| Rdpack | 2.6.4 |
| readr | 2.1.5 |
| readxl | 1.4.5 |
| reformulas | 0.4.2 |
| rematch | 2.0.0 |
| renv | 1.1.5 |
| reshape2 | 1.4.5 |
| rlang | 1.1.6 |
| rmarkdown | 2.30 |
| rstan | 2.32.7 |
| rstantools | 2.5.0 |
| S7 | 0.2.0 |
| sass | 0.4.10 |
| scales | 1.4.0 |
| spacefillr | 0.4.0 |
| StanHeaders | 2.32.10 |
| stringi | 1.8.7 |
| stringr | 1.6.0 |
| survival | 3.8-3 |
| sys | 3.4.3 |
| systemfonts | 1.3.1 |
| tensorA | 0.36.2.1 |
| textshaping | 1.0.4 |
| tibble | 3.3.0 |
| tidyr | 1.3.1 |
| tidyselect | 1.2.1 |
| tinytex | 0.57 |
| tzdb | 0.5.0 |
| ucminf | 1.2.2 |
| utf8 | 1.2.6 |
| uuid | 1.2-1 |
| vctrs | 0.6.5 |
| viridisLite | 0.4.2 |
| vroom | 1.6.6 |
| withr | 3.0.2 |
| writexl | 1.5.4 |
| xfun | 0.54 |
| xml2 | 1.4.1 |
| yaml | 2.3.10 |
| zip | 2.3.3 |

</details>
<!-- sysinfo: end -->
