# Analysis of the article in a fixed environment: R, the packages of renv.lock and the code.
#   docker run --rm -v "$PWD/data:/data:ro" -v "$PWD/results:/repo/results" IMAGE [/data/INPUT.xlsx]
# The only argument is the input workbook (format: data/README.md); without it the demo data are used.
FROM --platform=linux/amd64 rocker/r-ver:4.5.2@sha256:fd4ccdd3a4a6f7ef805e2daeee2a0fe3bf126bc231f36351223baecf5a595a4c

# system libraries of the R packages; reference BLAS and LAPACK instead of OpenBLAS, whose results
# depend on the processor and the number of threads
RUN apt-get update \
 && apt-get install -y --no-install-recommends libblas3 liblapack3 libcairo2 libfontconfig1 libfreetype6 \
      libfribidi0 libharfbuzz0b libjpeg-turbo8 libnlopt0 libpng16-16t64 libtiff6 libwebp7 libwebpmux3 libxml2 \
 && rm -rf /var/lib/apt/lists/* \
 && update-alternatives --set libblas.so.3-x86_64-linux-gnu /usr/lib/x86_64-linux-gnu/blas/libblas.so.3 \
 && update-alternatives --set liblapack.so.3-x86_64-linux-gnu /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3

# one thread per process, and the same maths functions of glibc on every x86-64 processor
ENV TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
    GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-AVX,-FMA,-FMA4 \
    RENV_CONFIG_AUTOLOADER_ENABLED=FALSE

WORKDIR /repo
COPY renv.lock /repo/renv.lock
RUN Rscript -e 'options(Ncpus = 8); install.packages("renv", repos = "https://p3m.dev/cran/__linux__/noble/2025-11-15")' \
 && Rscript -e 'renv::restore(lockfile = "renv.lock", library = "/usr/local/lib/R/site-library", prompt = FALSE)' \
 && Rscript -e 'for (p in names(jsonlite::fromJSON("renv.lock")$Packages)) loadNamespace(p)' \
 && rm -rf /root/.cache/R

COPY . /repo
# any user can write the results (docker run --user)
ENV HOME=/tmp
RUN chmod -R a+rwX /repo
ENTRYPOINT ["Rscript", "run_all.R"]
