# Reproducible environment

Run commands from the cgmforecast package root. The 68-package lockfile
records R 4.6.1 and the dependencies for the package, pipeline, reports and
core development checks.

```sh
Rscript -e 'renv::restore(prompt = FALSE)'
Rscript -e 'renv::status()'
Rscript -e 'roxygen2::roxygenise()'
Rscript -e 'testthat::test_local()'
Rscript scripts/run-smoke.R
```

A new installation needs access to the repositories in the lockfile and
may need C, C++ and Fortran compilers, make, pkg-config, zlib, libcurl and
OpenSSL development files. DuckDB's source build can require substantial
time and temporary space. Quarto is a separate system dependency.

The verification host used x86_64 Linux, NixOS 26.11, R 4.6.1, system
reference BLAS, LAPACK 3.12.0 and Quarto 1.10.18. R's Makeconf records
GCC/G++/gfortran 16.2.0. Air 0.13.0 formatted the R source. The real audit
uses DuckDB 1.5.6 via DBI 1.3.0 and reads Parquet directly. Future
columnar output can use Arrow once an eligible real dataset exists.

The cache-backed restore was verified in an empty temporary project library
after bootstrapping renv itself. All lockfile versions were checked against
current or archived CRAN records. A complete source build of the lockfile
has yet to be verified. Set the renv root and project library to writable
locations if the default locations are inaccessible. Sandboxed runners can
set `RENV_CONFIG_SANDBOX_ENABLED=FALSE` for that process when renv's
own sandbox adds an unnecessary second restriction.

## Optional interactive development tools

Keep the additive development library isolated from the analysis and reporting
environment. The setup below can use pak's resolver with the two front-end
versions pinned. Development tools' transitive dependencies are outside the
research lockfile.

```sh
Rscript -e 'lib <- "renv/dev-library"; dir.create(lib, recursive = TRUE, showWarnings = FALSE); pak::pkg_install(c("usethis@3.2.2", "devtools@2.5.2"), lib = lib)'
Rscript -e '.libPaths(c("renv/dev-library", .libPaths())); devtools::document(); devtools::test()'
Rscript -e '.libPaths(c("renv/dev-library", .libPaths())); devtools::check()'
```

For changes to the research environment, declare the dependency in
DESCRIPTION, install it in the project, run checks and refresh the explicit
renv snapshot. This keeps runtime package dependencies distinct from pipeline,
report and development dependencies.

## Run the provisional audit

```sh
Rscript scripts/audit-data.R
quarto render reports/data-audit.qmd
```

The Parquet paths and output location are set in configs/data.yml.
By default the Parquets are in ../data/raw/. The audit uses aggregate
outputs to produce the HTML. Raw files, local libraries, target caches
and generated reports stay outside version control.

Both optional tools were installed in an isolated temporary library for
verification. The development check used `_R_CHECK_SYSTEM_CLOCK_=false`
because remote clock verification is unavailable in the restricted runner.
The analysis lock and project library remain independent of the optional
tools.
