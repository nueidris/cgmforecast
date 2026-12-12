# Working in cgmforecast

Read the experimental protocol, current implementation status and decision log in docs/ before changing scientific behavior. The manuscript and original files are outside the package root. Preserve raw files and participant privacy. Keep generated data, local libraries, target caches and large outputs outside version control.

Use R package functions in R/ for statistical work, explicit file dependencies in targets, and thin command-line wrappers. Keep test fixtures synthetic. Document public interfaces with roxygen and run package checks and the synthetic pipeline. Verify changes in the installed package as well as the source pipeline.

Fit pooled parameters with separate individual and recording-segment states. A five-minute harmonized timestamp establishes grid spacing only. Require documented native observation, glucose units, formulation and interval-level recording coverage for the paired sample. Keep unknown doses missing. Assign regimes on the original glucose scale.

Use the official training file for development. Restrict official test intake to predefined integrity and eligibility checks. Real model fitting follows the sample audit. Final evaluation needs a separate explicit command after freezing the selection manifest. Advance from classical benchmarks to conjugate and then numerical Bayesian inference in the order specified in the protocol.

Record a source, reason, scope and validation procedure for each new methodological choice. Report synthetic verification, descriptive audit findings and real predictive results separately.

## Modern R Coding Standards (Default)

- **Style and syntax:** Use the native pipe `|>`, `<-` assignment, `snake_case` object/function names, explicit `TRUE`/`FALSE`, and 2-space indentation enforced via `air format --check .`.
- **Safe validation & errors:** Validate inputs with the centralized helpers in `R/utils-validation.R` and raise structured user-facing errors with `cli::cli_abort(..., call = rlang::caller_env())` rather than ad-hoc `stop()` concatenation.
- **Type-stable iteration & row binding:** Use `purrr::map_*()`, `purrr::walk2()`, `vapply()`, `data.table::rbindlist()`, and `vctrs::vec_rbind()`; avoid type-unstable `sapply()` and slow/unsafe `do.call(rbind, ...)` or growing vectors inside loops.
- **Performance & numerics:** Keep large tabular aggregations in `data.table` (avoiding unquoted NSE in package code so `R CMD check` stays clean) and use C-level `matrixStats` routines (`rowMaxs()`, `rowMins()`, `rowLogSumExps()`) for hot matrix row reductions.
- **Parallelism with `mirai`:** Manage worker pools with scoped `with(mirai::daemons(...), ...)`, pass large read-only contexts once via `mirai::everywhere()`, pin workers to single-threaded `data.table` and BLAS/OpenMP (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`), strip worker function closures (`environment(fn) <- baseenv()`), and collect with `mirai::.stop`.
