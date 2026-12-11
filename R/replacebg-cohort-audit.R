# Aggregate-only description of the provisional recorded-normal-dose cohort.
summarize_replacebg_cohort <- function(
  connection,
  output_dir,
  paths,
  sha256,
  evidence
) {
  execute <- function(sql) DBI::dbExecute(connection, sql)
  query <- function(sql) DBI::dbGetQuery(connection, sql)
  execute(
    "CREATE TEMP TABLE cohort_glucose AS
    SELECT c.id, c.tick, c.glucose, d.tick IS NOT NULL AS dose_ok
    FROM compared c LEFT JOIN eligible_pump_bins d USING (id, tick)
    WHERE c.outcome = 'matched_unique_cgm' AND c.formulation_certified"
  )
  execute(
    "CREATE TEMP TABLE cohort_runs AS
    WITH numbered AS (
      SELECT *, tick - 300 * row_number() OVER (PARTITION BY id ORDER BY tick) AS run
      FROM cohort_glucose
    )
    SELECT id, run, min(tick) AS lo, max(tick) AS hi, count(*) AS n
    FROM numbered GROUP BY id, run"
  )
  execute(
    "CREATE TEMP TABLE cohort_dose_runs AS
    WITH numbered AS (
      SELECT id, tick, tick - 300 * row_number() OVER (PARTITION BY id ORDER BY tick) AS run
      FROM cohort_glucose WHERE dose_ok
    )
    SELECT id, min(tick) AS lo, max(tick) AS hi, count(*) AS n
    FROM numbered GROUP BY id, run"
  )
  execute(
    "CREATE TEMP TABLE cohort_origins AS
    WITH bounds AS (
      SELECT d.id, d.lo + 59 * 300 AS lo, least(d.hi, g.hi - 3600) AS hi
      FROM cohort_dose_runs d JOIN cohort_runs g
        ON d.id = g.id AND d.lo BETWEEN g.lo AND g.hi
    )
    SELECT b.id, t.tick, t.glucose,
      (t.glucose - lag(t.glucose, 3) OVER (PARTITION BY t.id ORDER BY t.tick)) / 15.0 AS velocity,
      t.glucose - lag(t.glucose) OVER (PARTITION BY t.id ORDER BY t.tick) AS increment
    FROM cohort_glucose t JOIN bounds b ON t.id = b.id
      AND t.tick BETWEEN b.lo - 900 AND b.hi
    QUALIFY t.tick >= b.lo"
  )
  execute(
    "CREATE TEMP TABLE cohort_regimes AS
    SELECT *, CASE WHEN velocity < -2 THEN 2 WHEN velocity > 2 THEN 3 ELSE 1 END AS regime
    FROM cohort_origins WHERE velocity IS NOT NULL"
  )
  execute(
    "CREATE TEMP TABLE cohort_episodes AS
    WITH prior AS (
      SELECT *, lag(tick) OVER w AS prior_tick, lag(regime) OVER w AS prior_regime,
        lead(tick) OVER w AS next_tick
      FROM cohort_regimes WINDOW w AS (PARTITION BY id ORDER BY tick)
    ), marked AS (
      SELECT *, sum(CASE WHEN prior_tick IS NULL OR tick - prior_tick <> 300
        OR regime <> prior_regime THEN 1 ELSE 0 END)
        OVER (PARTITION BY id ORDER BY tick) AS episode,
        prior_tick IS NULL OR tick - prior_tick <> 300 AS left_boundary,
        next_tick IS NULL OR next_tick - tick <> 300 AS right_boundary
      FROM prior
    )
    SELECT id, episode, regime, count(*) * 5 AS minutes,
      bool_or(left_boundary) AS left_censored, bool_or(right_boundary) AS right_censored
    FROM marked GROUP BY id, episode, regime"
  )
  results <- list(
    files = data.frame(
      role = c("source_release", "metabonet_train"),
      filename = basename(paths),
      bytes = unname(file.info(paths)$size),
      sha256 = sha256
    ),
    dose_evidence = evidence$bolus_full_bin,
    raw_integrity = query(
      "SELECT count(*) AS rows, count(DISTINCT id) AS subjects,
      count(*) FILTER (WHERE glucose IS NULL OR NOT isfinite(glucose)) AS missing_glucose,
      count(*) FILTER (WHERE bolus IS NULL OR NOT isfinite(bolus)) AS missing_bolus,
      count(*) FILTER (WHERE tick IS NULL) AS missing_timestamp,
      count(*) FILTER (WHERE on_grid = false) AS off_grid_rows,
      count(*) FILTER (WHERE local_rows > 1) AS duplicate_timestamp_rows FROM training"
    ),
    flow = query(
      "SELECT '01_training_rows' AS stage, count(*) AS rows, count(DISTINCT id) AS subjects FROM training
      UNION ALL SELECT '02_unique_on_grid', count(*), count(DISTINCT id) FROM training_grid
      UNION ALL SELECT '03_unique_native_cgm', count(*), count(DISTINCT id) FROM compared WHERE outcome = 'matched_unique_cgm'
      UNION ALL SELECT '04_verified_formulation', count(*), count(DISTINCT id) FROM cohort_glucose
      UNION ALL SELECT '05_recorded_normal_dose_bin', count(*), count(DISTINCT id) FROM cohort_glucose WHERE dose_ok
      UNION ALL SELECT '06_origin_5h_history_60min_targets', count(*), count(DISTINCT id) FROM cohort_origins ORDER BY stage"
    ),
    glucose_runs = query(
      "SELECT count(*) AS segments, sum(n) AS ticks, sum(n)*5.0/60 AS observed_hours,
      avg(n)*5 AS mean_minutes, median(n)*5 AS median_minutes, quantile_cont(n, 0.1)*5 AS p10_minutes,
      quantile_cont(n, 0.9)*5 AS p90_minutes, max(n)*5 AS max_minutes FROM cohort_runs"
    ),
    gaps = query(
      "WITH ordered AS (SELECT *, lag(hi) OVER (PARTITION BY id ORDER BY lo) AS previous_hi FROM cohort_runs),
      gaps AS (SELECT (lo - previous_hi - 300)/60 AS minutes FROM ordered WHERE previous_hi IS NOT NULL)
      SELECT count(*) AS gaps, sum(minutes) AS missing_minutes, median(minutes) AS median_minutes,
        quantile_cont(minutes, 0.9) AS p90_minutes, max(minutes) AS max_minutes FROM gaps"
    ),
    patient_time = query(
      "WITH patient AS (SELECT id, sum(n)*5.0/60 AS observed_hours,
      (max(hi)-min(lo)+300)/3600 AS span_hours, count(*) AS segments FROM cohort_runs GROUP BY id)
      SELECT count(*) AS subjects, sum(observed_hours) AS observed_hours, sum(span_hours) AS span_hours,
        median(observed_hours) AS median_observed_hours, quantile_cont(observed_hours, 0.1) AS p10_observed_hours,
        quantile_cont(observed_hours, 0.9) AS p90_observed_hours, median(segments) AS median_segments FROM patient"
    ),
    dose_histories = query(
      "SELECT count(*) AS runs, sum(n) AS ticks, avg(n)*5 AS mean_minutes,
      median(n)*5 AS median_minutes, quantile_cont(n, 0.9)*5 AS p90_minutes,
      sum(greatest(n-35,0)) AS histories_3h, sum(greatest(n-47,0)) AS histories_4h,
      sum(greatest(n-59,0)) AS histories_5h FROM cohort_dose_runs"
    ),
    distributions = query(
      "SELECT metric, count(*) AS n, avg(value) AS mean, stddev_samp(value) AS sd,
      min(value) AS min, quantile_cont(value, 0.01) AS p01, quantile_cont(value, 0.1) AS p10,
      median(value) AS median, quantile_cont(value, 0.9) AS p90, quantile_cont(value, 0.99) AS p99, max(value) AS max
      FROM (SELECT 'glucose_mg_dl' AS metric, glucose AS value FROM cohort_origins
        UNION ALL SELECT 'increment_mg_dl_5min', increment FROM cohort_origins
        UNION ALL SELECT 'velocity_mg_dl_min_15min', velocity FROM cohort_origins)
      WHERE value IS NOT NULL GROUP BY metric ORDER BY metric"
    ),
    regimes = query(
      "SELECT regime, count(*) AS origins, count(DISTINCT id) AS subjects,
      count(*) * 1.0 / sum(count(*)) OVER () AS occupancy FROM cohort_regimes GROUP BY regime ORDER BY regime"
    ),
    episodes = query(
      "SELECT regime, count(*) AS episodes, sum(minutes)/5 AS origins,
      avg(minutes) AS mean_minutes, median(minutes) AS median_minutes,
      quantile_cont(minutes, 0.9) AS p90_minutes, max(minutes) AS max_minutes,
      count(*) FILTER (WHERE left_censored) AS left_censored,
      count(*) FILTER (WHERE right_censored) AS right_censored FROM cohort_episodes GROUP BY regime ORDER BY regime"
    )
  )
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(output_dir, paste0(names(results), ".csv"))
  for (i in seq_along(files)) {
    utils::write.csv(results[[i]], files[[i]], row.names = FALSE, na = "")
  }
  files
}
