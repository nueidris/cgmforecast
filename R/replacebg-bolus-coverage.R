# Evidence for whole-bin basal telemetry from a single linked pump upload.
# A successful upload link does not contain a device-history completeness flag.
replacebg_pump_coverage <- function(connection) {
  query <- function(sql) DBI::dbGetQuery(connection, sql)
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE pump_covered_bins AS
    WITH spans AS (
      SELECT id, min(tick) AS lo, max(tick) AS hi FROM training GROUP BY id
    ), records AS (
      SELECT DISTINCT b.id, b.upload_id, b.sec, b.sec + b.dur_sec AS finish
      FROM raw_basal b JOIN pump_uploads u USING (id, upload_id)
      WHERE isfinite(b.sec) AND isfinite(b.dur_sec) AND b.dur_sec > 0
    ), prior_bounds AS (
      SELECT *, max(finish) OVER (
        PARTITION BY id, upload_id ORDER BY sec, finish
        ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
      ) AS prior_finish
      FROM records
    ), islands AS (
      SELECT *, count(*) FILTER (WHERE prior_finish IS NULL OR sec > prior_finish)
        OVER (PARTITION BY id, upload_id ORDER BY sec, finish
          ROWS UNBOUNDED PRECEDING) AS episode
      FROM prior_bounds
    ), coverage AS (
      SELECT id, min(sec) AS start_at, max(finish) AS end_at
      FROM islands GROUP BY id, upload_id, episode
    ), bounds AS (
      SELECT c.id, greatest(ceil((c.start_at + 300) / 300), ceil(s.lo / 300)) * 300 AS lo,
        least(floor(c.end_at / 300), floor(s.hi / 300)) * 300 AS hi
      FROM coverage c JOIN spans s USING (id)
    )
    SELECT DISTINCT id, tick
    FROM bounds, LATERAL range(CAST(lo AS BIGINT), CAST(hi + 300 AS BIGINT), 300) t(tick)
    "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE pump_bolus_checks AS
    WITH doses AS (
      SELECT b.id, (floor(b.sec / 300) + 1) * 300 AS tick,
        sum(b.norm_u) AS normal_u,
        bool_and(u.upload_id IS NOT NULL) AS linked_pump,
        bool_and(coalesce(lower(b.BolusType) = 'normal', false)
          AND b.normal_recorded AND isfinite(b.norm_u) AND b.norm_u >= 0
          AND b.ext_u = 0.0) AS only_normal
      FROM raw_bolus b LEFT JOIN pump_uploads u USING (id, upload_id)
      WHERE isfinite(b.sec)
      GROUP BY 1, 2
    )
    SELECT c.id, c.tick, c.local_bolus, c.local_basal,
      c.raw_basal_covered AS prior_basal_proxy,
      p.tick IS NOT NULL AS full_pump_basal_bin,
      coalesce(d.normal_u, 0) AS normal_u,
      coalesce(d.linked_pump AND d.only_normal, d.tick IS NULL) AS clean_ledger
    FROM compared c
    LEFT JOIN pump_covered_bins p USING (id, tick)
    LEFT JOIN doses d USING (id, tick)
    WHERE outcome = 'matched_unique_cgm' AND formulation_certified AND NOT in_ext_window
    "
  )
  dose <- query(
    "
    SELECT CASE WHEN local_bolus IS NULL THEN 'missing'
      WHEN local_bolus = 0 THEN 'zero'
      WHEN isfinite(local_bolus) AND local_bolus > 0 THEN 'positive'
      ELSE 'invalid' END AS state,
      count(*) AS rows,
      count(*) FILTER (WHERE local_basal IS NOT NULL AND prior_basal_proxy) AS prior_basal_proxy,
      count(*) FILTER (WHERE local_basal IS NOT NULL AND full_pump_basal_bin) AS full_basal_bin,
      count(*) FILTER (WHERE clean_ledger AND isfinite(local_bolus)
        AND abs(local_bolus - normal_u) < 1e-4) AS matching_normal_ledger,
      count(*) FILTER (WHERE clean_ledger AND local_bolus = 0 AND normal_u > 0) AS local_zero_raw_positive,
      count(*) FILTER (WHERE clean_ledger AND isfinite(local_bolus)
        AND local_bolus >= 0 AND abs(local_bolus - normal_u) < 1e-4
        AND full_pump_basal_bin AND local_basal IS NOT NULL) AS matching_with_full_basal
    FROM pump_bolus_checks GROUP BY 1 ORDER BY 1
  "
  )
  origins <- query(
    "
    WITH ticks AS (
      SELECT id, tick, tick - 300 * row_number() OVER (PARTITION BY id ORDER BY tick) AS island
      FROM pump_bolus_checks
      WHERE clean_ledger AND isfinite(local_bolus) AND local_bolus >= 0
        AND abs(local_bolus - normal_u) < 1e-4
        AND full_pump_basal_bin AND local_basal IS NOT NULL
    ), runs AS (
      SELECT id, count(*) AS n FROM ticks GROUP BY id, island
    )
    SELECT count(DISTINCT id) AS subjects, sum(n) AS ticks,
      sum(greatest(n - 47, 0)) AS origins_3h_hist,
      sum(greatest(n - 59, 0)) AS origins_4h_hist,
      sum(greatest(n - 71, 0)) AS origins_5h_hist
    FROM runs
  "
  )
  list(bolus_full_bin = dose, origins_full_bin = origins)
}

replacebg_eligible_dose_view <- function(connection) {
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP VIEW eligible_pump_bins AS
    SELECT id, tick, local_bolus
    FROM pump_bolus_checks
    WHERE clean_ledger AND isfinite(local_bolus) AND local_bolus >= 0
      AND abs(local_bolus - normal_u) < 1e-4
      AND full_pump_basal_bin AND local_basal IS NOT NULL
    "
  )
}

# Select complete eligible trajectories without creating individual-level files.
replacebg_extract_eligible <- function(
  connection,
  participant_ids,
  n_participants
) {
  replacebg_eligible_dose_view(connection)
  available <- DBI::dbGetQuery(
    connection,
    "SELECT DISTINCT id FROM eligible_pump_bins ORDER BY id"
  )$id
  if (is.null(participant_ids)) {
    participant_ids <- utils::head(available, n_participants)
  } else if (any(!participant_ids %in% available)) {
    stop("Requested participant has no eligible training rows", call. = FALSE)
  }
  if (!length(participant_ids)) {
    stop("No eligible ReplaceBG training participants", call. = FALSE)
  }
  ids <- paste(DBI::dbQuoteString(connection, participant_ids), collapse = ", ")
  result <- DBI::dbGetQuery(
    connection,
    paste0(
      "SELECT 'ReplaceBG' AS dataset, c.id AS participant_id, ",
      "'train' AS official_partition, c.tick, c.glucose AS glucose_mg_dl, ",
      "5.0 AS native_cgm_interval_minutes, ",
      "'native_observed' AS glucose_provenance, ",
      "e.local_bolus AS rapid_insulin_units, ",
      "CASE WHEN e.tick IS NULL THEN 'missing' ELSE 'recorded' END ",
      "AS rapid_insulin_provenance ",
      "FROM compared c LEFT JOIN eligible_pump_bins e USING (id, tick) ",
      "WHERE c.outcome = 'matched_unique_cgm' ",
      "AND c.formulation_certified AND c.id IN (",
      ids,
      ") ",
      "ORDER BY c.id, c.tick"
    )
  )
  result$timestamp <- as.POSIXct(result$tick, origin = "1970-01-01", tz = "UTC")
  result$tick <- NULL
  result[c(
    "dataset",
    "participant_id",
    "official_partition",
    "timestamp",
    "glucose_mg_dl",
    "native_cgm_interval_minutes",
    "glucose_provenance",
    "rapid_insulin_units",
    "rapid_insulin_provenance"
  )]
}


# Count origins on uninterrupted glucose runs without imposing bolus
# eligibility on the future targets. Every eligible dose bin has native CGM.
replacebg_count_paired_origins <- function(connection, history_steps) {
  check_step_count(history_steps, "history_steps", 1L)
  DBI::dbGetQuery(
    connection,
    sprintf(
      "
    WITH glucose_ticks AS (
      SELECT id, tick, tick - 300 * row_number() OVER (PARTITION BY id ORDER BY tick) AS run
      FROM compared WHERE outcome = 'matched_unique_cgm' AND formulation_certified
    ), glucose_runs AS (
      SELECT id, min(tick) AS lo, max(tick) AS hi, count(*) AS n
      FROM glucose_ticks GROUP BY id, run
    ), dose_ticks AS (
      SELECT id, tick, tick - 300 * row_number() OVER (PARTITION BY id ORDER BY tick) AS run
      FROM eligible_pump_bins
    ), dose_runs AS (
      SELECT id, min(tick) AS lo, max(tick) AS hi, count(*) AS n
      FROM dose_ticks GROUP BY id, run
    ), paired AS (
      SELECT d.id, greatest(0,
        floor((least(d.hi, g.hi - 3600) - d.lo) / 300) - %d + 2) AS origins
      FROM dose_runs d JOIN glucose_runs g
        ON d.id = g.id AND d.lo BETWEEN g.lo AND g.hi
    )
    SELECT (SELECT count(DISTINCT id) FROM glucose_runs) AS matched_subjects,
      (SELECT coalesce(sum(n), 0) FROM glucose_runs) AS native_glucose_ticks,
      (SELECT coalesce(sum(n), 0) FROM dose_runs) AS recorded_dose_ticks,
      count(DISTINCT id) FILTER (WHERE origins > 0) AS paired_subjects,
      coalesce(sum(origins), 0) AS paired_origins
    FROM paired
  ",
      history_steps
    )
  )
}
