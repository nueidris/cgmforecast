replacebg_anchor_epoch <- function() {
  1420070400.0 # 2015-01-01 00:00:00 UTC (MetaboNet Day-0 anchor for ReplaceBG)
}

replacebg_extract_members <- function(zip_path, exdir) {
  required <- c(
    roster = "Data Tables/HPtRoster.txt",
    insulin = "Data Tables/HInsulin.txt",
    uploads = "Data Tables/HDeviceUploads.txt",
    cgm = "Data Tables/HDeviceCGM.txt",
    bolus = "Data Tables/HDeviceBolus.txt",
    basal = "Data Tables/HDeviceBasal.txt"
  )
  available <- utils::unzip(zip_path, list = TRUE)$Name
  missing <- setdiff(unname(required), available)
  if (length(missing)) {
    stop(
      "Missing required ReplaceBG archive members: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  utils::unzip(zip_path, files = unname(required), exdir = exdir)
  paths <- stats::setNames(file.path(exdir, unname(required)), names(required))
  if (any(!file.exists(paths))) {
    stop("Could not extract all required ReplaceBG tables", call. = FALSE)
  }
  paths
}

replacebg_classify_formulations <- function(insulin_df, train_ids_df) {
  std_rapid <- c("Novolog (Aspart)", "Humalog (Lispro)", "Apidra (Glulisine)")
  ins <- as.data.frame(insulin_df, stringsAsFactors = FALSE)
  ins$id <- as.character(ins$PtID)
  ins <- ins[ins$id %in% train_ids_df$id, , drop = FALSE]
  split_ins <- split(ins, ins$id)
  agg_rows <- lapply(names(split_ins), function(pid) {
    sub <- split_ins[[pid]]
    is_pump <- sub$InsRoute == "Pump"
    pump_vals <- sort(unique(sub$InsName[is_pump]))
    nonpump_vals <- sort(unique(sub$InsName[!is_pump]))
    data.frame(
      id = pid,
      pump_ins = paste(pump_vals, collapse = " + "),
      n_pump_ins = length(pump_vals),
      all_pump_std_rapid = length(pump_vals) > 0L &&
        all(pump_vals %in% std_rapid),
      has_nonpump_inj = any(!is_pump),
      nonpump_ins = paste(nonpump_vals, collapse = " + "),
      any_stop_dt = any(!is.na(sub$InsTypeStopDtDaysFromEnroll)),
      stringsAsFactors = FALSE
    )
  })
  agg <- if (length(agg_rows)) {
    as.data.frame(data.table::rbindlist(agg_rows))
  } else {
    data.frame(
      id = character(),
      pump_ins = character(),
      n_pump_ins = integer(),
      all_pump_std_rapid = logical(),
      has_nonpump_inj = logical(),
      nonpump_ins = character(),
      any_stop_dt = logical(),
      stringsAsFactors = FALSE
    )
  }
  merged <- merge(train_ids_df, agg, by = "id", all.x = TRUE, sort = FALSE)
  bad_pump <- is.na(merged$n_pump_ins) |
    merged$n_pump_ins == 0L |
    !merged$all_pump_std_rapid
  merged$formulation_status <- ifelse(
    bad_pump,
    "other_or_missing",
    ifelse(
      merged$has_nonpump_inj,
      "concurrent_nonpump_injection",
      ifelse(
        merged$n_pump_ins == 1L,
        "pure_std_rapid_pump",
        "switched_std_rapid_pump"
      )
    )
  )
  merged$formulation_certified <- merged$formulation_status ==
    "pure_std_rapid_pump" &
    !is.na(merged$local_ins) &
    merged$local_ins == merged$pump_ins
  merged
}

replacebg_alignment_scores <- function(connection) {
  DBI::dbGetQuery(
    connection,
    "
    WITH rules(rule) AS (VALUES
      ('exact'), ('floor'), ('nearest'), ('ceiling'), ('right_endpoint')
    ),
    candidates AS (
      SELECT DISTINCT rule, id, glucose,
        CASE rule
          WHEN 'exact' THEN sec
          WHEN 'floor' THEN floor(sec / 300.0) * 300.0
          WHEN 'nearest' THEN round(sec / 300.0) * 300.0
          WHEN 'ceiling' THEN ceil(sec / 300.0) * 300.0
          WHEN 'right_endpoint' THEN (floor(sec / 300.0) + 1.0) * 300.0
        END AS tick
      FROM raw_cgm CROSS JOIN rules
      WHERE isfinite(glucose) AND glucose > 0
    ),
    available AS (
      SELECT id, tick, glucose,
        CAST(floor(tick / 86400.0) AS BIGINT) % 2 AS panel
      FROM training_grid
      WHERE isfinite(glucose) AND glucose > 0
    ),
    denominators AS (
      SELECT panel, count(*) AS available_ticks FROM available GROUP BY 1
    ),
    counts AS (
      SELECT c.rule, a.panel, count(*) AS equal_ticks,
        count(DISTINCT a.id) AS matched_subjects
      FROM available a
      JOIN candidates c ON a.id = c.id AND a.tick = c.tick AND a.glucose = c.glucose
      GROUP BY 1, 2
    )
    SELECT r.rule, d.panel, d.available_ticks,
      coalesce(c.equal_ticks, 0) AS equal_ticks,
      coalesce(c.matched_subjects, 0) AS matched_subjects
    FROM rules r
    CROSS JOIN denominators d
    LEFT JOIN counts c ON c.rule = r.rule AND c.panel = d.panel
    ORDER BY r.rule, d.panel
  "
  )
}

replacebg_classify <- function(connection) {
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE raw_cgm_bins AS
    SELECT id, (floor(sec / 300.0) + 1.0) * 300.0 AS tick,
      count(*) AS n_raw, count(DISTINCT sec) AS n_clock,
      count(DISTINCT glucose) FILTER (WHERE isfinite(glucose)) AS n_value,
      min(sec) AS sec, min(glucose) AS glucose
    FROM raw_cgm GROUP BY 1, 2
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE basal_gaps AS
    WITH ordered AS (
      SELECT id, sec AS s1, dur_sec,
        lead(sec) OVER (PARTITION BY id ORDER BY sec, dur_sec) AS next_s1
      FROM raw_basal
      WHERE isfinite(sec)
    )
    SELECT id, s1 + greatest(coalesce(dur_sec, 0.0), 0.0) AS u1, next_s1 AS u2
    FROM ordered
    WHERE next_s1 IS NOT NULL
      AND next_s1 > s1 + greatest(coalesce(dur_sec, 0.0), 0.0) + 300.0
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE basal_span AS
    SELECT id, min(sec) AS min_s,
      max(sec + greatest(coalesce(dur_sec, 0.0), 0.0)) AS max_s
    FROM raw_basal
    WHERE isfinite(sec)
    GROUP BY id
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE ext_windows AS
    SELECT id,
      (floor(sec / 300.0) + 1.0) * 300.0 AS w_start,
      (floor((sec + greatest(coalesce(dur_sec, 0.0), 0.0)) / 300.0) + 1.0) * 300.0
        AS w_end
    FROM raw_bolus
    WHERE isfinite(sec) AND (ext_u > 0 OR BolusType IN ('square', 'dual/square', 'Combination'))
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE compared AS
    SELECT t.id, t.tick, t.glucose, t.bolus AS local_bolus, t.basal AS local_basal,
      t.on_grid, t.local_rows,
      b.n_raw, b.n_clock, b.n_value, t.tick - b.sec AS alignment_seconds,
      coalesce(f.formulation_certified, FALSE) AS formulation_certified,
      (s.min_s IS NOT NULL AND t.tick BETWEEN s.min_s AND s.max_s AND NOT EXISTS (
        SELECT 1 FROM basal_gaps g
        WHERE g.id = t.id AND t.tick > g.u1 + 300.0 AND t.tick < g.u2 - 300.0
      )) AS raw_basal_covered,
      EXISTS (
        SELECT 1 FROM ext_windows e
        WHERE e.id = t.id AND t.tick >= e.w_start AND t.tick <= e.w_end
      ) AS in_ext_window,
      CASE
        WHEN t.id IS NULL OR t.tick IS NULL THEN 'invalid_local_key'
        WHEN t.local_rows > 1 THEN 'duplicate_local_tick'
        WHEN t.glucose IS NULL THEN 'missing_local_glucose'
        WHEN NOT isfinite(t.glucose) OR t.glucose <= 0 THEN 'invalid_local_glucose'
        WHEN NOT t.on_grid THEN 'off_grid_local'
        WHEN b.n_raw IS NULL THEN 'no_source_record'
        WHEN b.n_raw > 1 AND b.n_value = 1 AND isfinite(b.glucose)
          AND t.glucose = b.glucose THEN 'multi_raw_equal_value'
        WHEN b.n_raw > 1 THEN 'ambiguous_source_bin'
        WHEN b.glucose IS NULL OR NOT isfinite(b.glucose) OR b.glucose <= 0
          THEN 'invalid_source_glucose'
        WHEN t.glucose = b.glucose THEN 'matched_unique_cgm'
        WHEN (b.glucose = 39 AND t.glucose = 40)
          OR (b.glucose = 401 AND t.glucose = 400) THEN 'boundary_clipped_39_401'
        ELSE 'different_value'
      END AS outcome
    FROM training t
    LEFT JOIN raw_cgm_bins b ON b.id = t.id AND b.tick = t.tick
    LEFT JOIN formulations f ON f.id = t.id
    LEFT JOIN basal_span s ON s.id = t.id
  "
  )
}

replacebg_aggregate <- function(connection, alignment, formulations) {
  query <- function(sql) DBI::dbGetQuery(connection, sql)
  outcomes <- query(
    "
    SELECT outcome, count(*) AS train_rows, count(DISTINCT id) AS subjects,
      count(*) FILTER (WHERE NOT on_grid) AS off_grid_local_rows,
      count(*) FILTER (WHERE local_rows > 1) AS local_collision_rows,
      count(*) FILTER (WHERE n_raw > 1) AS source_collision_rows,
      count(*) FILTER (WHERE n_value > 1) AS source_discordant_value_rows,
      min(alignment_seconds) AS min_alignment_seconds,
      max(alignment_seconds) AS max_alignment_seconds
    FROM compared GROUP BY 1 ORDER BY 2 DESC, 1
  "
  )
  form_df <- formulations
  form_df$local_ins <- ifelse(
    is.na(form_df$local_ins),
    "(NULL)",
    form_df$local_ins
  )
  form_df$pump_ins <- ifelse(is.na(form_df$pump_ins), "", form_df$pump_ins)
  form_df$nonpump_ins <- ifelse(
    is.na(form_df$nonpump_ins),
    "",
    form_df$nonpump_ins
  )
  form_tbl <- stats::aggregate(
    id ~ formulation_status +
      formulation_certified +
      local_ins +
      pump_ins +
      nonpump_ins,
    data = form_df,
    FUN = length
  )
  names(form_tbl)[names(form_tbl) == "id"] <- "subjects"
  form_tbl <- form_tbl[order(-form_tbl$subjects), , drop = FALSE]

  bolus_types <- query(
    "
    WITH b_bin AS (
      SELECT id, BolusType, (floor(sec / 300.0) + 1.0) * 300.0 AS tick,
        sum(norm_u) AS sum_norm, sum(ext_u) AS sum_ext,
        sum(norm_u + ext_u) AS sum_tot, count(*) AS n_events
      FROM raw_bolus WHERE isfinite(sec)
      GROUP BY 1, 2, 3
    )
    SELECT b.BolusType AS bolus_type,
      count(*) AS joined_bins,
      sum(b.n_events) AS raw_events_in_train,
      count(*) FILTER (WHERE abs(t.bolus - b.sum_tot) < 1e-4) AS exact_total_match,
      count(*) FILTER (WHERE abs(t.bolus - b.sum_norm) < 1e-4) AS exact_normal_match,
      count(*) FILTER (WHERE t.bolus IS NULL) AS local_null_bins,
      count(*) FILTER (WHERE t.bolus = 0) AS local_zero_bins
    FROM b_bin b
    JOIN training t ON t.id = b.id AND t.tick = b.tick
    GROUP BY 1 ORDER BY 2 DESC
  "
  )
  bolus_mass <- query(
    "
    WITH t_rng AS (
      SELECT id, min(tick) - 300.0 AS tmin, max(tick) AS tmax,
        sum(bolus) AS local_sum_u
      FROM training GROUP BY id
    ),
    r_sum AS (
      SELECT b.id, sum(b.norm_u + b.ext_u) AS raw_tot_u
      FROM raw_bolus b JOIN t_rng r ON b.id = r.id
      WHERE isfinite(b.sec) AND b.sec >= r.tmin AND b.sec <= r.tmax
      GROUP BY b.id
    )
    SELECT 'mass_conservation' AS bolus_type,
      count(*) AS joined_bins,
      count(*) FILTER (WHERE abs(t.local_sum_u - coalesce(r.raw_tot_u, 0))
        / nullif(r.raw_tot_u, 0) < 0.02) AS raw_events_in_train,
      round(median(t.local_sum_u / nullif(r.raw_tot_u, 0)), 6) AS exact_total_match,
      round(quantile_cont(t.local_sum_u / nullif(r.raw_tot_u, 0), 0.1), 6)
        AS exact_normal_match,
      round(quantile_cont(t.local_sum_u / nullif(r.raw_tot_u, 0), 0.9), 6)
        AS local_null_bins,
      round(median(abs(t.local_sum_u - coalesce(r.raw_tot_u, 0))), 6)
        AS local_zero_bins
    FROM t_rng t LEFT JOIN r_sum r ON t.id = r.id
  "
  )
  bolus <- rbind(bolus_types, bolus_mass)

  coverage <- query(
    "
    SELECT
      CASE
        WHEN local_bolus IS NULL THEN 'missing'
        WHEN NOT isfinite(local_bolus) THEN 'nonfinite'
        WHEN local_bolus < 0 THEN 'negative'
        WHEN local_bolus = 0 THEN 'zero'
        ELSE 'positive'
      END AS local_bolus_state,
      count(*) AS unique_cgm_rows,
      count(*) FILTER (WHERE local_basal IS NOT NULL) AS local_basal_nonnull,
      count(*) FILTER (WHERE raw_basal_covered) AS raw_basal_covered,
      count(*) FILTER (WHERE local_basal IS NOT NULL AND raw_basal_covered)
        AS both_basal_covered,
      count(*) FILTER (WHERE formulation_certified) AS formulation_certified_rows,
      count(*) FILTER (WHERE in_ext_window) AS in_ext_window_rows
    FROM compared
    WHERE outcome = 'matched_unique_cgm'
    GROUP BY 1 ORDER BY 2 DESC
  "
  )

  origins <- query(
    "
    WITH tiers AS (
      SELECT 'cgm_only_unique' AS tier, id, tick
      FROM compared
      WHERE outcome = 'matched_unique_cgm'
      UNION ALL
      SELECT 'paired_certified' AS tier, id, tick
      FROM compared
      WHERE outcome = 'matched_unique_cgm'
        AND formulation_certified
        AND local_bolus IS NOT NULL AND isfinite(local_bolus) AND local_bolus >= 0
        AND (local_bolus > 0 OR (local_bolus = 0 AND local_basal IS NOT NULL AND raw_basal_covered))
      UNION ALL
      SELECT 'paired_certified_no_ext' AS tier, id, tick
      FROM compared
      WHERE outcome = 'matched_unique_cgm'
        AND formulation_certified
        AND NOT in_ext_window
        AND local_bolus IS NOT NULL AND isfinite(local_bolus) AND local_bolus >= 0
        AND (local_bolus > 0 OR (local_bolus = 0 AND local_basal IS NOT NULL AND raw_basal_covered))
    ),
    grouped AS (
      SELECT tier, id, tick,
        tick - 300.0 * row_number() OVER (PARTITION BY tier, id ORDER BY tick) AS run
      FROM tiers
    ),
    runs AS (
      SELECT tier, id, count(*) AS ticks FROM grouped GROUP BY tier, id, run
    )
    SELECT tier,
      count(DISTINCT id) AS subjects,
      count(*) AS runs,
      coalesce(sum(ticks), 0) AS linked_ticks,
      round(coalesce(sum(ticks), 0) / 105192.0, 2) AS patient_years,
      coalesce(sum(greatest(ticks - 23, 0)), 0) AS origins_1h_hist,
      coalesce(sum(greatest(ticks - 47, 0)), 0) AS origins_3h_hist,
      coalesce(sum(greatest(ticks - 59, 0)), 0) AS origins_4h_hist,
      coalesce(sum(greatest(ticks - 71, 0)), 0) AS origins_5h_hist,
      round(coalesce(sum(greatest(ticks - 47, 0)), 0) / 105192.0, 2) AS py_origins_3h,
      round(coalesce(sum(greatest(ticks - 59, 0)), 0) / 105192.0, 2) AS py_origins_4h,
      round(coalesce(sum(greatest(ticks - 71, 0)), 0) / 105192.0, 2) AS py_origins_5h
    FROM runs
    GROUP BY tier
    ORDER BY linked_ticks DESC
  "
  )

  list(
    alignment = alignment,
    outcomes = outcomes,
    formulations = form_tbl,
    bolus = bolus,
    coverage = coverage,
    origins = origins
  )
}

replacebg_run <- function(
  source_path,
  train_path,
  output_dir = NULL,
  expected_source_sha256 = NULL,
  participant_ids = NULL,
  n_participants = 2L,
  extract = FALSE,
  history_steps = 60L,
  cohort_audit = FALSE
) {
  paths <- c(source_path, train_path)
  if (any(!file.exists(paths))) {
    stop(
      "ReplaceBG ZIP and official training Parquet are required",
      call. = FALSE
    )
  }
  paths <- normalizePath(paths, mustWork = TRUE)
  sha256 <- azt1d_sha256(paths)
  if (anyNA(sha256) || any(!grepl("^[a-f0-9]{64}$", sha256))) {
    stop("Could not fingerprint the ReplaceBG audit inputs", call. = FALSE)
  }
  if (
    !is.null(expected_source_sha256) &&
      !identical(sha256[[1L]], expected_source_sha256)
  ) {
    stop("ReplaceBG ZIP does not match the expected SHA-256", call. = FALSE)
  }

  directory <- tempfile("replacebg-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  extracted <- replacebg_extract_members(paths[[1L]], directory)

  connection <- DBI::dbConnect(
    duckdb::duckdb(shared_home = FALSE),
    config = list(threads = 4)
  )
  on.exit(DBI::dbDisconnect(connection, shutdown = TRUE), add = TRUE)

  train_file <- DBI::dbQuoteString(connection, paths[[2L]])
  DBI::dbExecute(
    connection,
    paste(
      "CREATE TEMP VIEW input AS SELECT id, date, CGM, bolus, basal,",
      "insulin_type_bolus, is_test FROM read_parquet(",
      train_file,
      ") WHERE source_file = 'ReplaceBG'"
    )
  )
  status <- DBI::dbGetQuery(
    connection,
    "
    SELECT count(*) AS rows,
      count(*) FILTER (WHERE is_test IS DISTINCT FROM FALSE) AS nontrain
    FROM input
  "
  )
  if (status$rows == 0 || status$nontrain > 0) {
    stop(
      "Expected nonempty ReplaceBG records from training only",
      call. = FALSE
    )
  }
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE training AS
    SELECT CAST(id AS VARCHAR) AS id,
      epoch_ns(date) / 1000000000.0 AS tick,
      epoch_ns(date) % 300000000000 = 0 AS on_grid,
      CGM AS glucose, bolus, basal, insulin_type_bolus,
      count(*) OVER (PARTITION BY id, date) AS local_rows
    FROM input
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP VIEW training_grid AS
    SELECT * FROM training
    WHERE on_grid AND local_rows = 1 AND id IS NOT NULL
  "
  )

  anchor <- replacebg_anchor_epoch()
  cgm_q <- DBI::dbQuoteString(connection, extracted[["cgm"]])
  bolus_q <- DBI::dbQuoteString(connection, extracted[["bolus"]])
  basal_q <- DBI::dbQuoteString(connection, extracted[["basal"]])
  uploads_q <- DBI::dbQuoteString(connection, extracted[["uploads"]])

  DBI::dbExecute(
    connection,
    sprintf(
      "CREATE TEMP TABLE pump_uploads AS
     SELECT DISTINCT CAST(PtId AS VARCHAR) AS id, RecID AS upload_id
     FROM read_csv(%s, delim = '|', header = true)
     WHERE list_contains(str_split(lower(DeviceType), ','), 'insulin-pump')",
      uploads_q
    )
  )

  DBI::dbExecute(
    connection,
    sprintf(
      "
      CREATE TEMP TABLE raw_cgm AS
      SELECT CAST(PtID AS VARCHAR) AS id,
        CAST(GlucoseValue AS DOUBLE) AS glucose,
        %.1f + CAST(DeviceDtTmDaysFromEnroll AS DOUBLE) * 86400.0 +
          extract('hour' FROM CAST(DeviceTm AS TIME)) * 3600.0 +
          extract('minute' FROM CAST(DeviceTm AS TIME)) * 60.0 +
          extract('second' FROM CAST(DeviceTm AS TIME)) AS sec
      FROM read_csv(%s, delim = '|', header = true, auto_detect = true)
      WHERE RecordType = 'CGM'
        AND DeviceDtTmDaysFromEnroll IS NOT NULL AND DeviceTm IS NOT NULL
    ",
      anchor,
      cgm_q
    )
  )
  DBI::dbExecute(
    connection,
    sprintf(
      "
      CREATE TEMP TABLE raw_bolus AS
      SELECT CAST(PtID AS VARCHAR) AS id,
        ParentHDeviceUploadsID AS upload_id,
        BolusType,
        Normal IS NOT NULL AS normal_recorded,
        coalesce(CAST(Normal AS DOUBLE), 0.0) AS norm_u,
        coalesce(CAST(Extended AS DOUBLE), 0.0) AS ext_u,
        CASE
          WHEN BolusType IN ('square', 'dual/square')
            THEN CAST(Duration AS DOUBLE) / 1000.0
          WHEN BolusType = 'Combination'
            THEN CAST(Duration AS DOUBLE) * 60.0
          ELSE 0.0
        END AS dur_sec,
        %.1f + CAST(DeviceDtTmDaysFromEnroll AS DOUBLE) * 86400.0 +
          extract('hour' FROM CAST(DeviceTm AS TIME)) * 3600.0 +
          extract('minute' FROM CAST(DeviceTm AS TIME)) * 60.0 +
          extract('second' FROM CAST(DeviceTm AS TIME)) AS sec
      FROM read_csv(%s, delim = '|', header = true, auto_detect = true)
      WHERE DeviceDtTmDaysFromEnroll IS NOT NULL AND DeviceTm IS NOT NULL
    ",
      anchor,
      bolus_q
    )
  )
  DBI::dbExecute(
    connection,
    sprintf(
      "
      CREATE TEMP TABLE raw_basal AS
      SELECT CAST(PtID AS VARCHAR) AS id,
        ParentHDeviceUploadsID AS upload_id,
        CAST(Duration AS DOUBLE) / 1000.0 AS dur_sec,
        %.1f + CAST(DeviceDtTmDaysFromEnroll AS DOUBLE) * 86400.0 +
          extract('hour' FROM CAST(DeviceTm AS TIME)) * 3600.0 +
          extract('minute' FROM CAST(DeviceTm AS TIME)) * 60.0 +
          extract('second' FROM CAST(DeviceTm AS TIME)) AS sec
      FROM read_csv(%s, delim = '|', header = true, auto_detect = true)
      WHERE DeviceDtTmDaysFromEnroll IS NOT NULL AND DeviceTm IS NOT NULL
    ",
      anchor,
      basal_q
    )
  )

  train_ids <- DBI::dbGetQuery(
    connection,
    "
    SELECT id,
      string_agg(DISTINCT insulin_type_bolus, '; ') AS local_ins
    FROM training GROUP BY id
  "
  )
  insulin_raw <- data.table::fread(extracted[["insulin"]], sep = "|")
  formulations <- replacebg_classify_formulations(insulin_raw, train_ids)
  duckdb::duckdb_register(connection, "formulations", formulations)

  alignment <- replacebg_alignment_scores(connection)
  replacebg_classify(connection)
  if (cohort_audit) {
    evidence <- replacebg_pump_coverage(connection)
    replacebg_eligible_dose_view(connection)
    return(summarize_replacebg_cohort(
      connection,
      output_dir,
      paths,
      sha256,
      evidence
    ))
  }
  if (extract) {
    evidence <- replacebg_pump_coverage(connection)
    result <- replacebg_extract_eligible(
      connection,
      participant_ids,
      n_participants
    )
    attr(result, "audit") <- list(
      files = data.frame(
        role = c("source_release", "metabonet_train"),
        filename = basename(paths),
        bytes = unname(file.info(paths)$size),
        sha256 = sha256
      ),
      origins_full_bin = evidence$origins_full_bin,
      full_cohort_paired = replacebg_count_paired_origins(
        connection,
        history_steps
      )
    )
    return(result)
  }
  aggregates <- c(
    list(
      files = data.frame(
        role = c("source_release", "metabonet_train"),
        filename = basename(paths),
        bytes = unname(file.info(paths)$size),
        sha256 = sha256
      )
    ),
    replacebg_aggregate(connection, alignment, formulations),
    replacebg_pump_coverage(connection)
  )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(
    output_dir,
    paste0("replacebg_", names(aggregates), ".csv")
  )
  for (index in seq_along(files)) {
    utils::write.csv(
      aggregates[[index]],
      files[[index]],
      row.names = FALSE,
      na = ""
    )
  }
  files
}

#' Crosswalk the public ReplaceBG release to MetaboNet training
#'
#' @param source_path Path to the ReplaceBG public ZIP archive.
#' @param train_path Path to the official MetaboNet training Parquet file.
#' @param output_dir Directory for aggregate CSV outputs.
#' @param expected_source_sha256 Expected ZIP SHA-256 hash, or `NULL` for fixtures.
#' @return Character vector of written aggregate CSV paths. No participant-level
#'   records or crosswalk tables are written.
#' @details ReplaceBG dates are relative days from enrollment anchored at
#'   `2015-01-01 00:00:00` in MetaboNet. The primary rule maps raw timestamps to
#'   the right endpoint of their five-minute bin, `(floor(sec / 300) + 1) * 300`.
#'   Historical paired tier names identify a basal-telemetry screen. The
#'   additional full-bin outputs require contiguous actual basal duration
#'   from a named pump upload and reconcile normal boluses by bin. They
#'   describe recording evidence. The export has no bolus completeness flag.
#'   Formulation verification requires a single
#'   standard rapid-acting pump analog in `HInsulin.txt` matching MetaboNet
#'   without concurrent non-pump injections or multi-analog switching.
#' @export
audit_replacebg <- function(
  source_path,
  train_path,
  output_dir,
  expected_source_sha256 = NULL
) {
  replacebg_run(source_path, train_path, output_dir, expected_source_sha256)
}

# A recorded zero is conditional on available ledger and full-bin evidence;
# it does not establish that the device export contains every event.
extract_replacebg_training <- function(
  source_path,
  train_path,
  participant_ids = NULL,
  n_participants = 2L,
  expected_source_sha256 = NULL,
  history_steps = 60L
) {
  if (
    !is.null(participant_ids) &&
      (!is.character(participant_ids) ||
        !length(participant_ids) ||
        anyNA(participant_ids) ||
        any(!nzchar(participant_ids)) ||
        anyDuplicated(participant_ids))
  ) {
    stop("participant_ids must be distinct nonempty strings", call. = FALSE)
  }
  if (
    length(n_participants) != 1L ||
      !is.numeric(n_participants) ||
      is.na(n_participants) ||
      !is.finite(n_participants) ||
      n_participants < 1 ||
      n_participants != floor(n_participants)
  ) {
    stop("n_participants must be a positive integer", call. = FALSE)
  }
  replacebg_run(
    source_path,
    train_path,
    expected_source_sha256 = expected_source_sha256,
    participant_ids = participant_ids,
    n_participants = n_participants,
    extract = TRUE,
    history_steps = history_steps
  )
}
