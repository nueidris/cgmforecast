dclp3_read_pipe_table <- function(path) {
  con <- file(path, "rb")
  bom <- readBin(con, "raw", n = 2L)
  close(con)
  if (
    length(bom) == 2L && bom[[1L]] == as.raw(0xff) && bom[[2L]] == as.raw(0xfe)
  ) {
    raw_bytes <- readBin(path, "raw", n = file.info(path)$size)
    text <- iconv(list(raw_bytes[-c(1L, 2L)]), from = "UTF-16LE", to = "UTF-8")
    return(data.table::fread(text = text, sep = "|"))
  }
  data.table::fread(path, sep = "|")
}

dclp3_extract_members <- function(zip_path, exdir) {
  required <- c(
    roster = "Data Files/PtRoster_a.txt",
    insulin = "Data Files/Insulin_a.txt",
    cgm = "Data Files/Pump_CGMGlucoseValue.txt",
    bolus = "Data Files/Pump_BolusDelivered.txt",
    basal = "Data Files/Pump_BasalRateChange.txt"
  )
  available <- utils::unzip(zip_path, list = TRUE)$Name
  missing <- setdiff(unname(required), available)
  if (length(missing)) {
    stop(
      "Missing required DCLP3 archive members: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  utils::unzip(zip_path, files = unname(required), exdir = exdir)
  paths <- stats::setNames(file.path(exdir, unname(required)), names(required))
  if (any(!file.exists(paths))) {
    stop("Could not extract all required DCLP3 tables", call. = FALSE)
  }
  paths
}

dclp3_classify_formulations <- function(insulin_df, roster_df, train_ids_df) {
  allowed_pump <- c("Humalog (Lispro)", "Novolog (Aspart)")
  ins <- as.data.frame(insulin_df, stringsAsFactors = FALSE)
  ros <- as.data.frame(roster_df, stringsAsFactors = FALSE)
  ins$id <- as.character(ins$PtID)
  ros$id <- as.character(ros$PtID)
  ros$rand_date <- as.Date(substr(as.character(ros$RandDt), 1L, 10L))
  ins <- merge(
    ins[ins$id %in% train_ids_df$id, , drop = FALSE],
    ros[, c("id", "trtGroup", "rand_date"), drop = FALSE],
    by = "id",
    all.x = TRUE,
    sort = FALSE
  )
  ins$stop_date <- as.Date(substr(
    trimws(as.character(ins$InsTypeStopDt)),
    1L,
    10L
  ))
  ins$post_rand_inj <- ins$InsRoute != "Pump" &
    (is.na(ins$stop_date) |
      is.na(ins$rand_date) |
      ins$stop_date > ins$rand_date)

  split_ins <- split(ins, ins$id)
  agg_rows <- lapply(names(split_ins), function(pid) {
    sub <- split_ins[[pid]]
    is_pump <- sub$InsRoute == "Pump"
    pump_vals <- sort(unique(sub$ParentInsulinListID[is_pump]))
    data.frame(
      id = pid,
      trt_group = paste(
        sort(unique(as.character(sub$trtGroup))),
        collapse = "; "
      ),
      pump_ins = paste(pump_vals, collapse = " + "),
      n_pump_ins = length(pump_vals),
      all_pump_allowed = length(pump_vals) > 0L &&
        all(pump_vals %in% allowed_pump),
      has_any_inj = any(!is_pump),
      has_post_rand_inj = any(sub$post_rand_inj),
      stringsAsFactors = FALSE
    )
  })
  agg <- if (length(agg_rows)) {
    as.data.frame(data.table::rbindlist(agg_rows))
  } else {
    data.frame(
      id = character(),
      trt_group = character(),
      pump_ins = character(),
      n_pump_ins = integer(),
      all_pump_allowed = logical(),
      has_any_inj = logical(),
      has_post_rand_inj = logical(),
      stringsAsFactors = FALSE
    )
  }
  merged <- merge(train_ids_df, agg, by = "id", all.x = TRUE, sort = FALSE)
  bad_pump <- is.na(merged$n_pump_ins) |
    merged$n_pump_ins == 0L |
    !merged$all_pump_allowed
  merged$formulation_status <- ifelse(
    bad_pump,
    "other_or_missing",
    ifelse(
      merged$has_post_rand_inj,
      "post_rand_injection_overlap",
      ifelse(
        merged$n_pump_ins == 1L,
        "pure_pump_lispro_or_aspart",
        "switched_pump_lispro_aspart"
      )
    )
  )
  merged$formulation_certified <- merged$formulation_status ==
    "pure_pump_lispro_or_aspart" &
    !is.na(merged$local_ins) &
    merged$local_ins == merged$pump_ins
  merged
}

dclp3_alignment_scores <- function(connection) {
  DBI::dbGetQuery(
    connection,
    "
    WITH rules(source_clock, rule) AS (VALUES
      ('dt_eff', 'exact'), ('dt_eff', 'floor'), ('dt_eff', 'nearest'),
      ('dt_eff', 'ceiling'), ('dt_eff', 'right_endpoint'),
      ('dt_raw', 'right_endpoint'), ('dt_raw', 'ceiling')
    ),
    candidates AS (
      SELECT DISTINCT source_clock, rule, id, glucose,
        CASE rule
          WHEN 'exact' THEN CASE WHEN source_clock = 'dt_eff' THEN sec_eff ELSE sec_raw END
          WHEN 'floor' THEN floor((CASE WHEN source_clock = 'dt_eff' THEN sec_eff ELSE sec_raw END) / 300.0) * 300.0
          WHEN 'nearest' THEN round((CASE WHEN source_clock = 'dt_eff' THEN sec_eff ELSE sec_raw END) / 300.0) * 300.0
          WHEN 'ceiling' THEN ceil((CASE WHEN source_clock = 'dt_eff' THEN sec_eff ELSE sec_raw END) / 300.0) * 300.0
          WHEN 'right_endpoint' THEN (floor((CASE WHEN source_clock = 'dt_eff' THEN sec_eff ELSE sec_raw END) / 300.0) + 1.0) * 300.0
        END AS tick
      FROM raw_cgm CROSS JOIN rules
      WHERE hli = 0 AND isfinite(glucose) AND glucose > 0
        AND isfinite(CASE WHEN source_clock = 'dt_eff' THEN sec_eff ELSE sec_raw END)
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
      SELECT c.source_clock, c.rule, a.panel, count(*) AS equal_ticks,
        count(DISTINCT a.id) AS matched_subjects
      FROM available a
      JOIN candidates c ON a.id = c.id AND a.tick = c.tick AND a.glucose = c.glucose
      GROUP BY 1, 2, 3
    )
    SELECT r.source_clock, r.rule, d.panel, d.available_ticks,
      coalesce(c.equal_ticks, 0) AS equal_ticks,
      coalesce(c.matched_subjects, 0) AS matched_subjects
    FROM rules r
    CROSS JOIN denominators d
    LEFT JOIN counts c ON c.source_clock = r.source_clock
      AND c.rule = r.rule AND c.panel = d.panel
    ORDER BY r.source_clock, r.rule, d.panel
  "
  )
}

dclp3_classify <- function(connection) {
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE raw_cgm_bins AS
    SELECT id, (floor(sec_eff / 300.0) + 1.0) * 300.0 AS tick,
      count(*) AS n_raw, count(DISTINCT sec_eff) AS n_clock,
      count(DISTINCT glucose) FILTER (WHERE isfinite(glucose)) AS n_value,
      min(sec_eff) AS sec_eff, min(glucose) AS glucose,
      min(hli) AS min_hli, max(hli) AS max_hli
    FROM raw_cgm WHERE isfinite(sec_eff)
    GROUP BY 1, 2
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE raw_std_bolus_bins AS
    SELECT id, (floor(sec_eff / 300.0) + 1.0) * 300.0 AS tick,
      sum(amt) AS std_amt, count(*) AS n_std
    FROM raw_bolus
    WHERE isfinite(sec_eff) AND btype = 'Standard'
    GROUP BY 1, 2
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE raw_ext_bolus_ticks AS
    SELECT DISTINCT id, (floor(sec_eff / 300.0) + 1.0) * 300.0 AS ext_tick
    FROM raw_bolus
    WHERE isfinite(sec_eff) AND btype = 'Extended' AND amt > 0
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE basal_gaps_6h AS
    WITH ordered AS (
      SELECT id, sec_eff AS s1,
        lead(sec_eff) OVER (PARTITION BY id ORDER BY sec_eff) AS s2
      FROM raw_basal WHERE isfinite(sec_eff)
    )
    SELECT id, s1, s2, (s2 - s1) / 3600.0 AS gap_hr
    FROM ordered WHERE s2 IS NOT NULL AND s2 - s1 > 21600.0
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE basal_span AS
    SELECT id, min(sec_eff) AS min_s, max(sec_eff) + 300.0 AS max_s
    FROM raw_basal WHERE isfinite(sec_eff)
    GROUP BY id
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE compared AS
    SELECT t.id, t.tick, t.glucose, t.bolus AS local_bolus, t.basal AS local_basal,
      t.on_grid, t.local_rows,
      b.n_raw, b.n_clock, b.n_value, t.tick - b.sec_eff AS alignment_seconds,
      coalesce(f.formulation_certified, FALSE) AS formulation_certified,
      (s.min_s IS NOT NULL AND t.tick BETWEEN s.min_s AND s.max_s AND NOT EXISTS (
        SELECT 1 FROM basal_gaps_6h g
        WHERE g.id = t.id AND t.tick > g.s1 + 300.0 AND t.tick < g.s2 - 300.0
      )) AS raw_basal_covered_6h,
      (
        ((coalesce(t.bolus, 0) > 0 OR coalesce(sb.std_amt, 0) > 0)
          AND (t.bolus IS NULL OR abs(t.bolus - coalesce(sb.std_amt, 0)) >= 1e-4))
        OR EXISTS (
          SELECT 1 FROM raw_ext_bolus_ticks e
          WHERE e.id = t.id AND t.tick >= e.ext_tick - 14400.0 AND t.tick <= e.ext_tick
        )
      ) AS ext_affected,
      CASE
        WHEN t.id IS NULL OR t.tick IS NULL THEN 'invalid_local_key'
        WHEN t.local_rows > 1 THEN 'duplicate_local_tick'
        WHEN t.glucose IS NULL THEN 'missing_local_glucose'
        WHEN NOT isfinite(t.glucose) OR t.glucose <= 0 THEN 'invalid_local_glucose'
        WHEN NOT t.on_grid THEN 'off_grid_local'
        WHEN b.n_raw IS NULL THEN 'no_source_record'
        WHEN b.n_raw > 1 AND b.n_value = 1 AND b.min_hli = 0 AND b.max_hli = 0
          AND isfinite(b.glucose) AND t.glucose = b.glucose THEN 'multi_raw_equal_value'
        WHEN b.n_raw > 1 THEN 'ambiguous_source_bin'
        WHEN b.min_hli = 1 AND t.glucose = 400 THEN 'matched_high_censored_400'
        WHEN b.min_hli = 2 AND t.glucose = 40 THEN 'matched_low_censored_40'
        WHEN b.min_hli <> 0 OR b.glucose IS NULL OR NOT isfinite(b.glucose) OR b.glucose <= 0
          THEN 'invalid_source_glucose'
        WHEN t.glucose = b.glucose THEN 'matched_unique_cgm'
        ELSE 'different_value'
      END AS outcome
    FROM training t
    LEFT JOIN raw_cgm_bins b ON b.id = t.id AND b.tick = t.tick
    LEFT JOIN formulations f ON f.id = t.id
    LEFT JOIN basal_span s ON s.id = t.id
    LEFT JOIN raw_std_bolus_bins sb ON sb.id = t.id AND sb.tick = t.tick
  "
  )
}

dclp3_aggregate <- function(connection, alignment, formulations) {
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
  form_df$trt_group <- ifelse(is.na(form_df$trt_group), "", form_df$trt_group)
  form_df$local_ins <- ifelse(
    is.na(form_df$local_ins),
    "(NULL)",
    form_df$local_ins
  )
  form_df$pump_ins <- ifelse(is.na(form_df$pump_ins), "", form_df$pump_ins)
  form_tbl <- stats::aggregate(
    id ~ formulation_status +
      formulation_certified +
      trt_group +
      local_ins +
      pump_ins +
      has_post_rand_inj,
    data = form_df,
    FUN = length
  )
  names(form_tbl)[names(form_tbl) == "id"] <- "subjects"
  form_tbl <- form_tbl[order(-form_tbl$subjects), , drop = FALSE]

  bolus_types <- query(
    "
    WITH b_bin AS (
      SELECT id, btype, (floor(sec_eff / 300.0) + 1.0) * 300.0 AS tick,
        sum(amt) AS sum_amt, count(*) AS n_events
      FROM raw_bolus WHERE isfinite(sec_eff)
      GROUP BY 1, 2, 3
    )
    SELECT b.btype AS bolus_type,
      count(*) AS joined_bins,
      sum(b.n_events) AS raw_events_in_train,
      count(*) FILTER (WHERE abs(t.bolus - b.sum_amt) < 1e-4) AS exact_sum_match,
      count(*) FILTER (WHERE t.bolus > 0 AND b.sum_amt > 0 AND abs(t.bolus - b.sum_amt) >= 1e-4)
        AS pos_mismatch,
      count(*) FILTER (WHERE t.bolus = 0 AND b.sum_amt > 0) AS local_zero_raw_pos,
      count(*) FILTER (WHERE t.bolus IS NULL) AS local_null_bins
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
      SELECT b.id, sum(b.amt) AS raw_tot_u
      FROM raw_bolus b JOIN t_rng r ON b.id = r.id
      WHERE isfinite(b.sec_eff) AND b.sec_eff >= r.tmin AND b.sec_eff <= r.tmax
      GROUP BY b.id
    )
    SELECT 'mass_conservation' AS bolus_type,
      count(*) AS joined_bins,
      count(*) FILTER (WHERE abs(t.local_sum_u - coalesce(r.raw_tot_u, 0))
        / nullif(r.raw_tot_u, 0) < 0.01) AS raw_events_in_train,
      round(median(t.local_sum_u / nullif(r.raw_tot_u, 0)), 6) AS exact_sum_match,
      round(quantile_cont(t.local_sum_u / nullif(r.raw_tot_u, 0), 0.1), 6) AS pos_mismatch,
      round(quantile_cont(t.local_sum_u / nullif(r.raw_tot_u, 0), 0.9), 6) AS local_zero_raw_pos,
      round(median(abs(t.local_sum_u - coalesce(r.raw_tot_u, 0))), 6) AS local_null_bins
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
      count(*) FILTER (WHERE raw_basal_covered_6h) AS raw_basal_covered_6h,
      count(*) FILTER (WHERE local_basal IS NOT NULL AND raw_basal_covered_6h)
        AS both_basal_covered,
      count(*) FILTER (WHERE formulation_certified) AS formulation_certified_rows,
      count(*) FILTER (WHERE ext_affected) AS ext_affected_rows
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
      SELECT 'paired_certified_no_ext' AS tier, id, tick
      FROM compared
      WHERE outcome = 'matched_unique_cgm'
        AND formulation_certified
        AND NOT ext_affected
        AND local_bolus IS NOT NULL AND isfinite(local_bolus) AND local_bolus >= 0
        AND (local_bolus > 0 OR (local_bolus = 0 AND local_basal IS NOT NULL AND raw_basal_covered_6h))
      UNION ALL
      SELECT 'paired_certified_incl_ext' AS tier, id, tick
      FROM compared
      WHERE outcome = 'matched_unique_cgm'
        AND formulation_certified
        AND local_bolus IS NOT NULL AND isfinite(local_bolus) AND local_bolus >= 0
        AND (local_bolus > 0 OR (local_bolus = 0 AND local_basal IS NOT NULL AND raw_basal_covered_6h))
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

#' Crosswalk the public DCLP3 Release 3 archive to MetaboNet training
#'
#' @param source_path Path to the DCLP3 Release 3 ZIP archive.
#' @param train_path Path to the official MetaboNet training Parquet file.
#' @param output_dir Directory for aggregate CSV outputs.
#' @param expected_source_sha256 Expected ZIP SHA-256 hash, or `NULL` for fixtures.
#' @return Character vector of written aggregate CSV paths. No participant-level
#'   records or crosswalk tables are written.
#' @details Uses `coalesce(DataDtTm_adjusted, DataDtTm)` and maps raw Tandem
#'   pump records to the right endpoint of their five-minute bin,
#'   `(floor(sec / 300) + 1) * 300`. Only `HighLowIndicator == 0` readings
#'   qualify as `matched_unique_cgm`; `HighLowIndicator` 1 and 2 are audited
#'   separately as boundary-censored `400` and `40` values. Because
#'   `Pump_BolusDelivered.txt` omits extended-bolus durations, the primary
#'   paired tier (`paired_certified_no_ext`) excludes ticks affected by extended
#'   boluses (`[-4h, 0]` around raw extended-bolus timestamps or positive local
#'   doses unexplained by raw `Standard` boluses) and requires active
#'   `Pump_BasalRateChange` telemetry (`<= 6h` inter-event gap) for zero-bolus
#'   bins. This is a coverage proxy, not evidence of complete bolus capture
#'   throughout each bin. `Standard` boluses in DCLP3 include Control-IQ automated
#'   correction boluses (not separated in the public release).
#' @export
audit_dclp3 <- function(
  source_path,
  train_path,
  output_dir,
  expected_source_sha256 = NULL
) {
  paths <- c(source_path, train_path)
  if (any(!file.exists(paths))) {
    stop("DCLP3 ZIP and official training Parquet are required", call. = FALSE)
  }
  paths <- normalizePath(paths, mustWork = TRUE)
  sha256 <- azt1d_sha256(paths)
  if (anyNA(sha256) || any(!grepl("^[a-f0-9]{64}$", sha256))) {
    stop("Could not fingerprint the DCLP3 audit inputs", call. = FALSE)
  }
  if (
    !is.null(expected_source_sha256) &&
      !identical(sha256[[1L]], expected_source_sha256)
  ) {
    stop("DCLP3 ZIP does not match the expected SHA-256", call. = FALSE)
  }

  directory <- tempfile("dclp3-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  extracted <- dclp3_extract_members(paths[[1L]], directory)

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
      ") WHERE source_file = 'DCLP3'"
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
    stop("Expected nonempty DCLP3 records from training only", call. = FALSE)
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

  cgm_q <- DBI::dbQuoteString(connection, extracted[["cgm"]])
  bolus_q <- DBI::dbQuoteString(connection, extracted[["bolus"]])
  basal_q <- DBI::dbQuoteString(connection, extracted[["basal"]])

  DBI::dbExecute(
    connection,
    sprintf(
      "
      CREATE TEMP TABLE raw_cgm AS
      SELECT CAST(PtID AS VARCHAR) AS id,
        epoch(coalesce(
          try_strptime(NULLIF(trim(CAST(DataDtTm_adjusted AS VARCHAR)), ''), '%%Y-%%m-%%d %%H:%%M:%%S'),
          try_strptime(NULLIF(trim(CAST(DataDtTm AS VARCHAR)), ''), '%%Y-%%m-%%d %%H:%%M:%%S')
        )) AS sec_eff,
        epoch(try_strptime(NULLIF(trim(CAST(DataDtTm AS VARCHAR)), ''), '%%Y-%%m-%%d %%H:%%M:%%S')) AS sec_raw,
        try_cast(CGMValue AS DOUBLE) AS glucose,
        try_cast(HighLowIndicator AS INTEGER) AS hli
      FROM read_csv(%s, delim = '|', header = true, all_varchar = true)
    ",
      cgm_q
    )
  )
  DBI::dbExecute(
    connection,
    sprintf(
      "
      CREATE TEMP TABLE raw_bolus AS
      SELECT CAST(PtID AS VARCHAR) AS id,
        epoch(coalesce(
          try_strptime(NULLIF(trim(CAST(DataDtTm_adjusted AS VARCHAR)), ''), '%%Y-%%m-%%d %%H:%%M:%%S'),
          try_strptime(NULLIF(trim(CAST(DataDtTm AS VARCHAR)), ''), '%%Y-%%m-%%d %%H:%%M:%%S')
        )) AS sec_eff,
        try_cast(BolusAmount AS DOUBLE) AS amt,
        BolusType AS btype
      FROM read_csv(%s, delim = '|', header = true, all_varchar = true)
    ",
      bolus_q
    )
  )
  DBI::dbExecute(
    connection,
    sprintf(
      "
      CREATE TEMP TABLE raw_basal AS
      SELECT CAST(PtID AS VARCHAR) AS id,
        epoch(coalesce(
          try_strptime(NULLIF(trim(CAST(DataDtTm_adjusted AS VARCHAR)), ''), '%%Y-%%m-%%d %%H:%%M:%%S'),
          try_strptime(NULLIF(trim(CAST(DataDtTm AS VARCHAR)), ''), '%%Y-%%m-%%d %%H:%%M:%%S')
        )) AS sec_eff
      FROM read_csv(%s, delim = '|', header = true, all_varchar = true)
    ",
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
  insulin_raw <- dclp3_read_pipe_table(extracted[["insulin"]])
  roster_raw <- dclp3_read_pipe_table(extracted[["roster"]])
  formulations <- dclp3_classify_formulations(
    insulin_raw,
    roster_raw,
    train_ids
  )
  duckdb::duckdb_register(connection, "formulations", formulations)

  alignment <- dclp3_alignment_scores(connection)
  dclp3_classify(connection)
  aggregates <- c(
    list(
      files = data.frame(
        role = c("source_release", "metabonet_train"),
        filename = basename(paths),
        bytes = unname(file.info(paths)$size),
        sha256 = sha256
      )
    ),
    dclp3_aggregate(connection, alignment, formulations)
  )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(output_dir, paste0("dclp3_", names(aggregates), ".csv"))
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
