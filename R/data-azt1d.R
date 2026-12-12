read_azt1d_glucose <- function(path) {
  pattern <- paste0(
    "^AZT1D 2025/CGM Records/(Subject [1-9][0-9]*)/\\1[.]csv$"
  )
  members <- grep(pattern, utils::unzip(path, list = TRUE)$Name, value = TRUE)
  if (!length(members) || anyDuplicated(members)) {
    stop("Expected unique AZT1D subject CSV members", call. = FALSE)
  }
  directory <- tempfile("azt1d-")
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  files <- utils::unzip(path, files = members, exdir = directory)
  if (length(files) != length(members) || any(!file.exists(files))) {
    stop("Could not read all AZT1D subject CSVs", call. = FALSE)
  }
  files |>
    purrr::map(read_azt1d_subject) |>
    data.table::rbindlist() |>
    as.data.frame()
}

read_azt1d_subject <- function(file) {
  header <- names(data.table::fread(file, nrows = 0))
  field <- intersect(c("CGM", "Readings (CGM / BGM)"), header)
  dose_field <- "TotalBolusInsulinDelivered"
  if (length(field) != 1L || !all(c("EventDateTime", dose_field) %in% header)) {
    stop("Unexpected AZT1D glucose columns", call. = FALSE)
  }
  data <- data.table::fread(
    file,
    select = c("EventDateTime", field, dose_field),
    colClasses = list(
      character = "EventDateTime",
      numeric = c(field, dose_field)
    )
  )
  clock <- data[["EventDateTime"]]
  format <- "%Y-%m-%d %H:%M:%S"
  # UTC here gives a coordinate for the displayed, timezone-naive clock.
  parsed <- as.POSIXct(clock, format = format, tz = "UTC")
  if (anyNA(parsed) || any(format(parsed, format, tz = "UTC") != clock)) {
    stop("Invalid or imprecise AZT1D wall-clock timestamp", call. = FALSE)
  }
  if (!is.numeric(data[[field]]) || !is.numeric(data[[dose_field]])) {
    stop("AZT1D glucose and bolus fields must be numeric", call. = FALSE)
  }
  data.frame(
    source_id = sub("[.]csv$", "", basename(file)),
    wall_sec = as.numeric(parsed),
    glucose = data[[field]],
    dose = data[[dose_field]],
    mixed_field = field != "CGM"
  )
}

azt1d_sha256 <- function(paths) {
  if ("sha256sum" %in% getNamespaceExports("tools")) {
    return(unname(getExportedValue("tools", "sha256sum")(paths)))
  }
  executable <- Sys.which("sha256sum")
  if (!nzchar(executable)) {
    stop("SHA-256 requires tools::sha256sum or sha256sum", call. = FALSE)
  }
  vapply(
    paths,
    function(path) {
      line <- system2(executable, shQuote(path), stdout = TRUE)
      if (length(line) != 1L || !grepl("^[a-f0-9]{64} ", line)) {
        stop("Could not compute SHA-256", call. = FALSE)
      }
      substr(line, 1, 64)
    },
    character(1),
    USE.NAMES = FALSE
  )
}

azt1d_linkage_scores <- function(connection) {
  DBI::dbGetQuery(
    connection,
    "
    WITH rules(rule) AS (VALUES
      ('exact'), ('floor'), ('nearest'), ('ceiling'),
      ('right_endpoint'), ('ceiling_arizona_as_utc')
    ),
    candidates AS (
      SELECT DISTINCT rule, source_id, glucose,
        CASE rule
          WHEN 'exact' THEN wall_sec
          WHEN 'floor' THEN floor(wall_sec / 300) * 300
          WHEN 'nearest' THEN round(wall_sec / 300) * 300
          WHEN 'ceiling' THEN ceil(wall_sec / 300) * 300
          WHEN 'right_endpoint' THEN (floor(wall_sec / 300) + 1) * 300
          WHEN 'ceiling_arizona_as_utc' THEN ceil(wall_sec / 300) * 300 + 25200
        END AS tick
      FROM raw CROSS JOIN rules WHERE isfinite(glucose) AND glucose > 0
    ),
    available AS (
      SELECT DISTINCT id, tick, glucose, floor(tick / 86400) AS day,
        CAST(floor(tick / 86400) AS BIGINT) % 2 AS panel
      FROM training_grid WHERE isfinite(glucose) AND glucose > 0
    ),
    denominators AS (
      SELECT id, panel, count(*) AS available_ticks FROM available GROUP BY 1,2
    ),
    counts AS (
      SELECT rule, a.id, c.source_id, a.panel, count(*) AS equal_ticks,
        count(DISTINCT a.day) AS equal_days
      FROM available a JOIN candidates c ON a.tick = c.tick
        AND a.glucose = c.glucose
      GROUP BY 1,2,3,4
    )
    SELECT counts.*, denominators.available_ticks
    FROM counts JOIN denominators USING (id, panel)
    ORDER BY rule, panel, id, equal_ticks DESC, source_id
  "
  )
}

azt1d_confirm_mapping <- function(scores) {
  ceiling_scores <- scores[scores$rule == "ceiling", ]
  panels <- lapply(
    split(ceiling_scores, ceiling_scores$panel),
    function(panel) {
      matches <- lapply(split(panel, panel$id), function(ranked) {
        ranked <- ranked[order(ranked$equal_ticks, decreasing = TRUE), ]
        winner <- ranked[1L, ]
        winner$runner_ticks <- max(c(0, ranked$equal_ticks[-1L]))
        winner
      })
      if (length(matches)) data.table::rbindlist(matches)
    }
  )
  winners <- as.data.frame(data.table::rbindlist(panels))
  if (!nrow(winners)) {
    return(data.frame(id = character(), source_id = character()))
  }
  strong <- winners[
    winners$equal_ticks >= 100 &
      winners$equal_days >= 5 &
      winners$equal_ticks / winners$available_ticks >= 0.9 &
      winners$equal_ticks >= 5 * winners$runner_ticks,
    ,
    drop = FALSE
  ]
  confirmed <- merge(
    strong[strong$panel == 0, c("id", "source_id")],
    strong[strong$panel == 1, c("id", "source_id")],
    by = c("id", "source_id")
  )
  confirmed[
    !duplicated(confirmed$source_id) &
      !duplicated(confirmed$source_id, fromLast = TRUE),
    ,
    drop = FALSE
  ]
}

azt1d_classify <- function(connection) {
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE raw_bins AS
    SELECT source_id, ceil(wall_sec / 300) * 300 AS tick,
      count(*) AS n_raw, count(DISTINCT wall_sec) AS n_clock,
      count(DISTINCT glucose) FILTER (WHERE isfinite(glucose)) AS n_value,
      min(wall_sec) AS wall_sec, min(glucose) AS glucose,
      min(dose) AS dose,
      bool_or(mixed_field) AS mixed_field
    FROM raw GROUP BY 1,2
  "
  )
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE compared AS
    SELECT t.id, t.tick, t.glucose, t.dose AS local_dose,
      b.dose AS source_dose, b.n_raw, b.n_clock, b.n_value, t.on_grid,
      t.tick - b.wall_sec AS alignment_seconds, t.local_rows,
      CASE
        WHEN t.id IS NULL OR t.tick IS NULL THEN 'invalid_local_key'
        WHEN t.local_rows > 1 THEN 'duplicate_local_tick'
        WHEN t.glucose IS NULL THEN 'missing_local_glucose'
        WHEN NOT isfinite(t.glucose) OR t.glucose <= 0 THEN 'invalid_local_glucose'
        WHEN m.source_id IS NULL THEN 'unconfirmed_subject'
        WHEN NOT t.on_grid THEN 'off_grid_local'
        WHEN b.n_raw IS NULL THEN 'no_source_record'
        WHEN b.n_raw > 1 THEN 'ambiguous_source_bin'
        WHEN b.glucose IS NULL OR NOT isfinite(b.glucose) OR b.glucose <= 0
          THEN 'invalid_source_glucose'
        WHEN t.glucose <> b.glucose THEN 'different_value'
        WHEN b.mixed_field THEN 'matched_cgm_or_bgm'
        ELSE 'matched_released_cgm'
      END AS outcome
    FROM training t
    LEFT JOIN mapping m ON m.id = t.id
    LEFT JOIN raw_bins b ON b.source_id = m.source_id AND b.tick = t.tick
  "
  )
}

azt1d_aggregate <- function(connection, mapping, scores) {
  query <- function(sql) DBI::dbGetQuery(connection, sql)
  matched <- merge(scores, mapping, by = c("id", "source_id"))
  checked <- merge(scores[scores$rule == "ceiling", ], mapping, by = "id")
  alternatives <- checked[checked$source_id.x != checked$source_id.y, ]
  # Missing score rows are possible when a rule produces zero evidence.
  denominators <- unique(matched[
    matched$rule == "ceiling",
    c("id", "panel", "available_ticks")
  ])
  denominators <- stats::aggregate(available_ticks ~ panel, denominators, sum)
  rules <- data.frame(
    rule = c(
      "exact",
      "floor",
      "nearest",
      "ceiling",
      "right_endpoint",
      "ceiling_arizona_as_utc"
    )
  )
  alignment <- merge(
    merge(rules, denominators, by = NULL),
    stats::aggregate(equal_ticks ~ rule + panel, matched, sum),
    by = c("rule", "panel"),
    all.x = TRUE
  )
  alignment$equal_ticks[is.na(alignment$equal_ticks)] <- 0
  list(
    alignment = alignment,
    linkage = data.frame(
      train_subjects = query("SELECT count(DISTINCT id) AS n FROM training")$n,
      source_subjects = query(
        "SELECT count(DISTINCT source_id) AS n FROM raw"
      )$n,
      confirmed_subjects = nrow(mapping),
      max_alternative_pair_panel_ticks = max(c(0, alternatives$equal_ticks)),
      min_confirmed_pair_panel_ticks = min(matched$equal_ticks[
        matched$rule == "ceiling"
      ]),
      min_confirmed_pair_panel_days = min(matched$equal_days[
        matched$rule == "ceiling"
      ])
    ),
    source = query(
      "
      SELECT count(*) AS source_rows,
        count(*) FILTER (WHERE isfinite(glucose)) AS numeric_glucose_rows,
        count(*) FILTER (WHERE wall_sec % 300 <> 0) AS off_grid_source_rows,
        count(*) - count(DISTINCT (source_id, wall_sec)) AS repeated_clock_rows,
        count(*) FILTER (WHERE mixed_field) AS mixed_glucose_rows
      FROM raw
    "
    ),
    outcomes = query(
      "
      SELECT outcome, count(*) AS train_rows, count(DISTINCT id) AS subjects,
        count(*) FILTER (WHERE NOT on_grid) AS off_grid_local_rows,
        count(*) FILTER (WHERE local_rows > 1) AS local_collision_rows,
        count(*) FILTER (WHERE n_raw > 1) AS source_collision_rows,
        count(*) FILTER (WHERE n_raw > n_clock) AS source_repeated_clock_rows,
        count(*) FILTER (WHERE n_clock > 1) AS source_distinct_clock_rows,
        count(*) FILTER (WHERE n_value > 1) AS source_discordant_value_rows,
        count(*) FILTER (WHERE alignment_seconds = 0) AS source_on_grid,
        count(*) FILTER (WHERE alignment_seconds > 0) AS forward_aligned,
        min(alignment_seconds) AS min_alignment_seconds,
        max(alignment_seconds) AS max_alignment_seconds
      FROM compared GROUP BY 1 ORDER BY 1
    "
    ),
    bolus = query(
      "
      WITH dose_values AS (
        SELECT local_dose, source_dose,
          CASE
            WHEN local_dose IS NULL THEN 'missing'
            WHEN NOT isfinite(local_dose) THEN 'nonfinite'
            WHEN local_dose < 0 THEN 'negative'
            WHEN local_dose = 0 THEN 'zero'
            ELSE 'positive'
          END AS local_bolus,
          CASE
            WHEN source_dose IS NULL THEN 'missing'
            WHEN NOT isfinite(source_dose) THEN 'nonfinite'
            WHEN source_dose < 0 THEN 'negative'
            WHEN source_dose = 0 THEN 'zero'
            ELSE 'positive'
          END AS source_bolus
        FROM compared WHERE outcome = 'matched_released_cgm'
      )
      SELECT source_bolus, local_bolus, count(*) AS glucose_linked_rows,
        count(*) FILTER (WHERE isfinite(local_dose)
          AND isfinite(source_dose) AND local_dose = source_dose) AS exact_dose,
        count(*) FILTER (WHERE isfinite(local_dose)
          AND isfinite(source_dose) AND local_dose <> source_dose) AS different_dose
      FROM dose_values GROUP BY 1,2 ORDER BY 1,2
    "
    ),
    origins = query(
      "
      WITH linked AS (
        SELECT id, tick,
          tick - 300 * row_number() OVER (PARTITION BY id ORDER BY tick) AS run
        FROM compared WHERE outcome = 'matched_released_cgm'
      ),
      runs AS (SELECT id, count(*) AS ticks FROM linked GROUP BY id, run)
      SELECT count(DISTINCT id) AS subjects, count(*) AS runs,
        coalesce(sum(ticks), 0) AS linked_ticks,
        coalesce(max(ticks), 0) AS longest_run_ticks,
        coalesce(sum(greatest(ticks - 3, 0)), 0) AS origins_15min,
        coalesce(sum(greatest(ticks - 6, 0)), 0) AS origins_30min,
        coalesce(sum(greatest(ticks - 9, 0)), 0) AS origins_45min,
        coalesce(sum(greatest(ticks - 12, 0)), 0) AS origins_all_four_horizons,
        count(DISTINCT id) FILTER (WHERE ticks > 12) AS subjects_all_four_horizons,
        coalesce(sum(greatest(ticks - 23, 0)), 0) AS origins_with_12_tick_history,
        count(DISTINCT id) FILTER (WHERE ticks > 23)
          AS subjects_with_12_tick_history
      FROM runs
    "
    )
  )
}

#' Crosswalk the released AZT1D glucose records to MetaboNet training
#'
#' @param source_path Path to the AZT1D version 1 ZIP.
#' @param train_path Path to the official MetaboNet training Parquet file.
#' @param output_dir Directory for aggregate CSVs.
#' @param expected_source_sha256 Published ZIP hash, or `NULL` for fixtures.
#' @return Paths to aggregate CSVs. No participant-level data are written.
#' @details The clock comparison uses the displayed local times without a zone
#'   conversion. The primary rule takes the ceiling to a five-minute boundary,
#'   including timestamps already on that boundary. Glucose values must be
#'   numerically equal. Subject linkage is independently checked on two
#'   alternating calendar-day panels. A validated match to a released CGM row
#'   does not certify an original device record. Mixed CGM/BGM rows and
#'   collisions are excluded from the provisional glucose-only origin counts.
#'   A separate count requires 12 uninterrupted ticks including the origin.
#'   No origin count enforces rapid-acting formulation or dose coverage.
#'   The bolus comparison tabulates fields at the two endpoints of a glucose
#'   link. It does not establish event-time or dose equivalence.
#' @export
audit_azt1d <- function(
  source_path,
  train_path,
  output_dir,
  expected_source_sha256 = NULL
) {
  paths <- c(source_path, train_path)
  if (any(!file.exists(paths))) {
    stop("AZT1D ZIP and official training Parquet are required", call. = FALSE)
  }
  paths <- normalizePath(paths, mustWork = TRUE)
  sha256 <- azt1d_sha256(paths)
  if (anyNA(sha256) || any(!grepl("^[a-f0-9]{64}$", sha256))) {
    stop("Could not fingerprint the AZT1D audit inputs", call. = FALSE)
  }
  if (
    !is.null(expected_source_sha256) &&
      !identical(sha256[[1L]], expected_source_sha256)
  ) {
    stop("AZT1D ZIP does not match the published SHA-256", call. = FALSE)
  }
  source <- read_azt1d_glucose(paths[[1L]])
  connection <- DBI::dbConnect(
    duckdb::duckdb(shared_home = FALSE),
    config = list(threads = 4)
  )
  on.exit(DBI::dbDisconnect(connection, shutdown = TRUE), add = TRUE)
  train_file <- DBI::dbQuoteString(connection, paths[[2L]])
  DBI::dbExecute(
    connection,
    paste(
      "CREATE TEMP VIEW input AS SELECT id, date, CGM, bolus, is_test",
      "FROM read_parquet(",
      train_file,
      ") WHERE source_file = 'AZT1D'"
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
    stop("Expected nonempty AZT1D records from training only", call. = FALSE)
  }
  schema <- DBI::dbGetQuery(connection, "DESCRIBE input")
  if (
    !schema$column_type[schema$column_name == "date"] %in%
      c("TIMESTAMP", "TIMESTAMP_NS", "TIMESTAMP_MS", "TIMESTAMP_S")
  ) {
    stop(
      "MetaboNet AZT1D date must be a timezone-naive timestamp",
      call. = FALSE
    )
  }
  DBI::dbExecute(
    connection,
    "
    CREATE TEMP TABLE training AS
    SELECT id, epoch_ns(date) / 1000000000.0 AS tick,
      epoch_ns(date) % 300000000000 = 0 AS on_grid, CGM AS glucose, bolus AS dose,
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
  duckdb::duckdb_register(connection, "raw", source)
  scores <- azt1d_linkage_scores(connection)
  mapping <- azt1d_confirm_mapping(scores)
  if (!nrow(mapping)) {
    stop("No AZT1D subject linkage passed both panels", call. = FALSE)
  }
  duckdb::duckdb_register(connection, "mapping", mapping)
  azt1d_classify(connection)
  aggregates <- c(
    list(
      files = data.frame(
        role = c("source_release", "metabonet_train"),
        filename = basename(paths),
        bytes = unname(file.info(paths)$size),
        sha256 = sha256
      )
    ),
    azt1d_aggregate(connection, mapping, scores)
  )
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(output_dir, paste0("azt1d_", names(aggregates), ".csv"))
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
