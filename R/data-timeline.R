#' Audit harmonized recording continuity in the public intake
#'
#' This diagnostic counts unique, nonambiguous, positive finite CGM grid
#' values. Native-sensor observation time still requires provenance.
#' Distributions of glucose and velocity belong to the training audit.
#' @param train_path,test_path Official-split Parquet paths.
#' @param output_dir Directory for aggregate CSVs.
#' @param allowed_sources Character vector of public constituent labels.
#' @return Paths to the sample-time, gap and segment tables.
#' @export
audit_timeline <- function(train_path, test_path, output_dir, allowed_sources) {
  if (
    !is.character(allowed_sources) ||
      !length(allowed_sources) ||
      anyNA(allowed_sources) ||
      any(!nzchar(allowed_sources))
  ) {
    stop("Supply public source labels.")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  con <- DBI::dbConnect(
    duckdb::duckdb(),
    config = list(
      threads = 2,
      memory_limit = "1300MB",
      preserve_insertion_order = "false",
      temp_directory = tempfile("cgm-spill-")
    )
  )
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  get <- function(sql) DBI::dbGetQuery(con, sql)
  quote_text <- function(x) as.character(DBI::dbQuoteString(con, x))
  paths <- c(train = train_path, test = test_path)
  tables <- list()
  # Limit the lifetime of sorted keys to one source and partition. Temporary
  # tables contain no patient identifiers in the exported products.
  for (split in names(paths)) {
    for (source in sort(unique(allowed_sources))) {
      where <- paste(
        "FROM read_parquet(",
        quote_text(paths[[split]]),
        ") WHERE source_file =",
        quote_text(source),
        "AND id IS NOT NULL AND date IS NOT NULL"
      )
      DBI::dbExecute(
        con,
        paste(
          "CREATE OR REPLACE TEMP TABLE grid AS",
          "SELECT id, stamp, copies, valid,",
          "stamp - lag(stamp) OVER w AS gap_ns, lag(valid) OVER w AS previous_valid",
          "FROM (SELECT id, epoch_ns(date) AS stamp, count(*) AS copies,",
          "count(*) = 1 AND bool_or(coalesce(isfinite(CGM) AND CGM > 0, false)) AS valid",
          where,
          "GROUP BY id, stamp) WINDOW w AS (PARTITION BY id ORDER BY stamp)"
        )
      )
      time <- get(paste(
        "SELECT count(*) AS individuals, coalesce(sum(keys),0) AS unique_times,",
        "count(*) FILTER (WHERE observed>0) AS individuals_with_valid_time,",
        "coalesce(sum(duplicates),0) AS duplicate_keys,",
        "coalesce(sum(extra),0) AS excess_duplicate_rows,",
        "coalesce(sum(observed),0) AS valid_harmonized_times,",
        "coalesce(sum(observed),0)/288.0 AS valid_harmonized_days,",
        "coalesce(sum(observed),0)/(288.0*365.25) AS valid_harmonized_years,",
        "coalesce(sum(span_days),0) AS nominal_days FROM",
        "(SELECT id, count(*) AS keys, count(*) FILTER (WHERE copies>1) AS duplicates,",
        "sum(copies-1) AS extra, count(*) FILTER (WHERE valid) AS observed,",
        "(max(stamp)-min(stamp))/86400000000000.0 + 1.0/288 AS span_days",
        "FROM grid GROUP BY id)"
      ))
      gaps <- get(paste(
        "SELECT gap_ns / 60000000000.0 AS minutes, count(*) AS occurrences",
        "FROM grid WHERE gap_ns IS NOT NULL GROUP BY gap_ns ORDER BY gap_ns"
      ))
      segments <- get(paste(
        "WITH numbered AS (SELECT id, valid,",
        "sum(CASE WHEN valid AND (gap_ns IS DISTINCT FROM 300000000000",
        "OR previous_valid IS DISTINCT FROM true) THEN 1 ELSE 0 END)",
        "OVER (PARTITION BY id ORDER BY stamp ROWS UNBOUNDED PRECEDING) AS segment",
        "FROM grid), lengths AS (SELECT count(*) AS n FROM numbered",
        "WHERE valid GROUP BY id, segment)",
        "SELECT n AS length_steps, count(*) AS segments",
        "FROM lengths GROUP BY n ORDER BY n"
      ))
      current <- list(time = time, gaps = gaps, segments = segments)
      for (name in names(current)) {
        tab <- current[[name]]
        tab$split <- rep(split, nrow(tab))
        tab$source_file <- rep(source, nrow(tab))
        tables[[name]] <- c(tables[[name]], list(tab))
      }
    }
  }
  files <- file.path(output_dir, paste0("timeline_", names(tables), ".csv"))
  for (i in seq_along(files)) {
    data.table::fwrite(data.table::rbindlist(tables[[i]]), files[i])
  }
  files
}
