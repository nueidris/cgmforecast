#' Audit public-source membership, field availability and official partitions
#'
#' @param train_path,test_path Paths to the corresponding Parquet intake files.
#' @param output_dir Directory for aggregate audit tables.
#' @param allowed_sources Public source labels verified against the source policy.
#' @return Paths to aggregate CSV artifacts including source labels, schema,
#'   fingerprints, availability and between-partition chronology.
#' @export
audit_data <- function(train_path, test_path, output_dir, allowed_sources) {
  if (
    !is.character(allowed_sources) ||
      !length(allowed_sources) ||
      anyNA(allowed_sources) ||
      any(!nzchar(allowed_sources))
  ) {
    stop("allowed_sources must be a non-empty character vector", call. = FALSE)
  }
  for (package in c("DBI", "duckdb")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("Required package is missing: ", package, call. = FALSE)
    }
  }
  paths <- c(train = train_path, test = test_path)
  if (any(!file.exists(paths))) {
    stop(
      "Missing input file(s): ",
      paste(paths[!file.exists(paths)], collapse = ", "),
      call. = FALSE
    )
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  connection <- DBI::dbConnect(duckdb::duckdb(), config = list(threads = 4))
  on.exit(DBI::dbDisconnect(connection, shutdown = TRUE), add = TRUE)
  sql_path <- function(path) {
    as.character(DBI::dbQuoteString(
      connection,
      normalizePath(path, mustWork = TRUE)
    ))
  }
  for (split in names(paths)) {
    DBI::dbExecute(
      connection,
      sprintf(
        "CREATE VIEW %s AS SELECT * FROM read_parquet(%s)",
        split,
        sql_path(paths[[split]])
      )
    )
  }
  query <- function(sql) DBI::dbGetQuery(connection, sql)
  membership <- do.call(
    rbind,
    lapply(names(paths), function(split) {
      result <- query(paste(
        "SELECT DISTINCT source_file FROM",
        split,
        "ORDER BY source_file"
      ))
      data.frame(split = split, source_file = result$source_file)
    })
  )
  quoted <- paste(
    as.character(DBI::dbQuoteString(connection, allowed_sources)),
    collapse = ", "
  )
  for (split in names(paths)) {
    DBI::dbExecute(
      connection,
      sprintf(
        "CREATE VIEW public_%s AS SELECT * FROM %s WHERE source_file IN (%s)",
        split,
        split,
        quoted
      )
    )
  }
  save_table <- function(data, name) {
    utils::write.csv(
      data,
      file.path(output_dir, name),
      row.names = FALSE,
      na = ""
    )
  }
  schemas <- purrr::map(names(paths), \(split) {
    schema <- query(paste("DESCRIBE SELECT * FROM", split))
    data.frame(
      split = split,
      column = schema$column_name,
      type = schema$column_type,
      stringsAsFactors = FALSE
    )
  })
  save_table(rlang::inject(vctrs::vec_rbind(!!!schemas)), "schema.csv")
  save_table(membership, "source_membership.csv")
  files <- data.frame(
    split = names(paths),
    file = basename(paths),
    release_version = NA_character_,
    intake_rows = vapply(
      paths,
      function(path) {
        as.numeric(
          query(paste(
            "SELECT num_rows FROM parquet_file_metadata(",
            sql_path(path),
            ")"
          ))$num_rows
        )
      },
      numeric(1)
    ),
    bytes = unname(file.info(paths)$size),
    md5 = unname(tools::md5sum(paths)),
    stringsAsFactors = FALSE
  )
  save_table(files, "files.csv")
  inventory <- lapply(names(paths), function(split) {
    result <- query(sprintf(
      paste(
        "SELECT source_file, count(*) AS n_rows,",
        "count(DISTINCT id) AS subjects,",
        "count(*) FILTER (WHERE id IS NULL OR source_file IS NULL) AS missing_key,",
        "count(*) FILTER (WHERE date IS NULL) AS missing_date,",
        "count(*) FILTER (WHERE is_test IS TRUE) AS is_test_true,",
        "count(*) FILTER (WHERE is_test IS FALSE) AS is_test_false,",
        "count(*) FILTER (WHERE is_test IS NULL) AS is_test_missing",
        "FROM public_%s GROUP BY source_file ORDER BY source_file"
      ),
      split
    ))
    data.frame(split = split, result, check.names = FALSE)
  })
  save_table(rlang::inject(vctrs::vec_rbind(!!!inventory)), "inventory.csv")
  overlap <- query(paste(
    "WITH a AS (SELECT DISTINCT source_file, id FROM public_train",
    "WHERE source_file IS NOT NULL AND id IS NOT NULL),",
    "b AS (SELECT DISTINCT source_file, id FROM public_test",
    "WHERE source_file IS NOT NULL AND id IS NOT NULL)",
    "SELECT coalesce(a.source_file,b.source_file) AS source_file,",
    "count(*) FILTER (WHERE a.id IS NOT NULL AND b.id IS NOT NULL) AS shared,",
    "count(*) FILTER (WHERE a.id IS NOT NULL AND b.id IS NULL) AS train_only,",
    "count(*) FILTER (WHERE a.id IS NULL AND b.id IS NOT NULL) AS test_only",
    "FROM a FULL JOIN b ON a.source_file=b.source_file AND a.id=b.id",
    "GROUP BY 1 ORDER BY 1"
  ))
  save_table(overlap, "subject_overlap.csv")
  partition <- query(paste(
    "WITH a AS (SELECT source_file, id, max(date) AS last_train,",
    "bool_and(subject_split_across_traintest IS TRUE) AS all_flagged",
    "FROM public_train WHERE id IS NOT NULL GROUP BY 1,2),",
    "b AS (SELECT source_file, id, min(date) AS first_test,",
    "bool_and(subject_split_across_traintest IS TRUE) AS all_flagged",
    "FROM public_test WHERE id IS NOT NULL GROUP BY 1,2)",
    "SELECT a.source_file, count(*) AS shared_subjects,",
    "count(*) FILTER (WHERE a.last_train < b.first_test) AS strictly_ordered,",
    "count(*) FILTER (WHERE a.last_train >= b.first_test) AS overlapping_or_tied,",
    "count(*) FILTER (WHERE a.last_train IS NULL OR b.first_test IS NULL) AS missing_boundary,",
    "count(*) FILTER (WHERE a.all_flagged AND b.all_flagged) AS flag_true_all_rows,",
    "count(*) FILTER (WHERE NOT (a.all_flagged AND b.all_flagged)) AS flag_not_true_all_rows",
    "FROM a JOIN b USING (source_file, id) GROUP BY 1 ORDER BY 1"
  ))
  save_table(partition, "partition_timing.csv")
  training <- query(paste(
    "SELECT source_file, count(*) AS n_rows, count(DISTINCT id) AS subjects,",
    "count(CGM) AS cgm_observed, count(*)-count(CGM) AS cgm_missing,",
    "min(CGM) AS cgm_min, max(CGM) AS cgm_max,",
    "count(*) FILTER (WHERE CGM <= 0) AS cgm_nonpositive,",
    "count(insulin) AS insulin_observed, count(basal) AS basal_observed,",
    "count(bolus) AS bolus_observed, count(*)-count(bolus) AS bolus_missing, count(*) FILTER (WHERE bolus = 0) AS bolus_zero, count(*) FILTER (WHERE bolus > 0) AS bolus_positive, count(*) FILTER (WHERE bolus < 0) AS bolus_negative, count(carbs) AS carbs_observed,",
    "cast(min(date) AS VARCHAR) AS first_date, cast(max(date) AS VARCHAR) AS last_date",
    "FROM public_train GROUP BY source_file ORDER BY source_file"
  ))
  save_table(training, "training_summary.csv")
  formulations <- query(paste(
    "SELECT source_file, insulin_type_basal, insulin_type_bolus,",
    "insulin_delivery_modality, count(*) AS n_rows,",
    "count(DISTINCT id) AS subjects FROM public_train",
    "GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4"
  ))
  save_table(formulations, "training_formulations.csv")
  file.path(
    output_dir,
    c(
      "files.csv",
      "schema.csv",
      "source_membership.csv",
      "inventory.csv",
      "subject_overlap.csv",
      "partition_timing.csv",
      "training_summary.csv",
      "training_formulations.csv"
    )
  )
}
