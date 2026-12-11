test_that("ReplaceBG formulation audit separates pure rapid pumps from switches and injections", {
  insulin <- data.frame(
    PtID = c(1L, 2L, 2L, 3L, 3L, 4L, 5L),
    InsName = c(
      "Novolog (Aspart)",
      "Humalog (Lispro)",
      "Novolog (Aspart)",
      "Humalog (Lispro)",
      "Regular (R) (Humulin R or Novolin R)",
      "Novolog (Aspart)",
      "Regular (R) (Humulin R or Novolin R)"
    ),
    InsRoute = c(
      "Pump",
      "Pump",
      "Pump",
      "Pump",
      "Injection",
      "Pump",
      "Pump"
    ),
    InsTypeStopDtDaysFromEnroll = c(NA, 10L, NA, NA, 41L, NA, NA)
  )
  train_ids <- data.frame(
    id = c("1", "2", "3", "4", "5"),
    local_ins = c(
      "Novolog (Aspart)",
      NA_character_,
      "Humalog (Lispro)",
      NA_character_,
      NA_character_
    )
  )
  res <- replacebg_classify_formulations(insulin, train_ids)
  res <- res[order(res$id), ]
  expect_equal(
    res$formulation_status,
    c(
      "pure_std_rapid_pump",
      "switched_std_rapid_pump",
      "concurrent_nonpump_injection",
      "pure_std_rapid_pump",
      "other_or_missing"
    )
  )
  expect_equal(res$formulation_certified, c(TRUE, FALSE, FALSE, FALSE, FALSE))
})

test_that("ReplaceBG classification checks right_endpoint, boundary clipping, basal coverage, and extended windows", {
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  withr::defer(DBI::dbDisconnect(con, shutdown = TRUE))

  training <- data.frame(
    id = rep("1", 10),
    tick = c(300, 600, 900, 1200, 1500, 1800, 2100, 2400, 9000, 10200),
    on_grid = rep(TRUE, 10),
    glucose = c(110, 40, 400, 120, 125, 130, 135, NA, 140, 145),
    bolus = c(0, 0, 2.0, 0.5, 0.5, 0, 0, 0, 0, 0),
    basal = c(0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05),
    local_rows = rep(1L, 10)
  )
  raw_cgm <- data.frame(
    id = rep("1", 10),
    sec = c(0, 301, 601, 901, 902, 1201, 1202, 1501, 8701, 9901),
    glucose = c(110, 39, 401, 120, 120, 125, 126, 131, 140, 145)
  )
  raw_basal <- data.frame(
    id = c("1", "1"),
    sec = c(0, 9900),
    dur_sec = c(3000, 1000)
  )
  raw_bolus <- data.frame(
    id = c("1", "1"),
    BolusType = c("normal", "square"),
    norm_u = c(2.0, 0.0),
    ext_u = c(0.0, 1.0),
    dur_sec = c(0.0, 600.0),
    sec = c(601, 901)
  )
  formulations <- data.frame(id = "1", formulation_certified = TRUE)

  duckdb::duckdb_register(con, "training", training)
  duckdb::duckdb_register(con, "raw_cgm", raw_cgm)
  duckdb::duckdb_register(con, "raw_basal", raw_basal)
  duckdb::duckdb_register(con, "raw_bolus", raw_bolus)
  duckdb::duckdb_register(con, "formulations", formulations)

  replacebg_classify(con)
  out <- DBI::dbGetQuery(
    con,
    "SELECT tick, outcome, raw_basal_covered, in_ext_window FROM compared ORDER BY tick"
  )
  expect_equal(
    out$outcome,
    c(
      "matched_unique_cgm",
      "boundary_clipped_39_401",
      "boundary_clipped_39_401",
      "multi_raw_equal_value",
      "ambiguous_source_bin",
      "different_value",
      "no_source_record",
      "missing_local_glucose",
      "matched_unique_cgm",
      "matched_unique_cgm"
    )
  )
  expect_equal(out$raw_basal_covered[c(1, 9, 10)], c(TRUE, FALSE, TRUE))
  expect_equal(
    out$in_ext_window[c(3, 4, 5, 6, 7)],
    c(FALSE, TRUE, TRUE, TRUE, FALSE)
  )
})

test_that("audit_replacebg rejects test rows and checksum mismatches and writes aggregate CSVs", {
  td <- withr::local_tempdir()
  src_dir <- file.path(td, "src")
  dt_dir <- file.path(src_dir, "Data Tables")
  dir.create(dt_dir, recursive = TRUE)

  writeLines(
    c(
      "RecID|PtID|SiteOrig|SiteID|RandDtDaysAfterEnroll|PtStatus|TrtGroup|AgeAsOfEnrollDt",
      "1|10|1|1|0|Completed|CGM Only|35"
    ),
    file.path(dt_dir, "HPtRoster.txt")
  )
  writeLines(
    c(
      "RecID|PtID|SiteID|InsName|InsRoute|InsInjectionFreq|InsTypeStart|InsTypeStartDtDaysFromEnroll|InsTypeStartUnknown|InsTypeStopDtDaysFromEnroll|InsTypeStopUnknown|InsTypeStartEstimate|InsTypeStopEstimate",
      "1|10|1|Novolog (Aspart)|Pump||In use at time of enrollment||||||"
    ),
    file.path(dt_dir, "HInsulin.txt")
  )
  writeLines(
    c(
      "RecID|PtId|SiteID|DeviceManufact|DeviceModel|DeviceType|Visit|UploadDtTmDaysFromEnroll|UploadTm|DataSource|InventoryItemDs",
      "1|10|1|Dexcom|G4|cgm|V1|0|00:00:00|Tidepool|G4",
      "2|10|1|Example|Pump|insulin-pump,bgm|V1|0|05:00:00|Tidepool|Pump"
    ),
    file.path(dt_dir, "HDeviceUploads.txt")
  )
  # 30 consecutive 5-min readings starting 2015-01-01 00:00:00
  secs <- seq(0, 29 * 300, by = 300)
  tms <- format(as.POSIXct(secs, origin = "1970-01-01", tz = "UTC"), "%H:%M:%S")
  writeLines(
    c(
      "RecID|ParentHDeviceUploadsID|PtID|SiteID|DeviceDtTmDaysFromEnroll|DeviceTm|DexInternalDtTmDaysFromEnroll|DexInternalTm|RecordType|GlucoseValue",
      sprintf(
        "%d|1|10|1|0|%s|0|%s|CGM|%d",
        seq_along(secs),
        tms,
        tms,
        100L + seq_along(secs)
      )
    ),
    file.path(dt_dir, "HDeviceCGM.txt")
  )
  writeLines(
    c(
      "RecID|ParentHDeviceUploadsID|PtID|SiteID|DeviceDtTmDaysFromEnroll|DeviceTm|BolusType|InjValue|Insulin|Normal|ExpectedNormal|Extended|ExpectedExtended|Duration|ExpectedDuration",
      "1|2|10|1|0|00:10:01|normal|||2.5|2.5||||"
    ),
    file.path(dt_dir, "HDeviceBolus.txt")
  )
  writeLines(
    c(
      "RecID|ParentHDeviceUploadsID|PtID|SiteID|DeviceDtTmDaysFromEnroll|DeviceTm|BasalType|Duration|ExpectedDuration|Percnt|Rate|SuprBasalType|SuprDuration|SuprRate",
      "1|2|10|1|0|00:00:00|scheduled|18000000|18000000||0.8|||"
    ),
    file.path(dt_dir, "HDeviceBasal.txt")
  )

  zip_path <- file.path(td, "replacebg.zip")
  write_store_zip(zip_path, src_dir, list.files(src_dir, recursive = TRUE))

  # Build synthetic train Parquet with right_endpoint timestamps
  pq_path <- file.path(td, "train.parquet")
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  tr_df <- data.frame(
    source_file = "ReplaceBG",
    id = "10",
    date = as.POSIXct(
      replacebg_anchor_epoch() + secs + 300,
      origin = "1970-01-01",
      tz = "UTC"
    ),
    CGM = as.numeric(100L + seq_along(secs)),
    bolus = ifelse(secs == 600, 2.5, 0.0),
    basal = 0.067,
    insulin_type_bolus = "Novolog (Aspart)",
    is_test = FALSE
  )
  duckdb::duckdb_register(con, "tr_df", tr_df)
  DBI::dbExecute(
    con,
    sprintf(
      "COPY tr_df TO %s (FORMAT PARQUET)",
      DBI::dbQuoteString(con, pq_path)
    )
  )

  out_dir <- file.path(td, "out")
  expect_error(
    audit_replacebg(
      zip_path,
      pq_path,
      out_dir,
      expected_source_sha256 = strrep("0", 64)
    ),
    "SHA-256"
  )
  files <- audit_replacebg(zip_path, pq_path, out_dir)
  expect_true(all(file.exists(files)))
  origins <- utils::read.csv(file.path(out_dir, "replacebg_origins.csv"))
  paired <- origins[origins$tier == "paired_certified", ]
  expect_equal(paired$subjects, 1L)
  expect_equal(paired$linked_ticks, 30L)
  expect_equal(paired$origins_1h_hist, 7L)
  stricter <- utils::read.csv(file.path(
    out_dir,
    "replacebg_bolus_full_bin.csv"
  ))
  expect_equal(sum(stricter$matching_with_full_basal), 30)

  selected <- extract_replacebg_training(zip_path, pq_path, n_participants = 1L)
  expect_equal(nrow(selected), 30L)
  expect_equal(unique(selected$participant_id), "10")
  expect_true(all(selected$official_partition == "train"))
  expect_equal(sum(selected$rapid_insulin_units), 2.5)
  expect_true(all(selected$rapid_insulin_provenance == "recorded"))
  expect_equal(attr(selected, "audit")$origins_full_bin$ticks, 30)
  expect_equal(nrow(attr(selected, "audit")$files), 2L)
  cohort_files <- replacebg_run(
    zip_path,
    pq_path,
    output_dir = file.path(td, "cohort"),
    cohort_audit = TRUE
  )
  expect_true(all(file.exists(cohort_files)))
  cohort_flow <- utils::read.csv(file.path(td, "cohort", "flow.csv"))
  expect_equal(
    cohort_flow$rows[cohort_flow$stage == "04_verified_formulation"],
    30L
  )
  expect_equal(
    cohort_flow$rows[cohort_flow$stage == "06_origin_5h_history_60min_targets"],
    0L
  )
  expect_equal(nrow(extract_replacebg_training(zip_path, pq_path, "10")), 30L)
  expect_error(
    extract_replacebg_training(zip_path, pq_path, "11"),
    "no eligible"
  )
  expect_error(
    extract_replacebg_training(zip_path, pq_path, n_participants = 0),
    "positive integer"
  )

  # Reject is_test = TRUE rows
  tr_df$is_test[1] <- TRUE
  duckdb::duckdb_register(con, "tr_df_bad", tr_df)
  pq_bad <- file.path(td, "bad.parquet")
  DBI::dbExecute(
    con,
    sprintf(
      "COPY tr_df_bad TO %s (FORMAT PARQUET)",
      DBI::dbQuoteString(con, pq_bad)
    )
  )
  expect_error(audit_replacebg(zip_path, pq_bad, out_dir), "training only")
  expect_error(extract_replacebg_training(zip_path, pq_bad), "training only")
})

test_that("whole-bin evidence requires one pump upload and a matching dose ledger", {
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  withr::defer(DBI::dbDisconnect(con, shutdown = TRUE))
  fixture <- list(
    training = data.frame(id = "1", tick = 300 * (1:4)),
    raw_basal = data.frame(
      id = "1",
      upload_id = c(1, 1, 2),
      sec = c(0, 150, 610),
      dur_sec = c(150, 500, 590)
    ),
    pump_uploads = data.frame(id = "1", upload_id = 1:2),
    raw_bolus = data.frame(
      id = "1",
      upload_id = 1,
      sec = 305,
      norm_u = 1,
      ext_u = 0,
      normal_recorded = TRUE,
      BolusType = "normal"
    ),
    compared = data.frame(
      id = "1",
      tick = 300 * (1:4),
      local_bolus = 0,
      glucose = 100,
      local_basal = 1,
      raw_basal_covered = TRUE,
      outcome = "matched_unique_cgm",
      formulation_certified = TRUE,
      in_ext_window = FALSE
    )
  )
  for (name in names(fixture)) {
    duckdb::duckdb_register(con, name, fixture[[name]])
  }
  evidence <- replacebg_pump_coverage(con)
  ticks <- DBI::dbGetQuery(
    con,
    "SELECT tick FROM pump_covered_bins ORDER BY tick"
  )
  expect_equal(ticks$tick, c(300, 600, 1200))
  expect_equal(evidence$bolus_full_bin$local_zero_raw_positive, 1)
  expect_equal(evidence$bolus_full_bin$matching_with_full_basal, 2)
  selected <- replacebg_extract_eligible(con, "1", 1L)
  expect_equal(nrow(selected), 4L)
  expect_equal(
    selected$rapid_insulin_provenance,
    c("recorded", "missing", "missing", "recorded")
  )
  expect_true(all(is.na(selected$rapid_insulin_units[c(2, 3)])))
})

test_that("paired origins need future native glucose and only past doses", {
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  withr::defer(DBI::dbDisconnect(con, shutdown = TRUE))
  glucose <- data.frame(
    id = "1",
    tick = 300L * seq_len(30L),
    outcome = "matched_unique_cgm",
    formulation_certified = TRUE
  )
  doses <- glucose[seq_len(15L), c("id", "tick")]
  duckdb::duckdb_register(con, "compared", glucose)
  duckdb::duckdb_register(con, "eligible_pump_bins", doses)

  counts <- replacebg_count_paired_origins(con, 12L)
  expect_equal(as.numeric(counts$paired_origins), 4)
  expect_equal(as.numeric(counts$recorded_dose_ticks), 15)

  glucose$outcome[26L] <- "no_source_record"
  duckdb::duckdb_unregister(con, "compared")
  duckdb::duckdb_register(con, "compared", glucose)
  counts <- replacebg_count_paired_origins(con, 12L)
  expect_equal(as.numeric(counts$paired_origins), 2)
})
