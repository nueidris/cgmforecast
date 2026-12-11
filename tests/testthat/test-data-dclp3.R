test_that("DCLP3 UTF-16LE reader and formulation classifier handle pre- and post-randomization injections", {
  tf <- withr::local_tempfile(fileext = ".txt")
  txt <- paste(
    c(
      "PtID|ParentInsulinListID|InsRoute|InsTypeStopDt",
      "1|Humalog (Lispro)|Pump|",
      "1|Lantus (Glargine) 1 time per day|Injection|2018-04-01",
      "2|Novolog (Aspart)|Pump|",
      "2|Lantus (Glargine) 1 time per day|Injection|2018-06-01",
      "3|Humalog (Lispro)|Pump|",
      "3|Novolog (Aspart)|Pump|"
    ),
    collapse = "\r\n"
  )
  utf16 <- iconv(txt, from = "UTF-8", to = "UTF-16LE", toRaw = TRUE)[[1L]]
  writeBin(c(as.raw(c(0xff, 0xfe)), utf16), tf)
  ins <- dclp3_read_pipe_table(tf)
  expect_equal(nrow(ins), 6L)

  roster <- data.frame(
    PtID = c(1L, 2L, 3L),
    trtGroup = c("CLC", "CLC", "CLC"),
    RandDt = c(
      "2018-04-15 10:00:00",
      "2018-04-15 10:00:00",
      "2018-04-15 10:00:00"
    )
  )
  train_ids <- data.frame(
    id = c("1", "2", "3"),
    local_ins = c(
      "Humalog (Lispro)",
      "Novolog (Aspart)",
      "Humalog (Lispro) or Novolog (Aspart)"
    )
  )
  res <- dclp3_classify_formulations(ins, roster, train_ids)
  res <- res[order(res$id), ]
  expect_equal(
    res$formulation_status,
    c(
      "pure_pump_lispro_or_aspart",
      "post_rand_injection_overlap",
      "switched_pump_lispro_aspart"
    )
  )
  expect_equal(res$formulation_certified, c(TRUE, FALSE, FALSE))
})

test_that("DCLP3 classification handles HighLowIndicator, extended-bolus exclusion, and basal gaps", {
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  withr::defer(DBI::dbDisconnect(con, shutdown = TRUE))

  training <- data.frame(
    id = rep("1", 7),
    tick = c(300, 600, 900, 1200, 1500, 24900, 50100),
    on_grid = rep(TRUE, 7),
    glucose = c(110, 400, 40, 120, 125, 130, 135),
    bolus = c(0, 1.5, 0.25, 0, 0, 0, 0),
    basal = rep(0.05, 7),
    local_rows = rep(1L, 7)
  )
  raw_cgm <- data.frame(
    id = rep("1", 7),
    sec_eff = c(1, 301, 601, 901, 1201, 24601, 49801),
    sec_raw = c(1, 301, 601, 901, 1201, 24601, 49801),
    glucose = c(110, 0, 0, 120, 126, 130, 135),
    hli = c(0L, 1L, 2L, 0L, 0L, 0L, 0L)
  )
  raw_bolus <- data.frame(
    id = c("1", "1", "1"),
    sec_eff = c(301, 1100, 49801),
    amt = c(1.5, 2.0, 1.0),
    btype = c("Standard", "Extended", "Standard")
  )
  # Basal gap > 6h (21600s) between 1500 and 49500 leaves tick 24900 uncovered; 50100 is past max_s
  raw_basal <- data.frame(
    id = rep("1", 3),
    sec_eff = c(0, 1500, 49500)
  )
  formulations <- data.frame(id = "1", formulation_certified = TRUE)

  duckdb::duckdb_register(con, "training", training)
  duckdb::duckdb_register(con, "raw_cgm", raw_cgm)
  duckdb::duckdb_register(con, "raw_bolus", raw_bolus)
  duckdb::duckdb_register(con, "raw_basal", raw_basal)
  duckdb::duckdb_register(con, "formulations", formulations)

  dclp3_classify(con)
  out <- DBI::dbGetQuery(
    con,
    "SELECT tick, outcome, raw_basal_covered_6h, ext_affected FROM compared ORDER BY tick"
  )
  expect_equal(
    out$outcome,
    c(
      "matched_unique_cgm",
      "matched_high_censored_400",
      "matched_low_censored_40",
      "matched_unique_cgm",
      "different_value",
      "matched_unique_cgm",
      "matched_unique_cgm"
    )
  )
  expect_equal(out$raw_basal_covered_6h[c(1, 6, 7)], c(TRUE, FALSE, FALSE))
  # Ticks <= 1200 are within [-4h, 0] of Extended bolus at bin 1200; ticks 25000, 50000 are not
  expect_equal(
    out$ext_affected[c(1, 3, 4, 5, 6)],
    c(TRUE, TRUE, TRUE, FALSE, FALSE)
  )
  expect_true(out$ext_affected[7])
})

test_that("audit_dclp3 verifies SHA-256, rejects test rows, and computes certified origins", {
  td <- withr::local_tempdir()
  src_dir <- file.path(td, "src")
  df_dir <- file.path(src_dir, "Data Files")
  dir.create(df_dir, recursive = TRUE)

  write_utf16 <- function(lines, path) {
    raw_u16 <- iconv(
      paste(lines, collapse = "\r\n"),
      from = "UTF-8",
      to = "UTF-16LE",
      toRaw = TRUE
    )[[1L]]
    writeBin(c(as.raw(c(0xff, 0xfe)), raw_u16), path)
  }
  write_utf16(
    c(
      "PtID|EnrollDt|RandDt|trtGroup|PtStatus|SiteID",
      "5|2018-01-01|2018-01-15 10:00:00|CLC|Completed|1"
    ),
    file.path(df_dir, "PtRoster_a.txt")
  )
  write_utf16(
    c(
      "ParentLoginVisitID|PtID|RecID|ParentInsulinListID|InsRoute|InsInjectionFreq|InsTypeStart|InsTypeStartDt|InsTypeStartUnknown|InsTypeStopDt|InsTypeStopUnknown|InsTypeStartEstimate|InsTypeStopEstimate",
      "1|5|1|Humalog (Lispro)|Pump||In use||||||"
    ),
    file.path(df_dir, "Insulin_a.txt")
  )

  base_t <- as.POSIXct("2018-02-01 00:00:00", tz = "UTC")
  secs <- seq(0, 29 * 300, by = 300)
  dt_raw <- format(base_t + secs + 10, "%Y-%m-%d %H:%M:%S", tz = "UTC")
  # Shift first row's raw time by 1 day and correct via DataDtTm_adjusted
  dt_bad <- dt_raw
  dt_bad[1] <- "2010-01-01 00:00:10"
  dt_adj <- rep("", length(secs))
  dt_adj[1] <- dt_raw[1]

  writeLines(
    c(
      "PtID|RecID|DataDtTm|CGMValue|HighLowIndicator|DataDtTm_adjusted",
      sprintf(
        "5|%d|%s|%d|0|%s",
        seq_along(secs),
        dt_bad,
        110L + seq_along(secs),
        dt_adj
      )
    ),
    file.path(df_dir, "Pump_CGMGlucoseValue.txt")
  )
  writeLines(
    c(
      "PtID|RecID|DataDtTm|BolusAmount|DataDtTm_adjusted|BolusType",
      sprintf("5|1|%s|1.8||Standard", dt_raw[4])
    ),
    file.path(df_dir, "Pump_BolusDelivered.txt")
  )
  writeLines(
    c(
      "PtID|RecID|DataDtTm|CommandedBasalRate|DataDtTm_adjusted",
      sprintf("5|%d|%s|0.8|", seq_along(secs), dt_raw)
    ),
    file.path(df_dir, "Pump_BasalRateChange.txt")
  )

  zip_path <- file.path(td, "dclp3.zip")
  write_store_zip(zip_path, src_dir, list.files(src_dir, recursive = TRUE))

  pq_path <- file.path(td, "train.parquet")
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  tr_df <- data.frame(
    source_file = "DCLP3",
    id = "5",
    date = base_t + secs + 300,
    CGM = as.numeric(110L + seq_along(secs)),
    bolus = ifelse(seq_along(secs) == 4L, 1.8, 0.0),
    basal = 0.067,
    insulin_type_bolus = "Humalog (Lispro)",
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
    audit_dclp3(
      zip_path,
      pq_path,
      out_dir,
      expected_source_sha256 = strrep("0", 64)
    ),
    "SHA-256"
  )
  files <- audit_dclp3(zip_path, pq_path, out_dir)
  expect_true(all(file.exists(files)))
  origins <- utils::read.csv(file.path(out_dir, "dclp3_origins.csv"))
  paired <- origins[origins$tier == "paired_certified_no_ext", ]
  expect_equal(paired$subjects, 1L)
  expect_equal(paired$linked_ticks, 30L)
  expect_equal(paired$origins_1h_hist, 7L)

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
  expect_error(audit_dclp3(zip_path, pq_bad, out_dir), "training only")
})
