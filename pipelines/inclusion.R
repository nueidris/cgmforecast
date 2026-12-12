write_inclusion <- function(intake, timeline, output_dir) {
  read_table <- function(files, name) {
    utils::read.csv(
      files[match(name, basename(files))],
      stringsAsFactors = FALSE
    )
  }
  inventory <- read_table(intake, "inventory.csv")
  files <- read_table(intake, "files.csv")
  availability <- read_table(timeline, "timeline_time.csv")
  # Count individuals with a valid cell, not every person in the source.
  stages <- lapply(c("train", "test"), function(split) {
    x <- inventory[inventory$split == split, ]
    t <- availability[availability$split == split, ]
    data.frame(
      split = split,
      criterion = c(
        "local file metadata",
        "public source label",
        "unique positive finite harmonized CGM",
        "verified native five-minute observation with mg/dL provenance",
        "verified rapid-acting bolus and recording coverage",
        "continuous AR and insulin histories",
        "four observed targets"
      ),
      rows_or_origins = c(
        files$intake_rows[files$split == split],
        sum(x$n_rows),
        sum(t$valid_harmonized_times),
        NA,
        NA,
        NA,
        NA
      ),
      source_subjects = c(
        NA,
        sum(x$subjects),
        sum(t$individuals_with_valid_time),
        NA,
        NA,
        NA,
        NA
      ),
      status = c(
        "unverified intake",
        "public-label screen",
        "nonmissing on harmonized grid",
        "native-row crosswalk pending",
        rep("pending upstream evidence", 3)
      )
    )
  })
  path <- file.path(output_dir, "inclusion.csv")
  utils::write.csv(
    as.data.frame(data.table::rbindlist(stages)),
    path,
    row.names = FALSE,
    na = ""
  )
  path
}
