# check_data_quality.R
# Standalone data quality checks for processed analysis data

source(file.path("R", "00_setup.R"))

log_message("Starting data quality checks.")

if (!file.exists(CONFIG$processed_dataset)) {
  stop("Processed dataset not found: ", CONFIG$processed_dataset)
}

df <- readRDS(CONFIG$processed_dataset)

checks <- list()

checks$row_count <- tibble::tibble(
  check = "row_count",
  value = nrow(df)
)

checks$column_count <- tibble::tibble(
  check = "column_count",
  value = ncol(df)
)

if ("oa21cd" %in% names(df)) {
  checks$duplicate_oa <- df |>
    dplyr::count(.data$oa21cd, name = "n") |>
    dplyr::filter(.data$n > 1) |>
    dplyr::summarise(
      check = "duplicate_oa21cd",
      value = n()
    )
} else {
  checks$duplicate_oa <- tibble::tibble(
    check = "oa21cd_missing",
    value = NA_real_
  )
}

missingness <- missingness_table(df)

safe_write_csv(
  missingness,
  path("outputs", "tables", "dq_missingness.csv")
)

numeric_vars <- names(df)[purrr::map_lgl(df, is.numeric)]

numeric_summary <- numeric_summary_table(df, numeric_vars)

safe_write_csv(
  numeric_summary,
  path("outputs", "tables", "dq_numeric_summary.csv")
)

prop_vars <- names(df)[
  stringr::str_detect(names(df), "^share_|_share$|prop|proportion|density")
]

prop_checks <- range_check_prop(df, prop_vars)

safe_write_csv(
  prop_checks,
  path("outputs", "tables", "dq_proportion_range_checks.csv")
)

if ("region" %in% names(df)) {
  region_missing <- tibble::tibble(
    check = "region_missing_pct",
    value = mean(is.na(df$region)) * 100
  )

  checks$region_missing <- region_missing
}

check_summary <- dplyr::bind_rows(checks)

safe_write_csv(
  check_summary,
  path("outputs", "tables", "dq_check_summary.csv")
)

log_message("Data quality checks complete.")
