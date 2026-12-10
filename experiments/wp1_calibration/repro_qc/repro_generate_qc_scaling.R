#!/usr/bin/env Rscript
# Minimal reproduction of the OpenProblems `reporting/generate_qc` scaling discrepancy.
#
# Run inside the pinned container (see run_repro.sh). Nothing in `target/`, `work/` or any
# installed package is modified: the pinned functions are *sourced read-only* from a copy of the
# FUNCTIONS block of the executed `.viash_script.R`.
#
# Usage: Rscript repro_generate_qc_scaling.R <pinned_functions.R> <results.json> <method_info.json> <metric_info.json> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
pinned_functions <- args[[1]]
results_path <- args[[2]]
method_info_path <- args[[3]]
metric_info_path <- args[[4]]
out_dir <- args[[5]]

`%||%` <- rlang::`%||%`

cat("R:", R.version.string, "\n")
cat("dplyr:", as.character(utils::packageVersion("dplyr")), "\n\n")

# ------------------------------------------------------------------------------------------
# Part 1 - three-row toy example, no OpenProblems code at all
# ------------------------------------------------------------------------------------------
cat("=== Part 1: toy example ===\n")
toy <- tibble::tibble(method = c("positive", "negative", "bad_model"), scaled_value = c(0, 1, 7.05))
maximize <- FALSE # a length-1 logical, exactly like `metric_maximize[[.metric]]`

cat("length(ifelse(maximize, x, 1 - x)) =", length(ifelse(maximize, toy$scaled_value, 1 - toy$scaled_value)), "\n")
toy_out <- toy |>
  dplyr::mutate(
    pinned = ifelse(maximize, scaled_value, 1 - scaled_value), # as in generate_qc
    corrected = if (maximize) scaled_value else 1 - scaled_value # length-preserving
  )
print(as.data.frame(toy_out))

# ------------------------------------------------------------------------------------------
# Part 2 - the real benchmark results through the pinned function, verbatim
# ------------------------------------------------------------------------------------------
cat("\n=== Part 2: real results through the pinned check_metric_scaling() ===\n")
source(pinned_functions) # defines create_qc_entry, check_metric_scaling, ...

results <- jsonlite::read_json(results_path, simplifyVector = TRUE)
method_info <- jsonlite::read_json(method_info_path)
metric_info <- jsonlite::read_json(metric_info_path)

results_long <- results |>
  dplyr::select(dataset_name, method_name, metric_names, metric_values) |>
  tidyr::unnest_longer(c("metric_names", "metric_values")) |>
  dplyr::rename(metric_name = metric_names, metric_value = metric_values) |>
  dplyr::filter(!is.na(metric_value))

method_names <- purrr::map_chr(method_info, "name")
metric_names <- purrr::map_chr(metric_info, "name")
is_control <- purrr::map_lgl(method_info, \(.m) .m$type == "control_method")
control_methods <- method_names[is_control]
metric_maximize <- purrr::map_lgl(metric_info, "maximize") |> purrr::set_names(metric_names)
cat("control methods:", paste(control_methods, collapse = ", "), "\n")
print(metric_maximize)

# (a) what the pinned function reports
pinned_checks <- purrr::map(metric_names, function(.metric) {
  check_metric_scaling(results_long, .metric, control_methods, "repro", maximize = metric_maximize[[.metric]])
}) |> purrr::list_flatten()
pinned_tbl <- purrr::map_dfr(pinned_checks, \(.x) tibble::tibble(label = .x$label, value = .x$value, severity = .x$severity))
cat("\nPinned QC scaling entries (first 9):\n")
print(as.data.frame(head(pinned_tbl, 9)))

# (b) the same arithmetic, row by row, with the pinned and a length-preserving reversal
per_row <- purrr::map_dfr(metric_names, function(.metric) {
  maximize <- metric_maximize[[.metric]]
  metric_results <- results_long |> dplyr::filter(metric_name == .metric)
  control_range <- metric_results |>
    dplyr::filter(method_name %in% control_methods) |>
    dplyr::group_by(dataset_name) |>
    dplyr::summarise(control_min = min(metric_value), control_max = max(metric_value))
  metric_results |>
    dplyr::left_join(control_range, by = "dataset_name") |>
    dplyr::mutate(
      row_in_metric = dplyr::row_number(),
      raw_scaled = (metric_value - control_min) / (control_max - control_min),
      pinned_scaled = ifelse(maximize, raw_scaled, 1 - raw_scaled),
      corrected_scaled = if (maximize) raw_scaled else 1 - raw_scaled
    )
})
cat("\nPer-row comparison (pinned vs corrected):\n")
print(as.data.frame(per_row |> dplyr::select(metric_name, row_in_metric, method_name, metric_value, pinned_scaled, corrected_scaled)), digits = 6)

# (c) the QC summary a corrected implementation would have produced
corrected_summary <- per_row |>
  dplyr::group_by(metric_name) |>
  dplyr::summarise(
    n_scores = dplyr::n(),
    pinned_n_outside = sum(pinned_scaled < 0 | pinned_scaled > 1),
    corrected_n_outside = sum(corrected_scaled < 0 | corrected_scaled > 1),
    corrected_pct_outside = mean(corrected_scaled < 0 | corrected_scaled > 1),
    pinned_worst = min(pinned_scaled),
    corrected_worst = min(corrected_scaled),
    corrected_best = max(corrected_scaled)
  )
cat("\nQC summary, pinned vs corrected:\n")
print(as.data.frame(corrected_summary), digits = 6)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(per_row, file.path(out_dir, "qc_scaling_per_row.csv"), row.names = FALSE)
utils::write.csv(corrected_summary, file.path(out_dir, "qc_scaling_summary.csv"), row.names = FALSE)
utils::write.csv(pinned_tbl, file.path(out_dir, "qc_scaling_pinned_entries.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------------------
# Part 3 - order dependence: the reported value is whatever row comes first
# ------------------------------------------------------------------------------------------
cat("\n=== Part 3: the pinned result depends on row order ===\n")
order_test <- purrr::map_dfr(c("technical_duplicate", "mean_shift", "no_change"), function(.first) {
  reordered <- dplyr::bind_rows(
    results_long |> dplyr::filter(method_name == .first),
    results_long |> dplyr::filter(method_name != .first)
  )
  checks <- check_metric_scaling(reordered, "mse", control_methods, "repro", maximize = FALSE)
  tibble::tibble(
    first_row_method = .first,
    pinned_pct_outside = checks[[1]]$value,
    pinned_message_worst = sub(".*Worst score: ([^\n]+)\n.*", "\\1", checks[[2]]$message)
  )
})
print(as.data.frame(order_test))
utils::write.csv(order_test, file.path(out_dir, "qc_scaling_order_dependence.csv"), row.names = FALSE)
cat("\nDone.\n")
