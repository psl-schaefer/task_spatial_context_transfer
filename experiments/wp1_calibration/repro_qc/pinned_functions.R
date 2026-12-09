#                               FUNCTIONS
################################################################################

create_qc_entry <- function(
  category,
  label,
  value,
  severity_value,
  condition,
  message
) {
  # If values are missing, set to -1
  # This can happen if a method/metric is not run and therefore has no results
  if (is.null(value) || is.na(value) || length(value) == 0) {
    value <- -1
  }

  if (is.infinite(value)) {
    warning(
      "QC value for check \"", label, "\" is infinite, setting to ", sign(value) * 1e6,
      immediate. = TRUE,
      call. = FALSE
    )
    value <- sign(value) * 1e6
  }

  if (
    is.null(severity_value) ||
      is.na(severity_value) ||
      length(severity_value) == 0
  ) {
    severity_value <- -1
  }

  if (is.infinite(severity_value)) {
    warning(
      "QC severity value for check \"", label, "\" is infinite, setting to ", sign(severity_value) * 1e6,
      immediate. = TRUE,
      call. = FALSE
    )
    severity_value <- sign(severity_value) * 1e6
  }

  severity <- dplyr::case_when(
    severity_value < 0 ~ 3L,
    severity_value < 1 ~ 0L,
    severity_value < 2 ~ 1L,
    severity_value < 3 ~ 2L,
    TRUE ~ 3L
  )

  list(
    category = category,
    label = label,
    value = value,
    severity = severity,
    severity_value = severity_value,
    condition = condition,
    message = message
  )
}

percent_missing <- function(items, field) {
  is_missing <- purrr::map_lgl(items, \(.item) {
    if (field == "references") {
      return(references_missing(.item))
    }

    field_value <- .item[[field]]
    is.null(field_value) ||
      is.na(field_value) ||
      (is.character(field_value) && field_value == "")
  })

  mean(is_missing)
}

references_missing <- function(item) {
  # Special case for control methods without references
  if ("type" %in% names(item) && item$type == "control_method") {
    return(FALSE)
  }

  references <- item$references
  if (length(references) == 0) {
    return(TRUE)
  }

  if (
    length(references) == 2 && all(c("doi", "bibtex") %in% names(references))
  ) {
    if (length(references$doi) == 0 && length(references$bibtex) == 0) {
      return(TRUE)
    }
  }

  return(FALSE)
}

check_info_fields <- function(info, type, expected_fields, task_name) {
  category <- paste(stringr::str_to_title(type), "info")

  purrr::map(expected_fields, function(.field) {
    pct_missing <- percent_missing(info, .field)
    create_qc_entry(
      category = category,
      label = paste0("Info field '", .field, "' % missing"),
      value = pct_missing,
      severity_value = ifelse(pct_missing > 0, 3.0, 0.0),
      condition = "pct_missing <= 0",
      message = paste0(
        category,
        " field '",
        .field,
        "' should be defined\n",
        "  Task: ",
        task_name,
        "\n",
        "  Field: ",
        .field,
        "\n",
        "  Percentage missing: ",
        round(pct_missing * 100, 0)
      )
    )
  })
}

check_missing_results <- function(
  results_long,
  name,
  type,
  n_datasets,
  n_methods,
  n_metrics,
  task_name
) {
  n_expected <- switch(
    type,
    "dataset" = n_methods * n_metrics,
    "method" = n_datasets * n_metrics,
    "metric" = n_datasets * n_methods
  )

  name_col <- paste0(type, "_name")
  n_results <- results_long |>
    dplyr::filter(!!rlang::sym(name_col) == name) |>
    nrow()
  pct_missing <- 1 - (n_results / n_expected)

  title <- type |>
    stringr::str_replace_all("_", " ") |>
    stringr::str_to_sentence()

  create_qc_entry(
    category = "Raw results",
    label = paste0(title, " '", name, "' % missing"),
    value = pct_missing,
    severity_value = pct_missing / 0.1,
    condition = "pct_missing <= 0.1",
    message = paste0(
      "Percentage of missing results should be less than 10%\n",
      "  Task: ",
      task_name,
      "\n",
      "  ",
      title,
      ": ",
      name,
      "\n",
      "  Number of results: ",
      n_results,
      "\n",
      "  Expected number of results: ",
      n_expected,
      "\n",
      "  Percentage missing: ",
      round(pct_missing * 100, 0),
      "%\n"
    )
  )
}

check_failed_processes <- function(results, name, type, task_name) {
  name_col <- paste0(type, "_name")
  results_name <- results |>
    dplyr::filter(!!rlang::sym(name_col) == name)

  n_expected <- nrow(results_name)
  n_succeeded <- sum(results_name$succeeded)
  pct_failed <- 1 - (n_succeeded / n_expected)

  title <- type |>
    stringr::str_replace_all("_", " ") |>
    stringr::str_to_sentence()

  create_qc_entry(
    category = "Raw results",
    label = paste0(title, " '", name, "' % failed"),
    value = pct_failed,
    severity_value = pct_failed / 0.1,
    condition = "pct_failed <= 0.1",
    message = paste0(
      "Percentage of failed processes should be less than 10%\n",
      "  Task: ",
      task_name,
      "\n",
      "  ",
      title,
      ": ",
      name,
      "\n",
      "  Succeeded processes: ",
      n_succeeded,
      "\n",
      "  Attempted processes: ",
      n_expected,
      "\n",
      "  Percentage failed: ",
      round(pct_failed * 100, 0),
      "%\n"
    )
  )
}

check_metric_scaling <- function(
  results_long,
  metric,
  control_methods,
  task_name,
  maximize
) {
  `%||%` <- rlang::`%||%`

  metric_results <- results_long |>
    dplyr::filter(metric_name == metric) |>
    dplyr::select(-metric_name)

  if (
    nrow(metric_results) == 0 ||
      !any(control_methods %in% metric_results$method_name)
  ) {
    return(list())
  }

  control_range <- metric_results |>
    dplyr::filter(
      method_name %in% control_methods
    ) |>
    dplyr::group_by(dataset_name) |>
    dplyr::summarise(
      control_min = min(metric_value),
      control_max = max(metric_value)
    )

  scaled_metrics <- metric_results |>
    dplyr::left_join(control_range, by = "dataset_name") |>
    dplyr::mutate(
      scaled_value = (metric_value - control_min) / (control_max - control_min),
      # Reverse metric values if lower is better
      scaled_value = ifelse(maximize, scaled_value, 1 - scaled_value),
      outside = scaled_value < 0 | scaled_value > 1,
      pct_outside = dplyr::case_when(
        scaled_value < 0 ~ 0 - scaled_value,
        scaled_value > 1 ~ scaled_value - 1,
        TRUE ~ NA
      )
    )

  pct_outside <- sum(scaled_metrics$outside) / nrow(scaled_metrics)
  worst_score <- min(scaled_metrics$scaled_value)
  worst_pct_outside <- if (!is.na(worst_score) && worst_score < 0) {
    max(scaled_metrics$pct_outside[scaled_metrics$scaled_value < 0])
  } else {
    0
  }
  best_score <- max(scaled_metrics$scaled_value)
  best_pct_outside <- if (!is.na(best_score) && best_score > 1) {
    max(scaled_metrics$pct_outside[scaled_metrics$scaled_value > 1])
  } else {
    0
  }

  metric_checks <- list(
    create_qc_entry(
      category = "Scaling",
      label = paste0("Metric '", metric, "' % outside range"),
      value = pct_outside,
      severity_value = pct_outside / 0.1,
      condition = "pct_outside <= 0.1",
      message = paste0(
        "Percentage of scaled scores outside control range should be less than 10%\n",
        "  Task: ",
        task_name,
        "\n",
        "  Metric: ",
        metric,
        "\n",
        "  Inside range: ",
        sum(!scaled_metrics$outside),
        "\n",
        "  Scaled scores: ",
        nrow(scaled_metrics),
        "\n",
        "  Percentage outside: ",
        round(pct_outside * 100, 0),
        "%\n"
      )
    ),
    create_qc_entry(
      category = "Scaling",
      label = paste0("Metric '", metric, "' worst score % outside range"),
      value = worst_pct_outside,
      severity_value = worst_pct_outside / 0.1,
      condition = "worst_pct_outside <= 0.1",
      message = paste0(
        "The worst scaled score should be less than 10% outside the control range\n",
        "  Task: ",
        task_name,
        "\n",
        "  Metric: ",
        metric,
        "\n",
        "  Worst score: ",
        worst_score,
        "\n",
        "  Percentage outside range: ",
        round(worst_pct_outside * 100, 0),
        "%\n"
      )
    ),
    create_qc_entry(
      category = "Scaling",
      label = paste0("Metric '", metric, "' best score % outside range"),
      value = best_pct_outside,
      severity_value = best_pct_outside / 0.1,
      condition = "best_pct_outside <= 0.1",
      message = paste0(
        "The best scaled score should be less than 10% outside the control range\n",
        "  Task: ",
        task_name,
        "\n",
        "  Metric: ",
        metric,
        "\n",
        "  Best score: ",
        best_score,
        "\n",
        "  Percentage outside range: ",
        round(best_pct_outside * 100, 0),
        "%\n"
      )
    )
  )

  method_metric_checks <- purrr::map(
    sort(unique(scaled_metrics$method_name)),
    function(.method) {
      check_method_metric_scaling(scaled_metrics, .method, task_name, metric)
    }
  ) |>
    purrr::list_flatten()

  c(metric_checks, method_metric_checks)
}

check_method_metric_scaling <- function(
  scaled_metrics,
  method,
  task_name,
  metric_name,
  maximize
) {
  method_scaled_metrics <- scaled_metrics |>
    dplyr::filter(method_name == method)

  worst_score <- min(method_scaled_metrics$scaled_value)
  worst_pct_outside <- if (!is.na(worst_score) && worst_score < 0) {
    max(method_scaled_metrics$pct_outside[
      method_scaled_metrics$scaled_value < 0
    ])
  } else {
    0
  }
  best_score <- max(method_scaled_metrics$scaled_value)
  best_pct_outside <- if (!is.na(worst_score) && best_score > 1) {
    max(method_scaled_metrics$pct_outside[
      method_scaled_metrics$scaled_value > 1
    ])
  } else {
    0
  }

  list(
    create_qc_entry(
      category = "Scaling",
      label = paste0("Worst '", metric_name, "' score for '", method, "'"),
      value = worst_score,
      severity_value = ifelse(worst_score < -1, worst_pct_outside, 0),
      condition = "worst_score < -1",
      message = paste0(
        "Method '",
        method,
        "' performs much worse than controls for metric' ",
        metric_name,
        "'\n",
        "  Task: ",
        task_name,
        "\n",
        "  Method: ",
        method,
        "\n",
        "  Metric: ",
        metric_name,
        "\n",
        "  Worst score: ",
        worst_score,
        "\n",
        "  Percentage outside range: ",
        round(worst_pct_outside * 100, 0),
        "%\n"
      )
    ),
    create_qc_entry(
      category = "Scaling",
      label = paste0("Best '", metric_name, "' score for '", method, "'"),
      value = best_score,
      severity_value = ifelse(best_score > 2, best_pct_outside, 0),
      condition = "best_score > 2",
      message = paste0(
        "Method '",
        method,
        "' performs much better than controls for metric '",
        metric_name,
        "'\n",
        "  Task: ",
        task_name,
        "\n",
        "  Method: ",
        method,
        "\n",
        "  Metric: ",
        metric_name,
        "\n",
        "  Best score: ",
        best_score,
        "\n",
        "  Percentage outside range: ",
        round(best_pct_outside * 100, 0),
        "%\n"
      )
    )
  )
}

