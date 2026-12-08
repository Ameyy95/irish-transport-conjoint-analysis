script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) {
  stop("Run this entry point with Rscript so the project folder can be located.")
}
project_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1L]])))
setwd(project_dir)

required_packages <- c("tidyverse", "survival")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing required R packages: ", paste(missing_packages, collapse = ", "),
    ". Install them with install.packages()."
  )
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
})

seed <- 20261208
n_respondents <- 400L
tasks_per_respondent <- 8L
train_share <- 0.80
set.seed(seed)

data_dir <- file.path(project_dir, "data")
output_dir <- file.path(project_dir, "outputs")
dir.create(data_dir, showWarnings = FALSE)
dir.create(output_dir, showWarnings = FALSE)

profiles <- tidyr::crossing(
  fare_eur = c(2, 3, 4),
  time_min = c(25, 35, 45),
  emissions = c("standard", "low_emission")
)

respondents <- tibble(
  respondent_id = sprintf("R%03d", seq_len(n_respondents)),
  fare_preference = rnorm(n_respondents, mean = -0.75, sd = 0.20),
  time_preference = rnorm(n_respondents, mean = -0.075, sd = 0.020),
  emissions_preference = rnorm(n_respondents, mean = 0.55, sd = 0.25)
)

survey <- purrr::map_dfr(seq_len(n_respondents), function(i) {
  respondent <- respondents[i, ]

  purrr::map_dfr(seq_len(tasks_per_respondent), function(task_number) {
    task_profiles <- profiles[sample.int(nrow(profiles), 2L), , drop = FALSE]
    task_profiles <- task_profiles[sample.int(2L), , drop = FALSE]
    task_profiles <- task_profiles |>
      mutate(
        option_order = row_number(),
        option_id = as.character(option_order),
        respondent_id = respondent$respondent_id,
        task_id = sprintf("%s_T%02d", respondent$respondent_id, task_number)
      )

    emissions_indicator <- as.integer(task_profiles$emissions == "low_emission")
    utility <- respondent$fare_preference * task_profiles$fare_eur +
      respondent$time_preference * task_profiles$time_min +
      respondent$emissions_preference * emissions_indicator
    gumbel_noise <- -log(-log(runif(nrow(task_profiles))))
    chosen_order <- which.max(utility + gumbel_noise)

    task_profiles |>
      mutate(chosen = as.integer(option_order == chosen_order)) |>
      select(
        respondent_id, task_id, option_id, option_order,
        fare_eur, time_min, emissions, chosen
      )
  })
})

survey <- survey |>
  mutate(
    respondent_id = as.character(respondent_id),
    task_id = as.character(task_id),
    option_id = as.character(option_id),
    emissions = factor(emissions, levels = c("standard", "low_emission"))
  )

task_checks <- survey |>
  group_by(task_id) |>
  summarise(
    option_count = n(),
    chosen_count = sum(chosen),
    distinct_profiles = n_distinct(
      paste(fare_eur, time_min, emissions, sep = "|")
    ),
    .groups = "drop"
  )
stopifnot(
  nrow(survey) == n_respondents * tasks_per_respondent * 2L,
  nrow(task_checks) == n_respondents * tasks_per_respondent,
  all(task_checks$option_count == 2L),
  all(task_checks$chosen_count == 1L),
  all(task_checks$distinct_profiles == 2L),
  setequal(unique(survey$fare_eur), c(2, 3, 4)),
  setequal(unique(survey$time_min), c(25, 35, 45)),
  setequal(as.character(unique(survey$emissions)), c("standard", "low_emission"))
)

survey_path <- file.path(data_dir, "simulated_choice_survey.csv")
readr::write_csv(survey, survey_path)

respondent_ids <- sort(unique(survey$respondent_id))
train_ids <- sample(respondent_ids, size = floor(train_share * length(respondent_ids)))
test_ids <- setdiff(respondent_ids, train_ids)
stopifnot(length(intersect(train_ids, test_ids)) == 0L)
stopifnot(setequal(c(train_ids, test_ids), respondent_ids))

train_data <- survey |> filter(respondent_id %in% train_ids)
test_data <- survey |> filter(respondent_id %in% test_ids)
stopifnot(
  n_distinct(train_data$respondent_id) == length(train_ids),
  n_distinct(test_data$respondent_id) == length(test_ids),
  length(intersect(unique(train_data$task_id), unique(test_data$task_id))) == 0L,
  all(test_data$task_id %in% unique(survey$task_id))
)

model <- survival::clogit(
  chosen ~ fare_eur + time_min + emissions +
    strata(task_id) + cluster(respondent_id),
  data = train_data,
  method = "efron"
)

beta <- stats::coef(model)
robust_vcov <- stats::vcov(model)
stopifnot(all(is.finite(beta)), all(is.finite(robust_vcov)))

coefficient_table <- tibble(
  term = names(beta),
  estimate = as.numeric(beta),
  std_error = sqrt(diag(robust_vcov)[names(beta)])
) |>
  mutate(
    conf_low = estimate - 1.96 * std_error,
    conf_high = estimate + 1.96 * std_error,
    p_value = 2 * stats::pnorm(abs(estimate / std_error), lower.tail = FALSE),
    attribute = recode(
      term,
      fare_eur = "Fare (+€1)",
      time_min = "Journey time (+1 minute)",
      emissionslow_emission = "Low-emission vs standard",
      .default = term
    )
  )

score_options <- function(data, coefficients) {
  design <- stats::model.matrix(
    ~ fare_eur + time_min + emissions,
    data = data
  )
  missing_terms <- setdiff(names(coefficients), colnames(design))
  if (length(missing_terms) > 0L) {
    stop("Prediction design is missing model terms: ",
         paste(missing_terms, collapse = ", "))
  }

  data |>
    mutate(
      score = as.numeric(
        design[, names(coefficients), drop = FALSE] %*% coefficients
      )
    ) |>
    group_by(task_id) |>
    mutate(predicted_probability = exp(score - max(score)) /
             sum(exp(score - max(score)))) |>
    ungroup()
}

scored_test <- score_options(test_data, beta)
task_predictions <- scored_test |>
  arrange(task_id, desc(score), option_order) |>
  group_by(task_id) |>
  summarise(
    predicted_option = first(option_id),
    actual_option = option_id[which(chosen == 1L)[1L]],
    .groups = "drop"
  )

test_accuracy <- mean(task_predictions$predicted_option == task_predictions$actual_option)
test_log_loss <- scored_test |>
  filter(chosen == 1L) |>
  summarise(value = -mean(log(pmax(predicted_probability, 1e-15)))) |>
  pull(value)
baseline_accuracy <- 0.50
baseline_log_loss <- -log(0.50)

metrics <- tibble(
  metric = c(
    "training_respondents", "test_respondents", "test_choice_tasks",
    "test_accuracy", "50_50_baseline_accuracy",
    "accuracy_difference_percentage_points",
    "relative_accuracy_increase_vs_50_50_baseline_percent",
    "test_log_loss", "50_50_baseline_log_loss",
    "log_loss_reduction_percent"
  ),
  value = c(
    length(train_ids), length(test_ids), nrow(task_predictions),
    test_accuracy, baseline_accuracy,
    (test_accuracy - baseline_accuracy) * 100,
    (test_accuracy - baseline_accuracy) / baseline_accuracy * 100,
    test_log_loss, baseline_log_loss,
    (baseline_log_loss - test_log_loss) / baseline_log_loss * 100
  )
)
readr::write_csv(metrics, file.path(output_dir, "evaluation_metrics.csv"))
readr::write_csv(
  coefficient_table,
  file.path(output_dir, "coefficient_estimates.csv")
)

effect_plot <- ggplot(
  coefficient_table,
  aes(x = estimate, y = forcats::fct_reorder(attribute, estimate))
) +
  geom_vline(xintercept = 0, colour = "grey65", linetype = "dashed") +
  geom_segment(
    aes(x = conf_low, xend = conf_high, yend = forcats::fct_reorder(attribute, estimate)),
    linewidth = 0.8,
    colour = "#2878A5"
  ) +
  geom_point(size = 2.8, colour = "#153E5C") +
  labs(
    title = "Estimated effects on service choice",
    subtitle = "Conditional-logit coefficients; bars show respondent-clustered 95% confidence intervals",
    x = "Change in choice utility (log-odds scale)",
    y = NULL,
    caption = "Fare and time are per-unit effects; emissions compares low-emission with standard."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    text = element_text(colour = "#263746"),
    plot.title = element_text(colour = "#153E5C", face = "bold")
  )

ggsave(
  file.path(output_dir, "estimated_attribute_effects.png"),
  plot = effect_plot,
  width = 8.5,
  height = 5,
  dpi = 160
)

reference <- tibble(
  service_package = "Reference",
  fare_eur = 3,
  time_min = 35,
  emissions = "standard"
)
alternatives <- tibble(
  service_package = c("Cheaper", "Faster", "Low-emission"),
  fare_eur = c(2, 3, 3),
  time_min = c(35, 25, 35),
  emissions = c("standard", "standard", "low_emission")
)

model_score <- function(fare_eur, time_min, emissions, coefficients) {
  profile <- tibble(
    fare_eur = fare_eur,
    time_min = time_min,
    emissions = factor(emissions, levels = c("standard", "low_emission"))
  )
  design <- stats::model.matrix(~ fare_eur + time_min + emissions, data = profile)
  as.numeric(design[, names(coefficients), drop = FALSE] %*% coefficients)
}

reference_score <- model_score(
  reference$fare_eur, reference$time_min, reference$emissions, beta
)
planning_comparison <- alternatives |>
  mutate(
    comparator = "Reference",
    reference_fare_eur = reference$fare_eur,
    reference_time_min = reference$time_min,
    reference_emissions = as.character(reference$emissions),
    service_score = purrr::pmap_dbl(
      list(fare_eur, time_min, emissions),
      ~ model_score(..1, ..2, ..3, beta)
    ),
    probability_service_preferred = plogis(service_score - reference_score),
    probability_reference_preferred = 1 - probability_service_preferred
  ) |>
  select(-service_score)
stopifnot(
  all(abs(
    planning_comparison$probability_service_preferred +
      planning_comparison$probability_reference_preferred - 1
  ) < 1e-12)
)
readr::write_csv(
  planning_comparison,
  file.path(output_dir, "planning_comparison.csv")
)

probability_plot <- ggplot(
  planning_comparison,
  aes(
    x = forcats::fct_reorder(service_package, probability_service_preferred),
    y = probability_service_preferred
  )
) +
  geom_col(fill = "#2878A5", width = 0.68) +
  geom_hline(yintercept = 0.5, colour = "grey55", linetype = "dashed") +
  geom_text(
    aes(
      y = probability_service_preferred + 0.035,
      label = scales::percent(probability_service_preferred, accuracy = 1)
    ),
    vjust = 0,
    size = 3.8,
    colour = "#153E5C"
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::percent,
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    title = "Predicted preference in head-to-head comparisons",
    subtitle = "Each proposed package is compared with the same €3, 35-minute, standard-emission reference",
    x = NULL,
    y = "Model-predicted probability of choosing the proposed package",
    caption = "Preference estimates under the synthetic survey assumptions; not forecasts of real ridership."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    text = element_text(colour = "#263746"),
    plot.title = element_text(colour = "#153E5C", face = "bold")
  )

ggsave(
  file.path(output_dir, "service_package_probabilities.png"),
  plot = probability_plot,
  width = 8.5,
  height = 5,
  dpi = 160
)

fare_row <- coefficient_table |> filter(term == "fare_eur")
time_row <- coefficient_table |> filter(term == "time_min")
emissions_row <- coefficient_table |> filter(term == "emissionslow_emission")
wtp_lines <- character()

if (fare_row$estimate < 0 && fare_row$conf_high < 0) {
  wtp_estimates <- tibble(
    trade_off = c("10 minutes saved", "Low-emission rather than standard"),
    numerator_term = c("time_min", "emissionslow_emission"),
    numerator_scale = c(10, -1)
  ) |>
    mutate(
      numerator = beta[numerator_term] * numerator_scale,
      value = numerator / beta["fare_eur"],
      gradient_fare = -numerator / beta["fare_eur"]^2,
      gradient_numerator = numerator_scale / beta["fare_eur"]
    )

  wtp_estimates <- wtp_estimates |>
    rowwise() |>
    mutate(
      variance = gradient_fare^2 * robust_vcov["fare_eur", "fare_eur"] +
        gradient_numerator^2 *
          robust_vcov[numerator_term, numerator_term] +
        2 * gradient_fare * gradient_numerator *
          robust_vcov["fare_eur", numerator_term],
      std_error = sqrt(max(variance, 0)),
      conf_low = value - 1.96 * std_error,
      conf_high = value + 1.96 * std_error
    ) |>
    ungroup()

  for (i in seq_len(nrow(wtp_estimates))) {
    row <- wtp_estimates[i, ]
    if (is.finite(row$value) && is.finite(row$conf_low) &&
        row$conf_low > 0 && is.finite(row$conf_high)) {
      wtp_lines <- c(
        wtp_lines,
        sprintf(
          "- Estimated fare trade-off for %s: €%.2f (delta-method 95%% CI €%.2f to €%.2f).",
          row$trade_off, row$value, row$conf_low, row$conf_high
        )
      )
    } else {
      wtp_lines <- c(
        wtp_lines,
        sprintf("- Fare trade-off for %s omitted because its estimate is unstable.", row$trade_off)
      )
    }
  }
} else {
  wtp_lines <- c(
    "- Fare trade-offs omitted: the fare coefficient does not support a stable negative interpretation."
  )
}

package_lines <- purrr::pmap_chr(
  planning_comparison,
  function(service_package, fare_eur, time_min, emissions, comparator,
           reference_fare_eur, reference_time_min, reference_emissions,
           probability_service_preferred, probability_reference_preferred) {
    emissions_label <- ifelse(emissions == "low_emission", "low-emission", "standard")
    sprintf(
      "- %s (€%s, %s min, %s): %s%% predicted preference versus the reference (%s%%).",
      service_package, fare_eur, time_min, emissions_label,
      round(100 * probability_service_preferred),
      round(100 * probability_reference_preferred)
    )
  }
)

brief <- c(
  "# Planning brief: Irish commuter service preferences",
  "",
  "## Decision question",
  "How do fictional commuters trade off fare, journey time and emissions when choosing between two displayed services?",
  "",
  "## Headline findings",
  sprintf(
    "- The held-out model correctly ranked the chosen option in %.1f%% of tasks, versus 50.0%% for a 50/50 benchmark (a %+0.1f percentage-point difference; a %+0.1f%% relative increase over that baseline).",
    100 * test_accuracy,
    (test_accuracy - 0.5) * 100,
    (test_accuracy - 0.5) / 0.5 * 100
  ),
  sprintf(
    "- Test log loss was %.3f, compared with %.3f for the 50/50 benchmark; lower is better (%.1f%% reduction).",
    test_log_loss, baseline_log_loss,
    (baseline_log_loss - test_log_loss) / baseline_log_loss * 100
  ),
  package_lines,
  "",
  "## Trade-offs",
  wtp_lines,
  "",
  "## What a planner could test next",
  "Use these fictional results to frame a small real stated-preference pilot: test whether the same fare, time and emissions trade-offs appear across commuter groups, and check that the proposed service descriptions are understandable. Validate against observed choices or a real pilot before using results in a service or budget decision.",
  "",
  "## Method and limitations",
  sprintf(
    "The analysis simulated %s fictional commuters, each answering %s forced-choice tasks with two distinct profiles. Survey-assumption levels were fares of €2/€3/€4 one way, journey times of 25/35/45 minutes, and standard/low-emission services. A single conditional-logit model was fitted to %s respondents and evaluated on %s entirely held-out respondents; standard errors are clustered by respondent.",
    n_respondents, tasks_per_respondent, length(train_ids), length(test_ids)
  ),
  "Fare and time are treated as having constant marginal effects across the tested levels. Each task forces a choice between the two displayed options, so the survey does not capture choosing neither, switching to another mode, service availability, or real-world constraints. The simulated choice accuracy measures recovery of choices generated by this simulation; it is not evidence of improved real-world transport planning.",
  sprintf(
    "The %+0.1f%% relative accuracy increase is measured only against the 50%% baseline for predicting synthetic responses. Despite its similar numerical size, it does not verify the draft CV claim of a 40%% improvement in real-world planning accuracy; that claim remains unverified.",
    (test_accuracy - baseline_accuracy) / baseline_accuracy * 100
  ),
  "",
  "## Files",
  "The synthetic row-per-option data are in `data/simulated_choice_survey.csv`. Evaluation metrics, coefficient estimates, and the explicit package comparison are in `outputs/`; exportable charts are `outputs/estimated_attribute_effects.png` and `outputs/service_package_probabilities.png`."
)
writeLines(brief, file.path(output_dir, "planning_brief.md"))

cat("Analysis complete.\n")
cat("Survey rows:", nrow(survey), "\n")
cat("Training respondents:", length(train_ids), "| Test respondents:", length(test_ids), "\n")
cat(sprintf(
  "Test task accuracy: %.3f (50/50 baseline: %.3f; difference: %+.1f pp)\n",
  test_accuracy, baseline_accuracy, (test_accuracy - baseline_accuracy) * 100
))
cat(sprintf(
  "Test log loss: %.3f (50/50 baseline: %.3f)\n",
  test_log_loss, baseline_log_loss
))
cat("Outputs:", normalizePath(output_dir), "\n")
