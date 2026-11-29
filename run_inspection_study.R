source("inspection_model.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) {
  stop("Usage: Rscript run_inspection_study.R [output-directory] [replicates]")
}
output_dir <- if (length(args) >= 1L) args[1] else "inspection_results"
replicates <- if (length(args) == 2L) as.integer(args[2]) else 500L
if (is.na(replicates) || replicates < 2L) stop("Replicates must be at least 2")
if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) {
  stop("Could not create output directory: ", output_dir)
}

seed <- 20261129L
set.seed(seed)
config <- inspection_config()
scenarios <- expand.grid(center = c(2500, 3500, 5000),
                         true_sd = c(0.15, 0.30, 0.45))
scenarios$scenario <- sprintf("center_%d_sd_%03d", scenarios$center,
                              round(100 * scenarios$true_sd))
scenarios$customer <- "standard"
scenarios$true_sensitivity <- config$sensitivity
scenarios$true_susceptibility <- config$defect_probability
small <- expand.grid(center = c(2500, 3500, 5000),
                     customer = c("small_typical", "small_unusual"),
                     stringsAsFactors = FALSE)
small$true_sd <- 0.15
small$scenario <- paste0(small$customer, "_", small$center)
small$true_sensitivity <- config$sensitivity
small$true_susceptibility <- config$defect_probability
misspecified <- data.frame(center = c(3500, 3500), true_sd = c(0.30, 0.30),
                           scenario = c("lower_sensitivity", "higher_susceptibility"),
                           customer = c("standard", "standard"),
                           true_sensitivity = c(0.90, 0.95),
                           true_susceptibility = c(0.02, 0.03))
same_customers <- data.frame(center = 3500, true_sd = 0.15, scenario = "identical_customers",
                             customer = "identical", true_sensitivity = 0.95,
                             true_susceptibility = 0.02)
scenarios <- rbind(scenarios, same_customers[names(scenarios)], small[names(scenarios)],
                   misspecified[names(scenarios)])
policies <- c("Equal", "Fully pooled", "Separate risk", "Hierarchical risk",
              "Equal independent")
metrics <- c("detections", "detections_after_5", "customer_detections",
             "customer_inspections", "false_indications", "mean_squared_error",
             "focus_mean_squared_error", "mse_after_5", "focus_mse_after_5",
             "final_mse", "focus_final_mse", "information_gain")
model_family <- function(policy) {
  if (policy == "Fully pooled") return("common")
  if (policy %in% c("Separate risk", "Equal independent")) return("separate")
  "hierarchical"
}

results <- list()
parameters <- vector("list", nrow(scenarios))
index <- 0L
for (i in seq_len(nrow(scenarios))) {
  scenario <- scenarios[i, ]
  scenario_config <- config
  if (scenario$customer %in% c("small_typical", "small_unusual")) {
    scenario_config$available <- c(12L, 60L, 60L, 60L)
    scenario_config$history_counts <- c(0L, 60L, 60L, 60L)
    scenario_config$focus_customer <- 1L
  }
  beta <- beta_risk_parameters(scenario$center, scenario$true_sd, scenario_config)
  parameters[[i]] <- data.frame(
    scenario, beta_alpha = beta$alpha, beta_beta = beta$beta,
    mean_crack_probability = scenario$true_susceptibility * beta$mean,
    sd_crack_probability = scenario$true_susceptibility * sqrt(beta$variance),
    probability_outside_analysis_grid = beta$outside_grid)
  assumed_sds <- if (scenario$customer == "identical") config$region_sd else
    unique(c(config$region_sd, scenario$true_sd))
  for (replicate in seq_len(replicates)) {
    scales <- sample_beta_scales(beta, scenario_config)
    if (scenario$customer == "identical") scales <- rep(scales[1], scenario_config$customers)
    if (scenario$customer == "small_unusual") scales[1] <- scenario$center * 0.5
    world <- simulate_world(scenario_config, scales, scenario$true_sensitivity,
                            scenario$true_susceptibility)
    for (assumed_sd in assumed_sds) {
      scenario_config$region_sd <- assumed_sd
      outcomes <- lapply(policies, function(policy) {
        run_inspection_policy(world, policy, scenario_config)
      })
      stopifnot(all(is.finite(unlist(outcomes))),
                outcomes[[1]]["detections"] == outcomes[[2]]["detections"],
                outcomes[[1]]["detections"] == outcomes[[5]]["detections"],
                outcomes[[1]]["false_indications"] == outcomes[[2]]["false_indications"],
                outcomes[[1]]["false_indications"] == outcomes[[5]]["false_indications"])
      for (p in seq_along(policies)) {
        index <- index + 1L
        results[[index]] <- data.frame(
          scenario = scenario$scenario, assumed_sd = assumed_sd, replicate = replicate,
          policy = policies[p], as.list(outcomes[[p]]))
      }
    }
  }
  cat("Completed", scenario$scenario, "\n")
}
results <- do.call(rbind, results)
parameters <- do.call(rbind, parameters)
write.table(results, file.path(output_dir, "replicate_results.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(parameters, file.path(output_dir, "scenario_parameters.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

summary_rows <- contrast_rows <- list()
for (scenario in scenarios$scenario) {
  for (assumed_sd in unique(results$assumed_sd[results$scenario == scenario])) {
    data <- results[results$scenario == scenario & results$assumed_sd == assumed_sd, ]
    for (policy in policies) {
      selected <- data[data$policy == policy, ]
      for (metric in metrics) {
        values <- selected[[metric]]
        summary_rows[[length(summary_rows) + 1L]] <- data.frame(
          scenario = scenario, assumed_sd = assumed_sd, policy = policy, metric = metric,
          mean = mean(values), mc_se = sd(values) / sqrt(replicates))
        for (baseline in c("Equal", "Fully pooled", "Hierarchical risk")) {
          if (metric == "information_gain" && model_family(policy) != model_family(baseline)) next
          reference <- data[data$policy == baseline, ]
          stopifnot(identical(selected$replicate, reference$replicate))
          difference <- values - reference[[metric]]
          contrast_rows[[length(contrast_rows) + 1L]] <- data.frame(
            scenario = scenario, assumed_sd = assumed_sd, baseline = baseline,
            policy = policy, metric = metric, difference = mean(difference),
            mc_se = sd(difference) / sqrt(replicates))
        }
      }
    }
  }
}
summary <- do.call(rbind, summary_rows)
contrasts <- do.call(rbind, contrast_rows)
write.table(summary, file.path(output_dir, "summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(contrasts, file.path(output_dir, "paired_contrasts.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

value <- function(scenario, policy, metric) {
  row <- summary[summary$scenario == scenario & summary$assumed_sd == config$region_sd &
                   summary$policy == policy & summary$metric == metric, ]
  if (nrow(row) != 1L) stop("Missing or duplicate summary value")
  row$mean
}
format_best <- function(values, best = c("max", "min")) {
  best <- match.arg(best)
  labels <- sprintf("%.2f", values)
  displayed <- as.numeric(labels)
  extreme <- if (best == "max") max(displayed) else min(displayed)
  selected <- displayed == extreme
  labels[selected] <- sprintf("\\textbf{%s}", labels[selected])
  labels
}
table_lines <- c(
  "\\begin{tabular}{llrrrrrr}",
  "\\hline",
  "Fleet & Variation & \\multicolumn{3}{c}{Detected cracks} & \\multicolumn{3}{c}{MSE ($10^{-5}$)} \\\\",
  "center & & Equal & Indep. & Hier. & Pooled & Indep. & Hier. \\\\",
  "\\hline"
)
main <- scenarios[scenarios$customer %in% c("standard", "identical"), ]
for (i in seq_len(nrow(main))) {
  row <- main[i, ]
  center_label <- switch(row$scenario, lower_sensitivity = "$3500^{a}$",
                         higher_susceptibility = "$3500^{b}$",
                         identical_customers = "$3500^{c}$", as.character(row$center))
  variation_label <- if (row$customer == "identical") "--" else sprintf("%.2f", row$true_sd)
  detections <- format_best(c(value(row$scenario, "Equal", "detections"),
                              value(row$scenario, "Separate risk", "detections"),
                              value(row$scenario, "Hierarchical risk", "detections")))
  mse <- format_best(1e5 * c(value(row$scenario, "Fully pooled", "final_mse"),
                             value(row$scenario, "Equal independent", "final_mse"),
                             value(row$scenario, "Equal", "final_mse")), "min")
  table_lines <- c(table_lines, sprintf(
    "%s & %s & %s & %s & %s & %s & %s & %s \\\\",
    center_label, variation_label, detections[1], detections[2], detections[3],
    mse[1], mse[2], mse[3]))
}
table_lines <- c(table_lines, "\\hline", "\\end{tabular}")
writeLines(table_lines, file.path(output_dir, "summary_table.tex"))

table_lines <- c(
  "\\begin{tabular}{llrrrrrrr}",
  "\\hline",
  "Small & Fleet & \\multicolumn{3}{c}{Detected cracks} & \\multicolumn{2}{c}{Small-customer cracks} & \\multicolumn{2}{c}{Small MSE ($10^{-5}$)} \\\\",
  "customer & center & Equal & Indep. & Hier. & Equal & Hier. & Indep. & Hier. \\\\",
  "\\hline"
)
small_scenarios <- scenarios[scenarios$customer %in% c("small_typical", "small_unusual"), ]
for (i in seq_len(nrow(small_scenarios))) {
  row <- small_scenarios[i, ]
  label <- if (row$customer == "small_typical") "Typical" else "Unusual"
  detections <- format_best(c(value(row$scenario, "Equal", "detections"),
                              value(row$scenario, "Separate risk", "detections"),
                              value(row$scenario, "Hierarchical risk", "detections")))
  focus_detections <- format_best(c(value(row$scenario, "Equal", "customer_detections"),
                                    value(row$scenario, "Hierarchical risk", "customer_detections")))
  focus_mse <- format_best(1e5 * c(value(row$scenario, "Equal independent", "focus_final_mse"),
                                   value(row$scenario, "Equal", "focus_final_mse")), "min")
  table_lines <- c(table_lines, sprintf(
    "%s & %d & %s & %s & %s & %s & %s & %s & %s \\\\",
    label, row$center, detections[1], detections[2], detections[3],
    focus_detections[1], focus_detections[2], focus_mse[1], focus_mse[2]))
}
table_lines <- c(table_lines, "\\hline", "\\end{tabular}")
writeLines(table_lines, file.path(output_dir, "additional_table.tex"))

report <- c(
  "Beta-generated risk and Weibull-model inspection simulation",
  paste("Seed:", seed),
  paste("R:", R.version.string),
  paste("Replicates per scenario:", replicates),
  "Each replicate shares its world and historical data across policies and assumed dispersions.",
  "Equal independent uses independent estimates on the same observations as Equal.",
  "Final MSE is measured after round 15; mean MSE averages pre-inspection errors across rounds.",
  "KL values are not compared between common, separate, and hierarchical parameter distributions.",
  "Paired contrast MC SE is sd(within-world difference)/sqrt(replicates).",
  "The 1% false-positive rate applies to the first inspection; follow-up is not simulated.",
  "All scenarios are synthetic; none demonstrate in-service safety."
)
writeLines(report, file.path(output_dir, "study_report.txt"))
cat(paste(report, collapse = "\n"), "\n")
