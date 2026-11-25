source("inspection_model.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) {
  stop("Usage: Rscript run_inspection_study.R [output-directory] [replicates]")
}
output_dir <- if (length(args) >= 1L) args[1] else "inspection_results"
replicates <- if (length(args) == 2L) as.integer(args[2]) else 400L
if (is.na(replicates) || replicates < 2L) stop("Replicates must be at least 2")
if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) {
  stop("Could not create output directory: ", output_dir)
}

seed <- 20261125L
set.seed(seed)
config <- inspection_config()
scenarios <- list(
  heterogeneous = list(scales = c(1800, 2600, 3800, 6000), sensitivity = 0.85,
                       defect_probability = 0.25),
  homogeneous = list(scales = rep(3400, 4), sensitivity = 0.85,
                     defect_probability = 0.25),
  lower_detection = list(scales = c(1800, 2600, 3800, 6000), sensitivity = 0.65,
                         defect_probability = 0.25),
  lower_defect = list(scales = c(1800, 2600, 3800, 6000), sensitivity = 0.85,
                      defect_probability = 0.15)
)
policies <- c("Equal", "Separate risk", "Hierarchical risk", "Customer priority")
results <- vector("list", length(scenarios) * replicates * length(policies))
index <- 0L
for (scenario in names(scenarios)) {
  settings <- scenarios[[scenario]]
  for (replicate in seq_len(replicates)) {
    world <- simulate_world(config, settings$scales, settings$sensitivity,
                            settings$defect_probability)
    for (policy in policies) {
      outcome <- run_inspection_policy(world, policy, config)
      index <- index + 1L
      results[[index]] <- data.frame(scenario = scenario, replicate = replicate,
                                     policy = policy, as.list(outcome))
    }
  }
}
results <- do.call(rbind, results)
write.table(results, file.path(output_dir, "replicate_results.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

metrics <- c("detections", "customer_detections", "customer_inspections",
             "false_indications", "mean_squared_error")
summary_rows <- list()
contrast_rows <- list()
for (scenario in names(scenarios)) {
  scenario_data <- results[results$scenario == scenario, ]
  for (policy in policies) {
    selected <- scenario_data[scenario_data$policy == policy, ]
    for (metric in metrics) {
      values <- selected[[metric]]
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        scenario = scenario, policy = policy, metric = metric,
        mean = mean(values), mc_se = sd(values) / sqrt(replicates))
      for (baseline in c("Equal", "Hierarchical risk")) {
        reference <- scenario_data[scenario_data$policy == baseline, ]
        stopifnot(identical(selected$replicate, reference$replicate))
        difference <- values - reference[[metric]]
        contrast_rows[[length(contrast_rows) + 1L]] <- data.frame(
          scenario = scenario, baseline = baseline, policy = policy, metric = metric,
          difference = mean(difference), mc_se = sd(difference) / sqrt(replicates))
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

table_lines <- c(
  "\\begin{tabular}{llrrrr}",
  "\\hline",
  "Scenario & Rule & Detected & Priority & Priority & MSE \\\\",
  " & & cracks & cracks & inspections & ($10^{-3}$) \\\\",
  "\\hline"
)
for (scenario in names(scenarios)) {
  for (policy in policies) {
    row <- summary[summary$scenario == scenario & summary$policy == policy, ]
    value <- function(metric) row$mean[match(metric, row$metric)]
    scenario_name <- switch(scenario, heterogeneous = "Different regions",
                            homogeneous = "Same regions",
                            lower_detection = "Lower detection",
                            lower_defect = "Lower defect rate")
    table_lines <- c(table_lines, sprintf(
      "%s & %s & %.2f & %.2f & %.1f & %.2f \\\\",
      scenario_name, policy, value("detections"), value("customer_detections"),
      value("customer_inspections"), 1000 * value("mean_squared_error")))
  }
  table_lines <- c(table_lines, "\\hline")
}
table_lines <- c(table_lines, "\\end{tabular}")
writeLines(table_lines, file.path(output_dir, "summary_table.tex"))

report <- c(
  "Customer-prioritized inspection simulation",
  paste("Seed:", seed),
  paste("R:", R.version.string),
  paste("Replicates per scenario:", replicates),
  "One world per replicate is shared by all four policies.",
  "MSE is mean squared error of regional crack prevalence before inspection.",
  "Paired contrast MC SE is sd(within-world difference)/sqrt(replicates).",
  "All scenarios are synthetic; none demonstrate in-service safety."
)
writeLines(report, file.path(output_dir, "study_report.txt"))
cat(paste(report, collapse = "\n"), "\n")
