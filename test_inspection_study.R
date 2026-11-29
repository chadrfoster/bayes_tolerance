source("inspection_model.R")

config <- inspection_config()
model <- new_inspection_model(config)
initial_hyper <- model$hyper
initial_conditionals <- model$conditional
initial_risks <- predicted_cracks(model, config)
crack <- crack_probability(config$scale_grid, config)
positive <- positive_probability(crack, config$sensitivity, config$false_positive)
stopifnot(isTRUE(all.equal(
  positive_probability(c(0, 1), 0.85, 0.02), c(0.02, 0.85)
)))

beta <- beta_risk_parameters(3500, 0.30, config)
weights <- dnorm(log(config$scale_grid), log(3500), 0.30)
weights <- weights / sum(weights)
onset <- pweibull(config$inspection_age, config$weibull_shape, config$scale_grid)
stopifnot(abs(beta$alpha / (beta$alpha + beta$beta) - sum(weights * onset)) < 1e-12)
stopifnot(abs(beta$alpha * beta$beta /
              ((beta$alpha + beta$beta)^2 * (beta$alpha + beta$beta + 1)) -
              sum(weights * (onset - sum(weights * onset))^2)) < 1e-12)
set.seed(10)
expected_onset <- rbeta(config$customers, beta$alpha, beta$beta)
set.seed(10)
scales <- sample_beta_scales(beta, config)
stopifnot(isTRUE(all.equal(pweibull(config$inspection_age, config$weibull_shape, scales),
                           expected_onset)))
stopifnot(inherits(try(beta_risk_parameters(3500, 0, config), silent = TRUE), "try-error"))

# Check the posterior against direct enumeration of (regional scale, mean).
joint <- sweep(initial_conditionals[[1]], 2, initial_hyper, "*")
joint <- joint * dbinom(4, 12, positive)
joint <- joint / sum(joint)
updated <- update_inspection_model(model, 1, 4, 12, config)
stopifnot(max(abs(rowSums(joint) - regional_distribution(updated, 1))) < 1e-12)
stopifnot(max(abs(colSums(joint) - updated$hyper)) < 1e-12)
stopifnot(predicted_cracks(updated, config)[1] > initial_risks[1])
stopifnot(abs(predicted_cracks(updated, config)[2] - initial_risks[2]) > 1e-6)
stopifnot(abs(posterior_information_gain(model, model)) < 1e-12)
stopifnot(posterior_information_gain(model, updated) > 0)
# Validate the joint KL against direct enumeration for two regions.
small <- config
small$customers <- 2L
small$scale_grid <- config$scale_grid[seq(1, 81, by = 10)]
small$mean_grid <- config$mean_grid[seq(1, 31, by = 5)]
prior <- new_inspection_model(small)
after <- update_inspection_model(prior, 1, 3, 10, small)
after <- update_inspection_model(after, 2, 1, 8, small)
joint_kl <- 0
for (h in seq_along(prior$hyper)) {
  prior_joint <- prior$hyper[h] * outer(prior$conditional[[1]][, h],
                                        prior$conditional[[2]][, h])
  post_joint <- after$hyper[h] * outer(after$conditional[[1]][, h],
                                      after$conditional[[2]][, h])
  joint_kl <- joint_kl + sum(post_joint * log(post_joint / prior_joint))
}
stopifnot(abs(posterior_information_gain(prior, after) - joint_kl) < 1e-12)

separate <- new_inspection_model(config, "separate")
separate_after <- update_inspection_model(separate, 1, 4, 12, config)
stopifnot(identical(regional_distribution(separate, 2),
                    regional_distribution(separate_after, 2)))
common <- new_inspection_model(config, "common")
stopifnot(isTRUE(all.equal(regional_distribution(common, 1),
                          regional_distribution(separate, 1))))
mixed_sensitivity <- config
mixed_sensitivity$sensitivity <- c(0.9, 0.55, 0.9, 0.55)
weights <- regional_distribution(common, 1)
for (region in seq_len(config$customers)) {
  p <- positive_probability(crack, mixed_sensitivity$sensitivity[region],
                            config$false_positive)
  weights <- weights * dbinom(region, 12, p)
  common <- update_inspection_model(common, region, region, 12, mixed_sensitivity)
}
weights <- weights / sum(weights)
stopifnot(max(abs(regional_distribution(common, 1) - weights)) < 1e-12)
stopifnot(identical(regional_distribution(common, 1), regional_distribution(common, 4)))
stopifnot(posterior_information_gain(new_inspection_model(config, "common"), common) > 0)
stopifnot(isTRUE(all.equal(predicted_cracks(
  update_inspection_model(model, 1, 0, 0, config), config), initial_risks)))
for (bad in list(c(-1, 1), c(2, 1), c(1, -1), c(0.5, 1))) {
  stopifnot(inherits(try(update_inspection_model(model, 1, bad[1], bad[2], config),
                         silent = TRUE), "try-error"))
}

fine <- config
fine$scale_grid <- exp(seq(log(900), log(12000), length.out = 161))
fine$mean_grid <- seq(log(1800), log(7000), length.out = 61)
coarse_model <- new_inspection_model(config)
fine_model <- new_inspection_model(fine)
for (region in seq_len(config$customers)) {
  coarse_model <- update_inspection_model(coarse_model, region, 2 * region, 30, config)
  fine_model <- update_inspection_model(fine_model, region, 2 * region, 30, fine)
}
stopifnot(max(abs(predicted_cracks(coarse_model, config) -
                  predicted_cracks(fine_model, fine))) < 0.001)

risk <- c(0.20, 0.15, 0.12, 0.11)
stopifnot(identical(inspection_allocation("Equal", risk, config), rep(12L, 4)))
stopifnot(identical(inspection_allocation("Hierarchical risk", risk, config),
                    c(30L, 6L, 6L, 6L)))
stopifnot(identical(inspection_allocation("Hierarchical risk", rev(risk), config),
                    c(6L, 6L, 6L, 30L)))
stopifnot(identical(inspection_allocation("Fully pooled", rep(0.1, 4), config),
                    rep(12L, 4)))
stopifnot(identical(inspection_allocation("Hierarchical risk", c(.2, .2, .1, .1), config),
                    c(18L, 18L, 6L, 6L)))
small_fleet <- config
small_fleet$available <- c(12L, 60L, 60L, 60L)
stopifnot(identical(inspection_allocation("Hierarchical risk", risk, small_fleet),
                    c(12L, 24L, 6L, 6L)))
stopifnot(inherits(try(inspection_allocation("Customer priority", risk, config),
                       silent = TRUE), "try-error"))

# With perfect observation, the model's positive count equals true cracks.
set.seed(20261125)
perfect <- config
perfect$false_positive <- 0
world <- simulate_world(perfect, rep(3400, 4), 1)
stopifnot(identical(world$cracked, world$positive))
different_rate <- simulate_world(perfect, rep(3400, 4), 1, 0.15)
stopifnot(isTRUE(all.equal(different_rate$true_risk,
  0.15 * pweibull(perfect$inspection_age, perfect$weibull_shape, 3400) * rep(1, 4))))
first <- run_inspection_policy(world, "Hierarchical risk", perfect)
second <- run_inspection_policy(world, "Hierarchical risk", perfect)
stopifnot(identical(first, second))
stopifnot(first["false_indications"] == 0)
stopifnot(first["customer_inspections"] >= perfect$rounds * perfect$minimum)
mixed_world <- simulate_world(perfect, rep(3400, 4), c(1, 0, 1, 0))
stopifnot(identical(mixed_world$cracked[, 1, ], mixed_world$positive[, 1, ]),
          !any(mixed_world$positive[, 2, ]))
one_round <- config
one_round$rounds <- 1L
one_round$sensitivity <- c(.55, .90, .55, .55)
one_round$focus_customer <- 2L
one_round_world <- simulate_world(one_round, rep(3400, 4), one_round$sensitivity)
stopifnot(run_inspection_policy(one_round_world, "Separate risk", one_round)
          ["customer_inspections"] == 30L)
stopifnot(is.na(run_inspection_policy(one_round_world, "Equal", one_round)["mse_after_5"]))
stopifnot(inherits(try(customer_sensitivity(c(.5, .7), config), silent = TRUE),
                   "try-error"))
equal <- run_inspection_policy(world, "Equal", perfect)
pooled <- run_inspection_policy(world, "Fully pooled", perfect)
equal_independent <- run_inspection_policy(world, "Equal independent", perfect)
stopifnot(equal["detections"] == pooled["detections"],
          equal["customer_inspections"] == pooled["customer_inspections"],
          equal["detections"] == equal_independent["detections"],
          equal["detections_after_5"] == equal_independent["detections_after_5"],
          equal["false_indications"] == equal_independent["false_indications"],
          equal["customer_inspections"] == equal_independent["customer_inspections"],
          is.finite(equal_independent["mse_after_5"]),
          is.finite(equal_independent["final_mse"]))
five_rounds <- perfect
five_rounds$rounds <- 5L
five_world <- simulate_world(five_rounds, c(2500, 3000, 3500, 4000), 1)
five_result <- run_inspection_policy(five_world, "Equal independent", five_rounds)
five_model <- new_inspection_model(five_rounds, "separate")
for (round in seq_len(five_rounds$rounds)) {
  for (region in seq_len(five_rounds$customers)) {
    positives <- sum(five_world$positive[seq_len(12), region, round])
    five_model <- update_inspection_model(five_model, region, positives, 12, five_rounds)
  }
}
expected_mse <- mean((predicted_cracks(five_model, five_rounds) - five_world$true_risk)^2)
stopifnot(isTRUE(all.equal(unname(five_result["mse_after_5"]), expected_mse)),
          isTRUE(all.equal(unname(five_result["final_mse"]), expected_mse)),
          five_result["detections_after_5"] == five_result["detections"])
history_config <- config
history_config$history_counts <- c(0L, 60L, 60L, 60L)
history_world <- simulate_world(history_config, c(3400, 3000, 3500, 4000), .85)
stopifnot(identical(history_world$history_counts, history_config$history_counts),
          history_world$history_positives[1] == 0L,
          all(history_world$history_positives <= history_world$history_counts),
          is.finite(run_inspection_policy(history_world, "Fully pooled", history_config)
                    ["focus_mean_squared_error"]))
cat("Inspection posterior, allocation, observation, and reproducibility checks passed.\n")
