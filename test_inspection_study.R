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

# Check the posterior against direct enumeration of (regional scale, mean).
joint <- sweep(initial_conditionals[[1]], 2, initial_hyper, "*")
joint <- joint * dbinom(4, 12, positive)
joint <- joint / sum(joint)
updated <- update_inspection_model(model, 1, 4, 12, config)
stopifnot(max(abs(rowSums(joint) - regional_distribution(updated, 1))) < 1e-12)
stopifnot(max(abs(colSums(joint) - updated$hyper)) < 1e-12)
stopifnot(predicted_cracks(updated, config)[1] > initial_risks[1])
stopifnot(abs(predicted_cracks(updated, config)[2] - initial_risks[2]) > 1e-6)

separate <- new_inspection_model(config, "separate")
separate_after <- update_inspection_model(separate, 1, 4, 12, config)
stopifnot(identical(regional_distribution(separate, 2),
                    regional_distribution(separate_after, 2)))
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
stopifnot(identical(inspection_allocation("Customer priority", risk, config),
                    c(6L, 6L, 6L, 30L)))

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
cat("Inspection posterior, allocation, observation, and reproducibility checks passed.\n")
