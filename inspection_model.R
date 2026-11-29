inspection_config <- function() {
  list(
    defect_probability = 0.02,
    weibull_shape = 2,
    inspection_age = 3000,
    sensitivity = 0.95,
    false_positive = 0.01,
    scale_grid = exp(seq(log(900), log(12000), length.out = 81)),
    mean_grid = seq(log(1800), log(7000), length.out = 31),
    mean_prior_center = log(3500),
    mean_prior_sd = 0.45,
    region_sd = 0.45,
    customers = 4L,
    cohort_size = 60L,
    capacity = 48L,
    minimum = 6L,
    rounds = 15L
  )
}

crack_probability <- function(scale, config) {
  config$defect_probability *
    pweibull(config$inspection_age, shape = config$weibull_shape, scale = scale)
}

beta_risk_parameters <- function(center, dispersion, config) {
  if (length(center) != 1L || !is.finite(center) || center <= 0 ||
      length(dispersion) != 1L || !is.finite(dispersion) || dispersion <= 0) {
    stop("Invalid beta risk calibration")
  }
  weights <- dnorm(log(config$scale_grid), log(center), dispersion)
  weights <- weights / sum(weights)
  onset <- pweibull(config$inspection_age, config$weibull_shape, config$scale_grid)
  mean <- sum(weights * onset)
  variance <- sum(weights * (onset - mean)^2)
  concentration <- mean * (1 - mean) / variance - 1
  if (!is.finite(concentration) || concentration <= 0) stop("Invalid beta risk moments")
  alpha <- mean * concentration
  beta <- (1 - mean) * concentration
  list(alpha = alpha, beta = beta, mean = mean, variance = variance,
       outside_grid = pbeta(min(onset), alpha, beta) +
         pbeta(max(onset), alpha, beta, lower.tail = FALSE))
}

sample_beta_scales <- function(parameters, config) {
  onset <- rbeta(config$customers, parameters$alpha, parameters$beta)
  if (any(!is.finite(onset)) || any(onset <= 0 | onset >= 1)) {
    stop("Beta onset probabilities must be strictly between zero and one")
  }
  config$inspection_age / (-log1p(-onset))^(1 / config$weibull_shape)
}

positive_probability <- function(crack, sensitivity, false_positive) {
  sensitivity * crack + false_positive * (1 - crack)
}

customer_sensitivity <- function(sensitivity, config) {
  if (!length(sensitivity) %in% c(1L, config$customers) ||
      any(!is.finite(sensitivity)) || any(sensitivity < 0 | sensitivity > 1)) {
    stop("Invalid customer inspection sensitivity")
  }
  rep(sensitivity, length.out = config$customers)
}

customer_availability <- function(config) {
  available <- config$available
  if (is.null(available)) available <- rep(config$cohort_size, config$customers)
  if (length(available) != config$customers || any(!is.finite(available)) ||
      any(available < 0 | available > config$cohort_size) ||
      any(available != floor(available)) || sum(available) < config$capacity ||
      sum(pmin(config$minimum, available)) > config$capacity) {
    stop("Invalid customer availability or inspection capacity")
  }
  available
}

new_inspection_model <- function(config, pooling = c("hierarchical", "separate", "common")) {
  pooling <- match.arg(pooling)
  log_scale <- log(config$scale_grid)
  conditional <- outer(log_scale, config$mean_grid, function(x, mu) {
    dnorm(x, mean = mu, sd = config$region_sd)
  })
  conditional <- sweep(conditional, 2, colSums(conditional), "/")
  hyper <- dnorm(config$mean_grid, config$mean_prior_center, config$mean_prior_sd)
  hyper <- hyper / sum(hyper)
  list(
    pooling = pooling,
    hyper = hyper,
    conditional = replicate(config$customers, conditional, simplify = FALSE),
    separate = replicate(config$customers, drop(conditional %*% hyper),
                         simplify = FALSE),
    common = drop(conditional %*% hyper)
  )
}

regional_distribution <- function(model, region) {
  if (model$pooling == "common") return(model$common)
  if (model$pooling == "separate") return(model$separate[[region]])
  drop(model$conditional[[region]] %*% model$hyper)
}

predicted_cracks <- function(model, config) {
  q <- crack_probability(config$scale_grid, config)
  vapply(seq_len(config$customers), function(region) {
    sum(regional_distribution(model, region) * q)
  }, numeric(1))
}

posterior_information_gain <- function(before, after) {
  if (before$pooling != after$pooling) stop("Posterior models do not match")
  divergence <- function(p, q) {
    positive <- p > 0
    if (any(q[positive] <= 0)) stop("Posterior has support outside the prior")
    sum(p[positive] * (log(p[positive]) - log(q[positive])))
  }
  if (before$pooling == "common") return(divergence(after$common, before$common))
  if (before$pooling == "separate") {
    return(sum(vapply(seq_along(before$separate), function(region) {
      divergence(after$separate[[region]], before$separate[[region]])
    }, numeric(1))))
  }
  divergence(after$hyper, before$hyper) +
    sum(vapply(seq_along(after$conditional), function(region) {
      p <- after$conditional[[region]]
      q <- before$conditional[[region]]
      positive <- p > 0
      if (any(q[positive] <= 0)) stop("Posterior has support outside the prior")
      terms <- matrix(0, nrow = nrow(p), ncol = ncol(p))
      terms[positive] <- p[positive] * (log(p[positive]) - log(q[positive]))
      sum(after$hyper * colSums(terms))
    }, numeric(1)))
}

update_inspection_model <- function(model, region, positives, inspected, config) {
  if (region < 1L || region > config$customers ||
      inspected < 0L || positives < 0L || positives > inspected ||
      inspected != as.integer(inspected) || positives != as.integer(positives)) {
    stop("Invalid inspection counts or customer index")
  }
  crack <- crack_probability(config$scale_grid, config)
  sensitivity <- customer_sensitivity(config$sensitivity, config)
  p <- positive_probability(crack, sensitivity[region], config$false_positive)
  log_likelihood <- dbinom(positives, inspected, p, log = TRUE)
  likelihood <- exp(log_likelihood - max(log_likelihood))

  if (model$pooling == "common") {
    weights <- model$common * likelihood
    if (sum(weights) <= 0) stop("Common posterior grid has zero evidence")
    model$common <- weights / sum(weights)
  } else if (model$pooling == "separate") {
    weights <- model$separate[[region]] * likelihood
    if (sum(weights) <= 0) stop("Separate posterior grid has zero evidence")
    model$separate[[region]] <- weights / sum(weights)
  } else {
    weights <- model$conditional[[region]] * likelihood
    evidence <- colSums(weights)
    if (any(evidence <= 0)) stop("Posterior grid has zero conditional evidence")
    model$conditional[[region]] <- sweep(weights, 2, evidence, "/")
    model$hyper <- model$hyper * evidence
    model$hyper <- model$hyper / sum(model$hyper)
  }
  model
}

inspection_allocation <- function(policy, risk, config) {
  available <- customer_availability(config)
  if (length(risk) != config$customers || any(!is.finite(risk)) ||
      any(risk < 0) || config$capacity < 0 || config$minimum < 0 ||
      config$capacity != floor(config$capacity) || config$minimum != floor(config$minimum)) {
    stop("Invalid risk or inspection capacity")
  }
  allocation <- pmin(config$minimum, available)
  remaining <- config$capacity - sum(allocation)
  if (!policy %in% c("Equal", "Fully pooled", "Separate risk", "Hierarchical risk")) {
    stop("Unknown inspection policy: ", policy)
  }
  for (i in seq_len(remaining)) {
    eligible <- which(allocation < available)
    if (policy != "Equal") eligible <- eligible[risk[eligible] == max(risk[eligible])]
    region <- eligible[which.min(allocation[eligible])]
    allocation[region] <- allocation[region] + 1L
  }
  allocation
}

simulate_world <- function(config, scales, sensitivity,
                           defect_probability = config$defect_probability) {
  sensitivity <- customer_sensitivity(sensitivity, config)
  if (length(scales) != config$customers || any(!is.finite(scales)) || any(scales <= 0) ||
      !is.finite(defect_probability) || defect_probability < 0 ||
      defect_probability > 1) stop("Invalid simulation scenario")
  history_counts <- config$history_counts
  if (is.null(history_counts)) history_counts <- rep(0L, config$customers)
  if (length(history_counts) != config$customers || any(!is.finite(history_counts)) ||
      any(history_counts < 0) || any(history_counts != floor(history_counts))) {
    stop("Invalid historical inspection counts")
  }
  shape <- c(config$cohort_size, config$customers, config$rounds)
  cracked <- array(FALSE, shape)
  positive <- array(FALSE, shape)
  for (round in seq_len(config$rounds)) {
    for (region in seq_len(config$customers)) {
      susceptible <- runif(config$cohort_size) < defect_probability
      onset <- rweibull(config$cohort_size, config$weibull_shape, scales[region])
      cracked[, region, round] <- susceptible & onset <= config$inspection_age
      detected <- runif(config$cohort_size) < sensitivity[region]
      false_alarm <- runif(config$cohort_size) < config$false_positive
      positive[, region, round] <- ifelse(cracked[, region, round],
                                         detected, false_alarm)
    }
  }
  true_risk <- defect_probability *
    pweibull(config$inspection_age, config$weibull_shape, scales)
  history_positives <- rep(0L, config$customers)
  if (any(history_counts > 0)) {
    history_positives <- rbinom(config$customers, history_counts,
      positive_probability(true_risk, sensitivity, config$false_positive))
  }
  list(cracked = cracked, positive = positive, scales = scales, true_risk = true_risk,
       history_counts = history_counts, history_positives = history_positives)
}

run_inspection_policy <- function(world, policy, config) {
  pooling <- switch(policy, "Separate risk" = "separate", "Fully pooled" = "common",
                    "Hierarchical risk" = "hierarchical", "Equal" = "hierarchical",
                    "Equal independent" = "separate",
                    stop("Unknown inspection policy: ", policy))
  model <- new_inspection_model(config, pooling)
  for (region in seq_len(config$customers)) {
    model <- update_inspection_model(model, region, world$history_positives[region],
                                     world$history_counts[region], config)
  }
  sensitivity <- customer_sensitivity(config$sensitivity, config)
  focus <- if (is.null(config$focus_customer)) config$customers else config$focus_customer
  if (length(focus) != 1L || !is.finite(focus) || focus != floor(focus) ||
      focus < 1L || focus > config$customers) stop("Invalid focus customer")
  true_risk <- world$true_risk
  detections <- false_indications <- customer_detections <- customer_inspections <- 0L
  squared_error <- focus_squared_error <- information_gain <- 0
  detections_after_5 <- mse_after_5 <- focus_mse_after_5 <- NA_real_
  for (round in seq_len(config$rounds)) {
    prior_model <- model
    risk <- predicted_cracks(model, config)
    allocation_policy <- if (policy == "Equal independent") "Equal" else policy
    allocation <- inspection_allocation(allocation_policy, sensitivity * risk, config)
    squared_error <- squared_error + mean((risk - true_risk)^2)
    focus_squared_error <- focus_squared_error + (risk[focus] - true_risk[focus])^2
    for (region in seq_len(config$customers)) {
      selected <- seq_len(allocation[region])
      cracked <- world$cracked[selected, region, round]
      positive <- world$positive[selected, region, round]
      found <- sum(cracked & positive)
      detections <- detections + found
      false_indications <- false_indications + sum(!cracked & positive)
      if (region == focus) {
        customer_detections <- customer_detections + found
        customer_inspections <- customer_inspections + allocation[region]
      }
      model <- update_inspection_model(model, region, sum(positive),
                                       allocation[region], config)
    }
    if (round == 5L) {
      error <- (predicted_cracks(model, config) - true_risk)^2
      detections_after_5 <- detections
      mse_after_5 <- mean(error)
      focus_mse_after_5 <- error[focus]
    }
    information_gain <- information_gain + posterior_information_gain(prior_model, model)
  }
  final_error <- (predicted_cracks(model, config) - true_risk)^2
  c(detections = detections, false_indications = false_indications,
    customer_detections = customer_detections,
    customer_inspections = customer_inspections,
    mean_squared_error = squared_error / config$rounds,
    focus_mean_squared_error = focus_squared_error / config$rounds,
    information_gain = information_gain,
    detections_after_5 = detections_after_5, mse_after_5 = mse_after_5,
    focus_mse_after_5 = focus_mse_after_5,
    final_mse = mean(final_error), focus_final_mse = final_error[focus])
}
