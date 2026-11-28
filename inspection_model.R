inspection_config <- function() {
  list(
    defect_probability = 0.25,
    weibull_shape = 2,
    inspection_age = 3000,
    sensitivity = 0.85,
    false_positive = 0.02,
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

positive_probability <- function(crack, sensitivity, false_positive) {
  sensitivity * crack + false_positive * (1 - crack)
}

new_inspection_model <- function(config, pooling = c("hierarchical", "separate")) {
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
                         simplify = FALSE)
  )
}

regional_distribution <- function(model, region) {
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
  p <- positive_probability(crack, config$sensitivity, config$false_positive)
  log_likelihood <- dbinom(positives, inspected, p, log = TRUE)
  likelihood <- exp(log_likelihood - max(log_likelihood))

  if (model$pooling == "separate") {
    weights <- model$separate[[region]] * likelihood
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
  if (length(risk) != config$customers || any(!is.finite(risk)) ||
      any(risk < 0) || config$capacity > config$cohort_size * config$customers ||
      config$minimum * config$customers > config$capacity ||
      config$minimum > config$cohort_size) {
    stop("Invalid risk or inspection capacity")
  }
  allocation <- rep(config$minimum, config$customers)
  remaining <- config$capacity - sum(allocation)
  if (policy == "Equal") {
    for (i in seq_len(remaining)) {
      eligible <- which(allocation < config$cohort_size)
      region <- eligible[which.min(allocation[eligible])]
      allocation[region] <- allocation[region] + 1L
    }
  } else if (policy %in% c("Separate risk", "Hierarchical risk")) {
    for (i in seq_len(remaining)) {
      eligible <- which(allocation < config$cohort_size)
      region <- eligible[which.max(risk[eligible])]
      allocation[region] <- allocation[region] + 1L
    }
  } else {
    stop("Unknown inspection policy: ", policy)
  }
  allocation
}

simulate_world <- function(config, scales, sensitivity,
                           defect_probability = config$defect_probability) {
  if (length(scales) != config$customers || any(scales <= 0) ||
      sensitivity < 0 || sensitivity > 1 || defect_probability < 0 ||
      defect_probability > 1) stop("Invalid simulation scenario")
  shape <- c(config$cohort_size, config$customers, config$rounds)
  cracked <- array(FALSE, shape)
  positive <- array(FALSE, shape)
  for (round in seq_len(config$rounds)) {
    for (region in seq_len(config$customers)) {
      susceptible <- runif(config$cohort_size) < defect_probability
      onset <- rweibull(config$cohort_size, config$weibull_shape, scales[region])
      cracked[, region, round] <- susceptible & onset <= config$inspection_age
      detected <- runif(config$cohort_size) < sensitivity
      false_alarm <- runif(config$cohort_size) < config$false_positive
      positive[, region, round] <- ifelse(cracked[, region, round],
                                         detected, false_alarm)
    }
  }
  true_risk <- defect_probability *
    pweibull(config$inspection_age, config$weibull_shape, scales)
  list(cracked = cracked, positive = positive, scales = scales, true_risk = true_risk)
}

run_inspection_policy <- function(world, policy, config) {
  pooling <- if (policy == "Separate risk") "separate" else "hierarchical"
  model <- new_inspection_model(config, pooling)
  true_risk <- world$true_risk
  detections <- false_indications <- customer_detections <- customer_inspections <- 0L
  squared_error <- information_gain <- 0
  for (round in seq_len(config$rounds)) {
    prior_model <- model
    risk <- predicted_cracks(model, config)
    allocation <- inspection_allocation(policy, risk, config)
    squared_error <- squared_error + mean((risk - true_risk)^2)
    for (region in seq_len(config$customers)) {
      selected <- seq_len(allocation[region])
      cracked <- world$cracked[selected, region, round]
      positive <- world$positive[selected, region, round]
      found <- sum(cracked & positive)
      detections <- detections + found
      false_indications <- false_indications + sum(!cracked & positive)
      if (region == config$customers) {
        customer_detections <- customer_detections + found
        customer_inspections <- customer_inspections + allocation[region]
      }
      model <- update_inspection_model(model, region, sum(positive),
                                       allocation[region], config)
    }
    information_gain <- information_gain + posterior_information_gain(prior_model, model)
  }
  c(detections = detections, false_indications = false_indications,
    customer_detections = customer_detections,
    customer_inspections = customer_inspections,
    mean_squared_error = squared_error / config$rounds,
    information_gain = information_gain)
}
