# Simulation: Demonstrate that the updated nu parameter from the matched model
# better captures the 95th percentile of the standard deviation posterior
# compared to the standard uninformative prior (nu = n - 1).
#
# True distribution: N(0, sigma^2) with sigma = 5
# We draw repeated samples, compute the posterior SD at the 95th percentile
# under both the standard and corrected nu, and compare to the empirical 95th
# percentile of the sample SD across simulations.

library(ggplot2)

# ---- Helper functions -------------------------------------------------------

qinvgamma <- function(p, shape, scale) {
  1 / qgamma(1 - p, shape = shape, rate = scale)
}

qinvchisq <- function(p, v, s) {
  qinvgamma(p, shape = v / 2, scale = s^2 * v / 2)
}

rinvchisq <- function(n, v, s) {
  shape <- v / 2
  scale <- s^2 * v / 2
  1 / rgamma(n, shape = shape, rate = scale)
}

nat_k_factor <- function(n, p, gamma) {
  z_p  <- qnorm(p)
  df   <- n - 1
  ncp  <- sqrt(n) * z_p
  qt(1 - gamma, df = df, ncp = ncp, lower.tail = FALSE) / sqrt(n)
}

# ---- Build the nu-correction model (from Bayes_Multiplier.r) ----------------

sample_sizes  <- c(3, 4, 5, 10, 15, 20, 25, 30)
nat_tail_prob <- 0.99
confidence    <- 0.95

nu_eq_results <- lapply(sample_sizes, function(n) {
  s_eq    <- nat_k_factor(n, nat_tail_prob, confidence)
  opt_fun <- function(t) (sqrt(qinvchisq(confidence, v = t, s = 1)) - s_eq)^2
  t_eq    <- optimize(opt_fun, lower = 1e-6, upper = 5000)$minimum
  data.frame(s = n, t_eq = t_eq)
})
s_eq_df <- do.call(rbind, nu_eq_results)

mod <- lm(t_eq ~ s + I(1 / sqrt(s)) + I(1 / s), data = s_eq_df)

nu_corrected <- function(n) as.numeric(predict(mod, data.frame(s = n)))

# ---- Simulation parameters --------------------------------------------------

set.seed(42)
true_sigma   <- 5       # true standard deviation
n_sim        <- 10000   # number of Monte Carlo replications
n1           <- 10      # first group size
n2           <- 10      # second group size (appended to first)
prob_sd      <- nat_tail_prob   # posterior quantile of interest for SD comparison



# Determine the true objective
targ_limit <- qnorm(.99)*true_sigma + 0


# ---- Phase 1: n = 10 --------------------------------------------------------

# For each simulation: draw n1 observations, record sample SD,
# and compute the prob_sd-quantile of the posterior SD under standard and
# corrected nu.

lim1_samp        <- numeric(n_sim)
lim1_nat         <- numeric(n_sim)
lim1_bayes_std    <- numeric(n_sim)
lim1_bayes_corr   <- numeric(n_sim)

samp_k_fact <- nat_k_factor(10, .99, .95)


pb <- txtProgressBar(min = 0, max = n_sim, style = 3)

for (i in seq_len(n_sim)) {
  setTxtProgressBar(pb, i)
  x          <- rnorm(n1, mean = 0, sd = true_sigma)
  s_hat      <- sd(x)
  lim1_samp[i] <- s_hat*qnorm(.99) + mean(x)

  # Include natrellas method
  lim1_nat[i] <- s_hat*samp_k_fact + mean(x)

  # Bayesian approach
  s_bayes1  <- sqrt(qinvchisq(confidence, v = n1 - 1, s = s_hat))
  lim1_bayes_std[i] <- s_bayes1*qnorm(.99) + mean(x)

  s_bayes2  <- sqrt(qinvchisq(confidence, v = nu_corrected(n1), s = 1))
  lim1_bayes_corr[i] <- s_bayes2 * s_hat + mean(x)
}



emp_5_n1 <- mean(lim1_samp < targ_limit)

# Mean posterior 95th-pct SD across simulations
limit_nat <- mean(lim1_nat < targ_limit)
limit_std_n1  <- mean(lim1_bayes_std < targ_limit)
limit_corr_n1 <- mean(lim1_bayes_corr < targ_limit)

cat("=== Phase 1: n =", n1, "===\n")
cat(sprintf("Target 99 pct limit                 : %.4f\n", targ_limit))
cat(sprintf("Percent sample < target limit       : %.2f%%\n", 100 * emp_5_n1))
cat(sprintf("Pct < target limit (natrella)       : %.2f%%\n", 100 * limit_nat))
cat(sprintf("Pct < target limit (std nu).        : %.2f%%\n", 100 * limit_std_n1))
cat(sprintf("Pct < target limit (corr nu)        : %.2f%%\n", 100 * limit_corr_n1))
cat(sprintf("Standard nu used                  : %d\n",   n1 - 1))
cat(sprintf("Corrected nu used                 : %.4f\n", nu_corrected(n1)))
cat("\n")

# ---- Phase 2: n = 10 + 10 = 20 ---------------------------------------------

# For each simulation: draw n1 + n2 observations, compute updated sample SD
# using the Bayesian variance update rule, and compare posterior SD quantiles.

lim2_samp        <- numeric(n_sim)
lim2_nat         <- numeric(n_sim)
lim2_bayes_std    <- numeric(n_sim)
lim2_bayes_corr   <- numeric(n_sim)

samp2_k_fact <- nat_k_factor(20, .99, .95)

pb <- txtProgressBar(min = 0, max = n_sim, style = 3)
for (i in seq_len(n_sim)) {
  setTxtProgressBar(pb, i)
  x0 <- rnorm(n1, mean = 0, sd = true_sigma)
  x1 <- rnorm(n2, mean = 0, sd = true_sigma)
  v_0 <- length(x0)
  mu_0 <- mean(x0)
  s_0 <- sd(x0)

  v_1 <- length(x1)
  mu_1 <- mean(x1)
  s_1 <- sd(x1)

  mu_n <- (v_0 * mu_0 + v_1 * mu_1) / (v_0 + v_1)
  v_n <- v_0 + v_1
  s_n <- sqrt((v_0 * s_0^2 + (v_1 - 1) * s_1^2 + (v_1 * v_0 * (mu_1 - mu_0)^2) / v_n) / v_n)

  # Combine both groups
  x_all    <- c(x0, x1)
  s_all    <- sd(x_all)

  lim2_samp[i] <- s_all * qnorm(.99) + mean(x_all)

  # Include natrellas method
  lim2_nat[i] <- s_all * samp2_k_fact + mean(x_all)

  # Bayesian approach
  s_bayes1  <- sqrt(qinvchisq(confidence, v = v_n - 1, s = s_n))
  lim2_bayes_std[i] <- s_bayes1 * qnorm(.99) + mean(mu_n)

  s_bayes2  <- sqrt(qinvchisq(confidence, v = nu_corrected(v_n), s = 1))
  lim2_bayes_corr[i] <- s_bayes2 * s_n + mean(mu_n)

}


emp_5_n2 <- mean(lim2_samp < targ_limit)

# Mean posterior 95th-pct SD across simulations
limit_nat2 <- mean(lim2_nat < targ_limit)
limit_std_n2  <- mean(lim2_bayes_std < targ_limit)
limit_corr_n2 <- mean(lim2_bayes_corr < targ_limit)

cat("=== Phase 2: n =", n1 + n2, "(", n1, "+", n2, ") ===\n")
cat(sprintf("Target 99 pct limit             : %.4f\n", targ_limit))
cat(sprintf("Percent sample < target limit   : %.2f%%\n", 100 * emp_5_n2))
cat(sprintf("Pct < target limit (natrella)   : %.2f%%\n", 100 * limit_nat2))
cat(sprintf("Pct < target limit (std nu).    : %.2f%%\n", 100 * limit_std_n2))
cat(sprintf("Pct < target limit (corr nu)    : %.2f%%\n", 100 * limit_corr_n2))
cat(sprintf("Standard nu used                : %d\n",   n1 + n2 - 1))
cat(sprintf("Corrected nu used               : %.4f\n", nu_corrected(n1 + n2)))
cat("\n")

# ---- Summary ---------------------------------------------------------

# A well-calibrated 95% upper tolerance limit at the 99th percentile should
# exceed the true 99th percentile 95% of the time, so only 5% of limits
# should fall *below* it.  target_pct marks that ideal calibration point.

target_pct <- 100 * (1 - confidence)   # 5 %

summary_df <- data.frame(
  Phase   = factor(
    c(rep(paste0("Phase 1  (n = ", n1, ")"), 4),
      rep(paste0("Phase 2  (n = ", n1 + n2, ")"), 4)),
    levels = c(paste0("Phase 1  (n = ", n1, ")"),
               paste0("Phase 2  (n = ", n1 + n2, ")"))
  ),
  Method  = factor(
    rep(c("Sample", "Natrella", "Bayes\n(std \u03bd)", "Bayes\n(corr \u03bd)"), 2),
    levels = c("Sample", "Natrella", "Bayes\n(std \u03bd)", "Bayes\n(corr \u03bd)")
  ),
  Pct_Below = c(
    100 * emp_5_n1,  100 * limit_nat,  100 * limit_std_n1,  100 * limit_corr_n1,
    100 * emp_5_n2,  100 * limit_nat2, 100 * limit_std_n2,  100 * limit_corr_n2
  )
)

cat("=== Summary: % of tolerance limits below the true 99th percentile ===\n")
cat(sprintf("(Target for a well-calibrated %.0f%% tolerance limit: %.0f%%)\n\n",
            100 * confidence, target_pct))
print(summary_df, digits = 4, row.names = FALSE)
cat("\n")

# ---- Summary plot ----------------------------------------

p <- ggplot(summary_df, aes(x = Method, y = Pct_Below, fill = Method)) +
  geom_col(width = 0.65, colour = "grey30", linewidth = 0.3) +
  geom_hline(yintercept = target_pct, linetype = "dashed",
             colour = "black", linewidth = 0.8) +
  annotate("text",
           x     = 4.6,
           y     = target_pct + 0.8,
           label = sprintf("%.0f%% target", target_pct),
           hjust = 1, size = 3.2) +
  geom_text(aes(label = sprintf("%.1f%%", Pct_Below)),
            vjust = -0.4, size = 3.2) +
  facet_wrap(~ Phase) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(limits = c(0, max(summary_df$Pct_Below) * 1.15),
                     labels = function(x) paste0(x, "%")) +
  labs(
    title    = "Simulation Coverage: % of Tolerance Limits Below the True 99th Percentile",
    subtitle = sprintf(
      "n_sim = %s   |   true \u03c3 = %.1f   |   tolerance limit: %.0f%% content, %.0f%% confidence",
      format(n_sim, big.mark = ","), true_sigma,
      100 * nat_tail_prob, 100 * confidence),
    x        = NULL,
    y        = "% of limits below true 99th percentile",
    fill     = "Method"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position  = "none",
    strip.text       = element_text(face = "bold"),
    plot.title       = element_text(face = "bold"),
    axis.text.x      = element_text(lineheight = 0.85)
  )

ggsave("compare_probs.pdf", plot = p, width = 10, height = 6, device = cairo_pdf)
print(p)