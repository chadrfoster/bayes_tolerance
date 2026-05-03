# Load library for plotting
library(ggplot2)

# Match the tail probability
# of a posterior estimate with the noncentral t distribution k factor
sample_sizes <- c(3, 4, 5, 10, 15, 20, 25, 30)

# Tail/confidence levels of interest
nat_tail_prob <- 0.99
confidence <- 0.95

# Different definitions of inv gamma or inv chisq
qinvgamma <- function(p, shape, scale) {
  1 / qgamma(1 - p, shape = shape, rate = scale)
}
qinvchisq <- function(p, v, s) {
  qinvgamma(p, shape = v / 2, scale = s^2 * v / 2)
}

# Use inverse chisq with a better parameterization
rinvchisq <- function(n, v, s) {
  shape <- v / 2
  scale <- s^2 * v / 2
  1 / rgamma(n, shape = shape, rate = scale)
}

# Logical layout for solving tolerance factor
nat_k_factor_opt <- function(n, p, gamma) {
  z_p <- qnorm(p)
  df <- n - 1
  ncp <- sqrt(n) * z_p

  objective <- function(k) {
    pt(k * sqrt(n), df = df, ncp = ncp, lower.tail = FALSE) - (1 - gamma)
  }
  uniroot(objective, lower = 0, upper = 50)$root
}

#Use the built in capability for tolerance factor
nat_k_factor <- function(n, p, gamma) {
  z_p <- qnorm(p)
  df <- n - 1
  ncp <- sqrt(n) * z_p
  qt(1 - gamma, df = df, ncp = ncp, lower.tail = FALSE) / sqrt(n)
}


gamma <- confidence
p <- nat_tail_prob
n <- 10

message("Tolerance method check:")
message("Tolerance k factor (built-in): ", nat_k_factor(n, p, gamma))
message("Tolerance k factor (optimized): ", nat_k_factor_opt(n, p, gamma))


# At 99% probability with 95% Confidence equivalent.
# Show the ratio of the tol k factor to the prior size can be matched.
s_eq_results <- lapply(sample_sizes, function(s) {
  s_eq <- nat_k_factor(s, nat_tail_prob, confidence)
  opt_fun <- function(t) {
    (sqrt(qinvchisq(confidence, v = t, s = 1)) - s_eq)^2
  }
  opt <- optimize(opt_fun, lower = 1e-6, upper = 5000)
  t_eq <- opt$minimum
  list(s = s, t_eq = t_eq)
})

# Create a data frame for plotting
s_eq_df <- do.call(rbind, lapply(s_eq_results, function(res) {
  data.frame(s = res$s, t_eq = res$t_eq)
}))

plot(s_eq_df$t_eq, s_eq_df$s, type = "b", 
     ylab = "Sample Size (s)", xlab = "Equivalent T Sample Size (t_eq)")

# Model leveraging the chisq distribution properties
mod <- lm(t_eq ~ s + I(1/sqrt(s)) + I(1/s), data = s_eq_df)
mod_summary <- summary(mod)
print(mod_summary)

# Save the results to a tex file for 
library(xtable)
print(xtable(mod_summary), file = "model_summary.tex")

pred_val <- predict(mod, data.frame(s = s_eq_df$s))

plot(s_eq_df$s, s_eq_df$t_eq, type = "b",
     xlab = "Sample Size (s)", ylab = "Equivalent T Sample Size (t_eq)")
points(s_eq_df$s, pred_val, type = "b", col = "Red", lwd = 2)

plot(s_eq_df$s, pred_val-s_eq_df$t_eq, type = "b",
     xlab = "Sample Size (s)", ylab = "Error in T Sample Size Prediction", lwd = 2, col = "Blue")


# Generic function
nu_corrected <- function(n) as.numeric(predict(mod, data.frame(s = n)))

bayes_k_factor_mod <- function(n, conf, mod) {
  bayes_var <- qinvchisq(conf, v = predict(mod, data.frame(s = n)), s = 1)
  sqrt(bayes_var)
}

nat_k_vals <- lapply(sample_sizes, nat_k_factor, nat_tail_prob, confidence)
bay_k_vals_mod <- lapply(sample_sizes, bayes_k_factor_mod,
                         conf = confidence, mod = mod)


# Plot #2 - Comparison of k factors across sample sizes
pdf("k_comparison_3_30.pdf", width = 8, height = 6)
plot(sample_sizes, nat_k_vals, type = "b", xlab = "Sample Size (n)",
     ylab = "k Factor", col = "Red", pch = 16)
points(sample_sizes, bay_k_vals_mod, type = "b", col = "Green", pch = 18)
legend("topright", legend = c("Tolerance k factor", "Bayes k factor (model)"),
       col = c("Red", "Green"), pch = c(16, 18), lwd = 2)
dev.off()

# Plot the distribution of the SD for 
# Bayes and NCT approaches for a sample size of 10.
n <- 10

message("Tolerance k factor: ", nat_k_factor(n, nat_tail_prob, confidence))
message("Bayes k factor (model): ", sqrt(qinvchisq(confidence, v = nu_corrected(n), s = 1)))

# list probabilities
p <- seq(0.5, 0.999, length.out = 100)

# Tolerance method
nat_sd <- lapply(p, function(prob) {
  nat_k_factor(n, prob, confidence)})
nat_sd <- unlist(nat_sd)

# Bayes method
bayes_sd <- sqrt(qinvchisq(p, v = n-1, s = 1))
bayes_sd <- unlist(bayes_sd)

# Corrected bayes
s_eq_prob_res <- lapply(p, function(prob) {
  s_eq <- nat_k_factor(n, prob, confidence)
  opt_fun <- function(t) {
    (sqrt(qinvchisq(confidence, v = t, s = 1)) - s_eq)^2
  }
  opt <- optimize(opt_fun, lower = 1e-6, upper = 100)
  opt$minimum
})
s_eq_prob_res <- unlist(s_eq_prob_res)
s_eq_prob_res[s_eq_prob_res > 99] <- NA

bayes_sd_mod <- sqrt(qinvchisq(confidence, v = s_eq_prob_res, s = 1))

# Plot 1 - CDF Comparison

pdf("cdf_comparison_n10.pdf", width = 8, height = 6)
par(mar = c(5, 4, 4, 5))
plot(nat_sd, p, type = "l", col = "black", lwd = 4,
     lty = "twodash",
     xlab = "Z", ylab = "Cumulative Probability")
points(bayes_sd, p, type = "l", col = "black", lwd = 2)
points(bayes_sd_mod, p, type = "l", lty = "solid", col = "grey60", lwd = 2)
par(new = TRUE)
plot(bayes_sd_mod, s_eq_prob_res, type = "l", col = "grey60", lwd = 3,
     xaxt = "n", yaxt = "n", xlab = "", ylab = "", lty = "dotted")
axis(4)
mtext("Equivalent Sample Size", side = 4, line = 3)

abline(h = 10, lty = 2)
legend("right", legend = c("Tolerance SD at 95% Confidence",
                                 "Bayes",
                                 "Bayes Modified",
                                 "Equivalent Sample Size"),
       col = c("black", "black", "grey60", "grey60"),
       lty = c("twodash", "solid", "solid", "dotted"),
       lwd = c(4, 2, 2, 3))
dev.off()

#Newocmb experiment
library(BayesDA)

data(light)

pdf("hist_newcomb.pdf", width = 8, height = 6)
hist(light, freq = FALSE, main="", xlab = "Deviations from 24800 nanoseconds")
dev.off()


sd_light <- sd(light)
n_light <- length(light)
s_samp <- sqrt(rinvchisq(1000, v=n_light-1, s=sd_light))
mu_samp <- rnorm(1000, mean = mean(light), sd = s_samp/sqrt(n_light))
q1 <- quantile(mu_samp, probs = c(0.025, 0.975))
cat("Light Data - Uninformative Prior:\n")
cat("Bounds(95%):", sprintf("%.2f-%.2f", q1[1], q1[2]), "\n")

s_samp <- sqrt(rinvchisq(1000, v= predict(mod, data.frame(s = n_light)), s=sd_light))
mu_samp <- rnorm(1000, mean = mean(light), sd = s_samp/sqrt(n_light))
q2 <- quantile(mu_samp, probs = c(0.025, 0.975))
cat("Light Data - Matched Prior:\n")
cat("Bounds (95%):", sprintf("%.2f-%.2f", q2[1], q2[2]), "\n")

#### Example Number 2 - Football Data
# What about updateing the model with the new data?

tail_prob <- nat_tail_prob

data(football)
football$score_diff <- football$favorite - football$underdog
fb1 <- football[1:672, ]
fb2 <- football[673:(672 * 2), ]
fb3 <- football[(672 * 2 + 1):nrow(football), ]

# Matches the original plot

plot(jitter(fb1$spread, amount=.1), jitter(fb1$score_diff,amount=0.2),
    xlab = "Point Spread", ylab = "Outcome", main = "Football Data - 672 Games")

# Average score_diff by week
fb_all_score_diff <- aggregate(score_diff ~ week, data = football, mean)
fb_all_score_diff <- unlist(fb_all_score_diff$score_diff)

fb1_wk_score_diff <- aggregate(score_diff ~ week, data = fb1, mean)
fb1_score_diff <- unlist(fb1_wk_score_diff$score_diff)
fb2_wk_score_diff <- aggregate(score_diff ~ week, data = fb2, mean)
fb2_score_diff <- unlist(fb2_wk_score_diff$score_diff)
fb3_wk_score_diff <- aggregate(score_diff ~ week, data = fb3, mean)
fb3_score_diff <- unlist(fb3_wk_score_diff$score_diff)

# Plot histograms with overlayed density curves
xmin <- min(c(fb1_score_diff, fb2_score_diff, fb3_score_diff)) - 1
xmax <- max(c(fb1_score_diff, fb2_score_diff, fb3_score_diff)) + 1


ylims <- c(0, max(density(fb1_score_diff)$y,
                  density(fb2_score_diff)$y,
                  density(fb3_score_diff)$y) * 1.1)


pdf("football_histograms.pdf", width = 8, height = 6)
par(mfrow = c(1, 3))

hist(fb1_score_diff, xlim = c(xmin, xmax), freq = FALSE,
     ylim = ylims,
     main = "1981, 1983, 1984 Seasons",
     xlab = "Outcome", ylab = "Density", breaks = 5)
lines(density(fb1_score_diff), col = "black", lwd = 2)

hist(fb2_score_diff, xlim = c(xmin, xmax), freq = FALSE,
     ylim = ylims,
     main = "1985, 1986, 1988 Seasons",
     xlab = "Outcome", ylab = "Density", breaks = 5)
lines(density(fb2_score_diff), col = "black", lwd = 2)

hist(fb3_score_diff, xlim = c(xmin, xmax), freq = FALSE,
     ylim = ylims,
     main = "1989-1992 Seasons",
     xlab = "Outcome", ylab = "Density", breaks = 5)
lines(density(fb3_score_diff), col = "black", lwd = 2)
dev.off()

par(mfrow = c(1, 1))

# First the normal bayesian method.

mu_0 <- mean(fb1_score_diff)
s_0 <- sd(fb1_score_diff)
v_0 <- length(fb1_score_diff)

# First upper limit estimate
samp_lim <- s_0 * qnorm(tail_prob) + mu_0

# Include natrellas method
samp_k_fact <- nat_k_factor(v_0, tail_prob, confidence)
lim1_nat <- s_0 * samp_k_fact + mu_0

# Bayesian approach
s_bayes1  <- sqrt(qinvchisq(confidence, v = v_0 - 1, s = s_0))
lim1_bayes_std <- s_bayes1 * qnorm(tail_prob) + mu_0

s_bayes2  <- sqrt(qinvchisq(confidence, v = nu_corrected(v_0), s = 1))
lim1_bayes_corr <- s_bayes2 * s_0 + mu_0

s_bayes2
samp_k_fact

cat("First Group Upper Limit Estimate:\n")
cat(sprintf("Sample-based Limit: %.2f\n", samp_lim))
cat(sprintf("Natrella Limit: %.2f\n", lim1_nat))
cat(sprintf("Bayes Limit (std nu): %.2f\n", lim1_bayes_std))
cat(sprintf("Bayes Limit (corr nu): %.2f\n", lim1_bayes_corr))

mu_1 <- mean(fb2_score_diff)
s_1 <- sd(fb2_score_diff)
v_1 <- length(fb2_score_diff)
v_n <- v_0 + v_1
s_n <- sqrt((v_0 * s_0^2 + (v_1 - 1) * s_1^2 + (v_1 * v_0 * (mu_1 - mu_0)^2) / v_n) / v_n)

mu_n <- (v_0 * mu_0 + v_1 * mu_1) / (v_0 + v_1)

mu_del <- 2*(mu_1 - mu_0)

# Combine both groups
x_all    <- c(fb1_score_diff, fb2_score_diff)
s_all    <- sd(x_all)

 
samp_lim2 <- s_all * qnorm(tail_prob) + mean(x_all) + mu_del

# Include natrellas method
samp2_k_fact <- nat_k_factor(v_n, tail_prob, confidence)
lim2_nat <- s_all * samp2_k_fact + mean(x_all) + mu_del

# Bayesian approach
s_bayes1  <- sqrt(qinvchisq(confidence, v = v_n - 1, s = s_n))
lim2_bayes_std <- s_bayes1 * qnorm(tail_prob) + mean(mu_n) + mu_del

s_bayes2  <- sqrt(qinvchisq(confidence, v = nu_corrected(v_n), s = 1))
lim2_bayes_corr <- s_bayes2 * s_n + mean(mu_n) + mu_del

cat("Second Group Upper Limit Estimate:\n")
cat(sprintf("Sample-based Limit: %.2f\n", samp_lim2))
cat(sprintf("Natrella Limit: %.2f\n", lim2_nat))
cat(sprintf("Bayes Limit (std nu): %.2f\n", lim2_bayes_std))
cat(sprintf("Bayes Limit (corr nu): %.2f\n", lim2_bayes_corr))

# Create a bootstrapped sample comparison
upper_samp <- vector(mode = "numeric", length = 5000)
for (i in seq_along(upper_samp)) {
  f_samp <- fb3[sample(seq_len(nrow(fb3)), size = nrow(fb3), replace = TRUE),]
  s_samp <- aggregate(score_diff ~ week, data = f_samp, mean)
  s_samp <- unlist(s_samp$score_diff)
  upper_samp[i] <- sd(s_samp)*qnorm(tail_prob) + mean(s_samp)
}

samp2_lim_true <- quantile(upper_samp, probs = confidence)
cat("Bootstrapped SD Bounds:\n")
cat("Upper Bounds:", sprintf("%.2f", samp2_lim_true), "\n")

# create a histogram of the upper_samp with the vertical lines for the sample, Natrella and two Bayes Limits
upper_samp_plot <- ggplot(data.frame(upper_samp), aes(x = upper_samp)) +
  geom_histogram(bins = 50, fill = "lightblue", color = "black", alpha = 0.7) +
  geom_vline(aes(xintercept = samp2_lim_true, color = "Sample-based"),
             linetype = "solid", linewidth = 1) +
  geom_vline(aes(xintercept = lim2_nat, color = "Natrella"),
             linetype = "dashed", linewidth = 1) +
  geom_vline(aes(xintercept = lim2_bayes_std, color = "Bayes (std nu)"),
             linetype = "dotdash", linewidth = 1) +
  geom_vline(aes(xintercept = lim2_bayes_corr, color = "Bayes (corr nu)"),
             linetype = "dotted", linewidth = 1) +
  scale_color_manual(values = c("Sample-based" = "red", "Natrella" = "blue",
                                "Bayes (std nu)" = "green",
                                "Bayes (corr nu)" = "purple")) +
  labs(
       x = "Value",
       y = "Frequency",
       color = "Method") +
  theme_minimal() +
  theme(legend.position = "top")

ggsave("football_std_comp.pdf", upper_samp_plot, width = 8,
       height = 8, dpi = 300)
