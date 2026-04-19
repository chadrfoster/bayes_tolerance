

library(ggplot2)

# Match the tail probability
# of a posterior estimate with the noncentral t distribution k factor

sample_sizes <- c(3, 4, 5, 10, 15, 20, 25, 30)

# Tail/confidence levels of interest
nat_tail_prob <- 0.99
confidence <- 0.95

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

nat_k_factor_opt <- function(n, p, gamma) {
  z_p <- qnorm(p)
  df <- n - 1
  ncp <- sqrt(n) * z_p

  objective <- function(k) {
    pt(k * sqrt(n), df = df, ncp = ncp, lower.tail = FALSE) - (1 - gamma)
  }
  uniroot(objective, lower = 0, upper = 50)$root
}

#Use the built in capability.
nat_k_factor <- function(n, p, gamma) {
  z_p <- qnorm(p)
  df <- n - 1
  ncp <- sqrt(n) * z_p
  qt(1 - gamma, df = df, ncp = ncp, lower.tail = FALSE) / sqrt(n)
}


gamma <- confidence
p <- nat_tail_prob
n <- 10

nat_k_factor(n, p, gamma)
nat_k_factor_opt(n, p, gamma)


# At 99% probability with 95% Confidence equivalent.
# Show the ratio of the NCT k factor to the prior size can be matched.
s_eq_results <- lapply(sample_sizes, function(s) {
  s_eq <- nat_k_factor(s, nat_tail_prob, confidence)
  opt_fun <- function(t) {
    (sqrt(qinvchisq(nat_tail_prob, v = t, s = 1)) - s_eq)^2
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


mod <- lm(t_eq ~ s + I(1/sqrt(s)) + I(1/s), data = s_eq_df)
mod_summary <- summary(mod)
print(mod_summary)

# Save the results to a tex file for 
library(xtable)
print(xtable(mod_summary), file = "model_summary.tex")


# mod1 <- lm(t_eq ~ I(-s^-.5 + (s^.5)/25), data = s_eq_df)
# summary(mod1)

# mod2 <- lm(I(t_eq^2) ~ s+I(1/s), data = s_eq_df)
# summary(mod2)

# mod3 <- lm(t_eq~log(s)+I(1/s), data = s_eq_df)
# summary(mod3)
# mod4 <- lm(t)
# 1.832*(1+log(s)/2-2*s)

# mod4 <- lm(t_eq~I(qnorm(.99)^2/(s^2-1)^2), data=s_eq_df)
# summary(mod4)

# mod4 <- lm(t_eq~I(s^-4), data=s_eq_df)
# summary(mod4)



pred_val <- predict(mod, data.frame(s = s_eq_df$s))

plot(s_eq_df$s, s_eq_df$t_eq, type = "b",
     xlab = "Sample Size (s)", ylab = "Equivalent T Sample Size (t_eq)")
points(s_eq_df$s, pred_val, type = "b", col = "Red", lwd = 2)

plot(s_eq_df$s, pred_val-s_eq_df$t_eq, type = "b",
     xlab = "Sample Size (s)", ylab = "Error in T Sample Size Prediction", lwd = 2, col = "Blue")

bayes_k_factor_mod <- function(n, prob, mod) {
  bayes_var <- qinvchisq(prob, v = predict(mod, data.frame(s = n)), s = 1)
  sqrt(bayes_var)
}

bayes_k_factor <- function(n, prob, mod) {
  bayes_var <- qinvchisq(prob, v = 5 * (1 + sqrt(n)/25 - 1/sqrt(n)), s = 1)
  sqrt(bayes_var)
}

nat_k_vals <- lapply(sample_sizes, nat_k_factor, nat_tail_prob, confidence)
bay_k_vals_mod <- lapply(sample_sizes, bayes_k_factor_mod,
                         prob = nat_tail_prob, mod = mod)

# Plot #2 - Comparison of k factors across sample sizes
pdf("k_comparison_3_30.pdf", width = 8, height = 6)
plot(sample_sizes, nat_k_vals, type = "b", xlab = "Sample Size (n)",
     ylab = "k Factor", col = "Red", pch = 16)
points(sample_sizes, bay_k_vals, type = "b", col = "Blue", pch = 17)
points(sample_sizes, bay_k_vals_mod, type = "b", col = "Green", pch = 18)
legend("topright", legend = c("Tolerance k factor", "Bayes k factor (model)",
                              "Bayes k factor (approximate)"),
       col = c("Red", "Green", "Blue"), pch = c(16, 18, 17), lwd = 2)
dev.off()

# Plot the distribution of the SD for 
# Bayes and NCT approaches for a sample size of 10.
n <- 10

print(nat_k_factor(n, nat_tail_prob, confidence))
print(sqrt(qinvchisq(nat_tail_prob, v = predict(mod, data.frame(s = n)), s = 1)))

p <- seq(0.5, 0.999, length.out = 100)
bayes_sd <- sqrt(qinvchisq(p, v = n-1, s = 1))
bayes_sd <- unlist(bayes_sd)

bayes_sd_mod <- sqrt(qinvchisq(p, v = predict(mod, data.frame(s = n)), s = 1))
bayes_sd_mod <- unlist(bayes_sd_mod)

nat_sd <- lapply(p, function(prob) {
  nat_k_factor(n, prob, confidence)})
nat_sd <- unlist(nat_sd)

# Plot 1 - CDF Comparison
pdf("cdf_comparison_n10.pdf", width = 8, height = 6)
plot(nat_sd, p, type = "l", col = "Red", lwd = 2,
     xlab = "Z", ylab = "Cumulative Probability",
     main="CDF Comparison for N=10")
points(bayes_sd, p, type = "l", col = "Blue", lwd = 2)
abline(h = 0.99, lty = 2)
legend("bottomright", legend = c("Tolerance SD at 95% Confidence",
                                 "Bayes Uninformed Prior SD"),
       col = c("Red", "Blue"), lwd = 2)
dev.off()


plot(nat_sd, p, type = "l", col = "Red", lwd = 2,
     xlab = "Z", ylab = "Cumulative Probability",
     main="CDF Comparison for N=10")
points(bayes_sd, p, type = "l", col = "Blue", lwd = 2)
points(bayes_sd_mod, p, type = "l", lty = "dashed", col = "Blue", lwd = 2)

abline(h = 0.99, lty = 2)
legend("bottomright", legend = c("Tolerance SD at 95% Confidence",
                                 "Bayes Uninformed Prior SD",
                                 "Bayes Uninformed Modified Prior SD"),
       col = c("Red", "Blue", "Blue"),
       lty = c("solid", "solid", "dashed"), lwd = 2)

#Newocmb experiment
library(BayesDA)

data(light)

pdf("hist_newcomb.pdf", width = 8, height = 6)
hist(light, freq = FALSE, main = "Newcomb's Light Speed Experiment", xlab = "Deviations from 24800 nanoseconds")
dev.off()


sd_light <- sd(light)
n_light <- length(light)
s_samp <- sqrt(rinvchisq(1000, v=n_light-1, s=sd_light))
mu_samp <- rnorm(1000, mean = mean(light), sd = s_samp/sqrt(n_light))
q1 <- quantile(mu_samp, probs = c(0.025, 0.975))
cat("Light Data - Uninformative Prior:\n")
cat("Bounds(95%):", sprintf("%.2f-%.2f", q1[1], q1[2]), "\n")

s_samp <- sqrt(rinvchisq(1000, v= predict(mod, data.frame(s = )), s=sd_light))
mu_samp <- rnorm(1000, mean = mean(light), sd = s_samp/sqrt(n_light))
q2 <- quantile(mu_samp, probs = c(0.025, 0.975))
cat("Light Data - Matched Prior:\n")
cat("Bounds (95%):", sprintf("%.2f-%.2f", q2[1], q2[2]), "\n")

# What about updateing the model with the new data?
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

par(mfrow = c(1, 3))

hist(fb1_score_diff, xlim = c(xmin, xmax), freq = FALSE, 
     main = "1981, 1983, 1984 Seasons",
     xlab = "Outcome", ylab = "Density", breaks = 5)
lines(density(fb1_score_diff), col = "black", lwd = 2)

hist(fb2_score_diff, xlim = c(xmin, xmax), freq = FALSE, 
     main = "1985, 1986, 1988 Seasons",
     xlab = "Outcome", ylab = "Density", breaks = 5)
lines(density(fb2_score_diff), col = "black", lwd = 2)

hist(fb3_score_diff, xlim = c(xmin, xmax), freq = FALSE, 
     main = "1989-1992 Seasons",
     xlab = "Outcome", ylab = "Density", breaks = 5)
lines(density(fb3_score_diff), col = "black", lwd = 2)

par(mfrow = c(1, 1))

# First lets do the normal method.

mu_0 <- mean(fb1_score_diff)
s_0 <- sd(fb1_score_diff)
v_0 <- length(fb2_score_diff)

ub1 <- sqrt(qinvchisq(.975, v=v_0-1, s=s_0))
lb1 <- sqrt(qinvchisq(.025, v=v_0-1, s=s_0))

cat("Score Diff Initial:\n")
cat("95% Bounds:", sprintf("%.2f-%.2f", lb1, ub1), "\n")

mu_1 <- mean(fb2_score_diff)
s_1 <- sd(fb2_score_diff)
v_1 <- length(fb2_score_diff)
v_n <- v_0 + v_1
s_n <- sqrt((v_0 * s_0^2 + (v_1 - 1) * s_1^2 + (v_1 * v_0 * (mu_1 - mu_0)^2) / v_n) / v_n)
ub2 <- sqrt(qinvchisq(.975, v = v_n, s = s_n))
lb2 <- sqrt(qinvchisq(.025, v = v_n, s = s_n))
cat("Score Diff Updated:\n")
cat("95% Bounds:", sprintf("%.2f-%.2f", lb2, ub2), "\n")

# Find some other comparison
std_samp <- vector(mode = "numeric", length = 5000)
for (i in 1:length(std_samp)) {
  f_samp <- football[sample(seq_len(nrow(football)), size = nrow(fb1), replace = TRUE),]
  s_samp <- aggregate(score_diff ~ week, data = f_samp, mean)
  s_samp <- unlist(s_samp$score_diff)
  std_samp[i] <- sd(s_samp)
}

ub3 <- quantile(std_samp, probs = 0.975)
lb3 <- quantile(std_samp, probs = 0.025)
cat("Score Diff Actual:\n")
cat("95% Bounds:", sprintf("%.2f-%.2f", lb3, ub3), "\n")

# Create a horizontal bar chart of the three
score_diff_bounds <- data.frame(
  Group = c("Group 1 Initial Bayes Estimate",
            "Group 2 Updated Bayes Estimate",
            "Group 3 Bootstrapped Estimate"),
  Lower = c(lb1, lb2, lb3),
  Upper = c(ub1, ub2, ub3)
)

ggplot(score_diff_bounds, aes(x = Group)) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.2) +
  geom_point(aes(y = Lower), color = "blue", size = 3) +
  geom_point(aes(y = Upper), color = "red", size = 3) +
  labs(title = "Football Score Difference Standard Deviation ",
       y = "Standard Deviation 95% Range") +
  theme_minimal(base_size = 14)


# Compare with corrected value
ub1_c <- sqrt(qinvchisq(.975, v = predict(mod, data.frame(s = v_0)), s = s_0))
lb1_c <- sqrt(qinvchisq(.025, v = predict(mod, data.frame(s = v_0)), s = s_0))

cat("Score Diff Initial:\n")
cat("95% Bounds:", sprintf("%.2f-%.2f", lb1, ub1), "\n")
cat("95% Corrected Bounds:", sprintf("%.2f-%.2f", lb1_c, ub1_c), "\n")

ub2_c <- sqrt(qinvchisq(.975, v = predict(mod, data.frame(s = v_n)), s = s_n))
lb2_c <- sqrt(qinvchisq(.025, v = predict(mod, data.frame(s = v_n)), s = s_n))
cat("Score Diff Updated:\n")
cat("95% Bounds:", sprintf("%.2f-%.2f", lb2, ub2), "\n")
cat("95% Corrected Bounds:", sprintf("%.2f-%.2f", lb2_c, ub2_c), "\n")


# Create a horizontal bar chart of the three
score_diff_bounds2 <- data.frame(
  Group = c("Group 1 Initial Corrected Bayes Estimate",
            "Group 2 Updated Corrected Bayes Estimate",
            "Group 3 Bootstrapped Estimate"),
  Lower = c(lb1_c, lb2_c, lb3),
  Upper = c(ub1_c, ub2_c, ub3)
)

ggplot(score_diff_bounds2, aes(x = Group)) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.2) +
  geom_point(aes(y = Lower), color = "blue", size = 3) +
  geom_point(aes(y = Upper), color = "red", size = 3) +
  labs(title = "Football Score Difference Standard Deviation ",
       y = "Standard Deviation 95% Range") +
  theme_minimal(base_size = 14)


# Add everything to one graph 
score_diff_bounds_all <- rbind(
  data.frame(Group = "Initial Bayes Estimate", Lower = lb1, Upper = ub1, Type = "Uncorrected"),
  
  data.frame(Group = "Updated Bayes Estimate", Lower = lb2, Upper = ub2, Type = "Uncorrected"),
  
  data.frame(Group = "Bootstrapped Estimate", Lower = lb3, Upper = ub3, Type = "Uncorrected"),
  
  data.frame(Group = "Initial Corrected Bayes Estimate", Lower = lb1_c, Upper = ub1_c, Type = "Corrected"),
  
  data.frame(Group = "Updated Corrected Bayes Estimate", Lower = lb2_c, Upper = ub2_c, Type = "Corrected"),
)
ggplot(score_diff_bounds_all, aes(x = Group, color = Type)) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.2, position = position_dodge(width = 0.5)) +
  geom_point(aes(y = Lower), size = 3, position = position_dodge(width = 0.5)) +
  geom_point(aes(y = Upper), size = 3, position = position_dodge(width = 0.5)) +
  labs(title = "Football Score Difference Standard Deviation ",
       y = "Standard Deviation 95% Range") +
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("Uncorrected" = "blue", "Corrected" = "red")) +
  theme(legend.title=element_blank())


# create a histogram of the std_samp and then create error bars underneath showing the ub and lb for ub_1 and lb_1, ub_2 and lb_2, and ub_1c and lb_1c, ub_2c and lb_2c.
std_samp_df <- data.frame(std_samp = std_samp)

score_diff_error_bounds <- data.frame(
  Group = c("Group 1 Bayes Estimate",
            "Group 1+2 Bayes Estimate",
            "Group 1 Corrected Bayes Estimate",
            "Group 1+2 Corrected Bayes Estimate"),
  Lower = c(lb1, lb2, lb1_c, lb2_c),
  Upper = c(ub1, ub2, ub1_c, ub2_c)
)

# Histogram of the bootstrap standard deviations
score_diff_error_bounds$y <- - (seq_len(nrow(score_diff_error_bounds)) * 4 - 1)

# Combine the histogram with horizontal error bars placed below it

# Create the plot object
std_samp_plot <- ggplot() +
  geom_histogram(data = std_samp_df, aes(x = std_samp, y = (..count..)^0.5),
                 binwidth = diff(range(std_samp)) / 30, fill = "lightblue", color = "black") +
  geom_errorbarh(data = score_diff_error_bounds,
                 aes(y = y, xmin = Lower, xmax = Upper),
                 height = 1.5, size = 1, color = "black") +
  geom_point(data = score_diff_error_bounds,
             aes(x = Lower, y = y), color = "blue", size = 3) +
  geom_point(data = score_diff_error_bounds,
             aes(x = Upper, y = y), color = "red", size = 3) +
  scale_y_continuous(
    name = "",
    breaks = c(0, score_diff_error_bounds$y),
    labels = c("Bootstrap SD Count", score_diff_error_bounds$Group),
    limits = c(min(score_diff_error_bounds$y) - 1, NA),
    expand = expansion(add = c(0.2, 0.2))
    ) +
  labs(
       x = "Standard Deviation",
       y = "Bootstrapped SD") +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(hjust = 1))

std_samp_plot


ggsave("football_std_comp.pdf", std_samp_plot, width = 8, height = 8, dpi = 300)
