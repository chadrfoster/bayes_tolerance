# Compare the different confidence values with the adjusted nu correction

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

plot_sample_sizes <- c(5, 6, 7, 8, 9, 10, 12.5, 15, 17.5, 20, 22.5, 25, 27.5, 30)
range_of_confidence <- c(0.90, 0.95, .99)


# Calculate the tolerance factor
nat_k_factors <- sapply(range_of_confidence, function(conf) {
  nat_k_factor(plot_sample_sizes, nat_tail_prob, conf)
})

# Calculate the bayes multipliers
bayes_corr_factors <- sapply(range_of_confidence, function(conf) {
  sqrt(qinvchisq(conf, v = nu_corrected(plot_sample_sizes), s = 1))
})

# Plot the curves for each confidence levels
df_plot <- data.frame(
  sample_size = rep(plot_sample_sizes, times = length(range_of_confidence)),
  confidence = rep(range_of_confidence, each = length(plot_sample_sizes)),
  nat_k = as.vector(nat_k_factors),
  bayes_corr = as.vector(bayes_corr_factors)
)

p <- ggplot(df_plot, aes(x = sample_size, color = factor(confidence))) +
  geom_line(aes(y = nat_k), linetype = "solid") +
  geom_line(aes(y = bayes_corr), linetype = "dashed") +
  labs(
    x = "Sample Size",
    y = "Tolerance Factor",
    color = "Confidence Level"
  ) +
  theme_minimal() +
  ylim(2, 8) +
  scale_color_grey() +
  theme(legend.position = "right") +
  annotate("text", x = df_plot[38, "sample_size"],
           y = df_plot[38, "nat_k"] + 0.05,
           label = "Tolerance Multiplier", color = "black")+
  annotate("text", x = df_plot[38, "sample_size"],
           y = df_plot[38, "bayes_corr"] + 0.05,
           label = "Bayes Correction", color = "black")


ggsave("compare_confidence.pdf", plot = p, width = 10, height = 6, device = cairo_pdf)
print(p)