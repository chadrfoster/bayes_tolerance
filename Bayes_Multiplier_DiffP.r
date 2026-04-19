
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

nat_k_factor <- function(n, p, gamma) {
  z_p <- qnorm(p)
  df <- n - 1
  ncp <- sqrt(n) * z_p
  qt(1 - gamma, df = df, ncp = ncp, lower.tail = FALSE) / sqrt(n)
}



fit_prob <- function(p, confidence, sample_sizes){
  s_eq_results <- lapply(sample_sizes, function(s) {
    s_eq <- nat_k_factor(s, p, confidence)
    opt_fun <- function(t) {
      (sqrt(qinvchisq(p, v = t, s = 1)) - s_eq)^2
    }
    opt <- optimize(opt_fun, lower = 1e-6, upper = 5000)
    t_eq <- opt$minimum
    list(s = s, t_eq = t_eq)
  })

  s_eq_df <- do.call(rbind, lapply(s_eq_results, function(res) {
    data.frame(s = res$s, t_eq = res$t_eq)
  }))

  #mod <- lm(t_eq ~ I(1 / sqrt(s)) + I(1 / s), data = s_eq_df)
  mod <- lm(t_eq ~ s +I(1/sqrt(s)) + I(1/s), data = s_eq_df)
  sum_mod <- summary(mod)

  list(R = sum_mod$adj.r.squared,
       I = mod$coeff[1],
       A = mod$coeff[2],
       B = mod$coeff[3])
}

p <- c(.5, .65, .8, .85, .9, .95, .975, .99, .999)
prob_lin <- lapply(p, fit_prob, confidence, sample_sizes)


s_eq_df <- do.call(rbind, lapply(prob_lin, function(res) {
  data.frame(R = res[1], I = res[2], A = res[3], B = res[4])
}))

plot_prob <- function() {
  plot(p, s_eq_df$R, type = 'b',
       ylim = c(0, 1),
       main = "Probability at 95% Confidence",
       xlab = "Tail Probability",
       ylab = "Regression Modified R-squared")
}

pdf("bayes_probab_range_fit.pdf", width = 8, height = 6)
plot_prob()
dev.off()

#par(mfrow=c(3,2))
#plot(s_eq_df$I, s_eq_df$A, type='b', main='A')
#plot(s_eq_df$I, s_eq_df$B, type='b', main='B')
#plot(qnorm(p), s_eq_df$I, type='b')
#plot(qnorm(p), s_eq_df$A, type='b')
#plot(qnorm(p), s_eq_df$B, type='b')
