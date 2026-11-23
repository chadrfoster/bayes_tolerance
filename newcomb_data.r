
norm_check <- function(data) {
  message("\n=== Shapiro-Wilk test ===")
  message("p-value: ", round(shapiro.test(data)$p.value, 4))
  return(round(shapiro.test(data)$p.value, 4))
}

library(BayesDA)
#Newcomb experiment
data(light)

# Normality check
norm_check(light)

light_gtz <- light[light>0]
message("\n=== Light speed data (greater than zero) ===")
message("Number of data points removed: ", length(light)-length(light_gtz))
norm_check(light_gtz)

## Check normality for the football group data...

data(football)
football$score_diff <- football$favorite - football$underdog
fb1 <- football[1:672, ]
fb2 <- football[673:(672 * 2), ]
fb3 <- football[(672 * 2 + 1):nrow(football), ]
# Average score_diff by week
fb_all_score_diff <- aggregate(score_diff ~ week, data = football, mean)
fb_all_score_diff <- unlist(fb_all_score_diff$score_diff)

fb1_wk_score_diff <- aggregate(score_diff ~ week, data = fb1, mean)
fb1_score_diff <- unlist(fb1_wk_score_diff$score_diff)
fb2_wk_score_diff <- aggregate(score_diff ~ week, data = fb2, mean)
fb2_score_diff <- unlist(fb2_wk_score_diff$score_diff)
fb3_wk_score_diff <- aggregate(score_diff ~ week, data = fb3, mean)
fb3_score_diff <- unlist(fb3_wk_score_diff$score_diff)

message("\n=== Football data - fb1 score differences ===")
p1 <- norm_check(fb1_score_diff)

message("\n=== Football data - fb2 score differences ===")
p2 <- norm_check(fb2_score_diff)

message("\n=== Football data - fb3 score differences ===")
p3 <- norm_check(fb3_score_diff)

message("\n=== Football data - all score differences ===")
p_all <- norm_check(fb_all_score_diff)

message("Summary: ", p1, ", ", p2, ", ", p3, " total ", p_all)