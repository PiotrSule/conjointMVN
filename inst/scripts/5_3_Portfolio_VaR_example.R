library(conjointMVN)
library(MASS)
library(here)

set.seed(2026)

# Portfolio setup: k = 50 assets, N = 10^6 Monte Carlo scenarios
k <- 50
N <- 1e6
weights <- rep(1 / k, k)
mu_daily <- seq(0.0002, 0.0008, length.out = k)
sigma_daily <- seq(0.012, 0.028, length.out = k)

# Stress regime: homogeneous systemic correlation (rho = 0.5)
R_stress <- matrix(0.5, nrow = k, ncol = k) + 0.5 * diag(k)

# Normal regime: heterogeneous AR(1) cross-asset correlation (rho = 0.7)
R_normal <- outer(1:k, 1:k, function(i, j) 0.7^abs(i - j))

calc_risk <- function(returns_mat, w, alpha = 0.99) {
  port_ret <- as.vector(returns_mat %*% w)
  losses <- -port_ret
  var_val <- unname(quantile(losses, probs = alpha))
  es_val  <- mean(losses[losses >= var_val])
  c(VaR_99 = var_val * 100, ES_99 = es_val * 100) # in %
}

# 1. Stress regime comparison (O(Nk) dispatch)
t_mass_s <- system.time(X_mass_s <- MASS::mvrnorm(N, mu = mu_daily, Sigma = diag(sigma_daily) %*% R_stress %*% diag(sigma_daily)))["elapsed"]
t_kd1_s  <- system.time(X_kd1_s  <- r_new_kd1(N, R_tilde = R_stress, mu = mu_daily, sigma = sigma_daily))["elapsed"]
t_kd2_s  <- system.time(X_kd2_s  <- r_new_kd2(N, R_tilde = R_stress, mu = mu_daily, sigma = sigma_daily))["elapsed"]

# 2. Normal regime comparison (Lower-triangular transition)
t_mass_n <- system.time(X_mass_n <- MASS::mvrnorm(N, mu = mu_daily, Sigma = diag(sigma_daily) %*% R_normal %*% diag(sigma_daily)))["elapsed"]
t_kd1_n  <- system.time(X_kd1_n  <- r_new_kd1(N, R_tilde = R_normal, mu = mu_daily, sigma = sigma_daily))["elapsed"]
t_kd2_n  <- system.time(X_kd2_n  <- r_new_kd2(N, R_tilde = R_normal, mu = mu_daily, sigma = sigma_daily))["elapsed"]

res_stress <- rbind(
  MASS    = c(Time_ms = unname(t_mass_s) * 1000, calc_risk(X_mass_s, weights)),
  NEW_kD1 = c(Time_ms = unname(t_kd1_s)  * 1000, calc_risk(X_kd1_s,  weights)),
  NEW_kD2 = c(Time_ms = unname(t_kd2_s)  * 1000, calc_risk(X_kd2_s,  weights))
)

res_normal <- rbind(
  MASS    = c(Time_ms = unname(t_mass_n) * 1000, calc_risk(X_mass_n, weights)),
  NEW_kD1 = c(Time_ms = unname(t_kd1_n)  * 1000, calc_risk(X_kd1_n,  weights)),
  NEW_kD2 = c(Time_ms = unname(t_kd2_n)  * 1000, calc_risk(X_kd2_n,  weights))
)

out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "example_5_3.txt")

summary_lines <- c(
  "=== PORTFOLIO RISK ESTIMATION EXAMPLE (k = 50, N = 10^6) ===",
  "",
  "--- STRESS REGIME (Equicorrelated, rho = 0.5) ---",
  capture.output(print(round(res_stress, 3))),
  "",
  "--- NORMAL REGIME (Heterogeneous AR(1), rho = 0.7) ---",
  capture.output(print(round(res_normal, 3)))
)

writeLines(summary_lines, out_file)

cat(paste(summary_lines, collapse = "\n"), "\n")
cat("\nResults saved silently to:", out_file, "\n")
