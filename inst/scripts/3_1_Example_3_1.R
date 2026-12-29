library(conjointMVN)
library(here)

# 1. Parameters from Example 3.1
k <- 3
c <- 6
n <- 12
rho <- c / n          # 0.5
rho_tilde <- 0.8      # target equicorrelation

mu    <- c(10, 20, 30)
sigma <- c(2, 5, 1)

# 2. Step 1: Base vector generation from given blocks S_0, S_1, S_2, S_3
S0 <- c(0.40, 0.70, 0.20, 0.80, 0.50, 0.60)
S1 <- c(0.30, 0.50, 0.60, 0.40, 0.70, 0.50)
S2 <- c(0.10, 0.80, 0.40, 0.90, 0.20, 0.30)
S3 <- c(0.90, 0.60, 0.70, 0.50, 0.80, 0.40)

block_sums <- c(sum(S0), sum(S1), sum(S2), sum(S3))

Z_base <- c(
  sum(S0) + sum(S1) - n / 2,
  sum(S0) + sum(S2) - n / 2,
  sum(S0) + sum(S3) - n / 2
)
Z_bar <- mean(Z_base)

# 3. Step 2: Target correlation and marginal scaling (Scalar O(k) formula, Eq. 15)
alpha <- sqrt((1 - rho_tilde) / (1 - rho))
beta  <- sqrt((1 + (k - 1) * rho_tilde) / (1 + (k - 1) * rho)) - alpha

Z_tilde <- alpha * Z_base + beta * Z_bar
W <- mu + sigma * Z_tilde

# 4. Prepare compact summary output
out_lines <- c(
  "=== VERIFICATION OF EXAMPLE 3.1 ===",
  sprintf("Block sums (S0, S1, S2, S3) : (%s)", paste(sprintf("%.2f", block_sums), collapse = ", ")),
  sprintf("Base vector Z_bar_bar       : (%s)", paste(sprintf("%.4f", Z_base), collapse = ", ")),
  sprintf("Sample mean Z_bar           : %.4f", Z_bar),
  sprintf("Weights (alpha, beta)       : (%s)", paste(sprintf("%.4f", c(alpha, beta)), collapse = ", ")),
  sprintf("Standardized Z_tilde        : (%s)", paste(sprintf("%.4f", Z_tilde), collapse = ", ")),
  sprintf("Final realization W         : (%s)", paste(sprintf("%.4f", W), collapse = ", "))
)

# 5. Write to C:/conjointMVN/inst/output/example_3_1.txt and preview in console
out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "example_3_1.txt")
writeLines(out_lines, out_file)

cat(out_lines, sep = "\n")
cat("\nSaved to:", out_file, "\n")
