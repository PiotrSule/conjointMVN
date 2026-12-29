library(conjointMVN)
library(here)

# 1. Parameters from Example 3.7
mu    <- c(10, 20, 30, 40)
sigma <- c(1, 2, 1, 5)

rho_12 <- 0.36; rho_13 <- 0.25; rho_14 <- 0.03
rho_23 <- 0.16; rho_24 <- 0.12; rho_34 <- 0.10

# Given 10 independent N(0,1) variates (X_1, ..., X_10)
X <- c(0.50, -0.50, 0.40, 1.00, -1.00, 0.50, -0.50, 0.20, 0.80, -0.40)

# Step 1: Diagonal weights
d <- c(
  sqrt(1 - rho_12 - rho_13 - rho_14),
  sqrt(1 - rho_12 - rho_23 - rho_24),
  sqrt(1 - rho_13 - rho_23 - rho_34),
  sqrt(1 - rho_14 - rho_24 - rho_34)
)

# Step 2: Shared pairwise conjoint summands (6 multiplications)
C12 <- X[2] * sqrt(rho_12)
C13 <- X[3] * sqrt(rho_13)
C14 <- X[4] * sqrt(rho_14)
C23 <- X[6] * sqrt(rho_23)
C24 <- X[7] * sqrt(rho_24)
C34 <- X[9] * sqrt(rho_34)

conjoint_terms <- c(C12, C13, C14, C23, C24, C34)

# Step 3: Standardized vector Z_tilde (4 additional multiplications)
Z_tilde <- c(
  X[1] * d[1] + C12 + C13 + C14,
  C12 + X[5] * d[2] + C23 + C24,
  C13 + C23 + X[8] * d[3] + C34,
  C14 + C24 + C34 + X[10] * d[4]
)

# Step 4: Final target realization W = mu + sigma * Z_tilde
W <- mu + sigma * Z_tilde

# Prepare compact summary output
out_lines <- c(
  "=== STEP-BY-STEP REALIZATION OF EXAMPLE 3.7 (EXPLICIT NEW_4D_2) ===",
  sprintf("Step 1 - Diagonal weights (d1..d4) : (%s)", paste(sprintf("%.4f", d), collapse = ", ")),
  sprintf("Step 2 - Conjoint terms (C12..C34) : (%s)", paste(sprintf("%.4f", conjoint_terms), collapse = ", ")),
  sprintf("Step 3 - Standardized Z_tilde      : (%s)", paste(sprintf("%.4f", Z_tilde), collapse = ", ")),
  sprintf("Step 4 - Final realization W       : (%s)", paste(sprintf("%.4f", W), collapse = ", "))
)

out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "example_3_7.txt")
writeLines(out_lines, out_file)

cat(out_lines, sep = "\n")
cat("\nSaved to:", out_file, "\n")
