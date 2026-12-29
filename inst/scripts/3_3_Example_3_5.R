library(conjointMVN)
library(here)

# 1. Parameters from Example 3.5
k <- 4
c <- 6
n <- 12

mu    <- c(1, 2, 3, 4)
sigma <- c(2, 2, 2, 2)

# AR(1) target correlation matrix with rho_ij = 0.5^|i - j|
R_tilde <- outer(1:k, 1:k, function(i, j) 0.5^abs(i - j))

# Given base vector realization Z_bar_bar
Z_base <- c(0.40, -0.20, 0.80, -0.60)

# 2. Compute lower-triangular Cholesky factor L_tilde of R_tilde
L_tilde <- t(chol(R_tilde))

# 3. Evaluate explicit transition coefficients A_ij from Eq. (26)
A21 <- L_tilde[2, 1] - (sqrt(3) / 3) * L_tilde[2, 2]
A22 <- (2 * sqrt(3) / 3) * L_tilde[2, 2]

A31 <- L_tilde[3, 1] - (sqrt(3) / 3) * L_tilde[3, 2] - (sqrt(6) / 6) * L_tilde[3, 3]
A32 <- (2 * sqrt(3) / 3) * L_tilde[3, 2] - (sqrt(6) / 6) * L_tilde[3, 3]
A33 <- (sqrt(6) / 2) * L_tilde[3, 3]

A41 <- L_tilde[4, 1] - (sqrt(3) / 3) * L_tilde[4, 2] - (sqrt(6) / 6) * L_tilde[4, 3] - (sqrt(10) / 10) * L_tilde[4, 4]
A42 <- (2 * sqrt(3) / 3) * L_tilde[4, 2] - (sqrt(6) / 6) * L_tilde[4, 3] - (sqrt(10) / 10) * L_tilde[4, 4]
A43 <- (sqrt(6) / 2) * L_tilde[4, 3] - (sqrt(10) / 10) * L_tilde[4, 4]
A44 <- (2 * sqrt(10) / 5) * L_tilde[4, 4]

# 4. Evaluate standardized components Z_tilde from Eq. (25)
Z1_tilde <- Z_base[1]
Z2_tilde <- A21 * Z_base[1] + A22 * Z_base[2]
Z3_tilde <- A31 * Z_base[1] + A32 * Z_base[2] + A33 * Z_base[3]
Z4_tilde <- A41 * Z_base[1] + A42 * Z_base[2] + A43 * Z_base[3] + A44 * Z_base[4]

Z_tilde <- c(Z1_tilde, Z2_tilde, Z3_tilde, Z4_tilde)

# 5. Final target realization W = mu + sigma * Z_tilde
W <- mu + sigma * Z_tilde

# 6. Prepare compact summary output
out_lines <- c(
  "=== STEP-BY-STEP REALIZATION OF EXAMPLE 3.5 (EXPLICIT NEW_4D_1) ===",
  sprintf("Cholesky L_tilde row 1       : (%s)", paste(sprintf("%.4f", L_tilde[1, 1]), collapse = ", ")),
  sprintf("Cholesky L_tilde row 2       : (%s)", paste(sprintf("%.4f", L_tilde[2, 1:2]), collapse = ", ")),
  sprintf("Cholesky L_tilde row 3       : (%s)", paste(sprintf("%.4f", L_tilde[3, 1:3]), collapse = ", ")),
  sprintf("Cholesky L_tilde row 4       : (%s)", paste(sprintf("%.4f", L_tilde[4, 1:4]), collapse = ", ")),
  sprintf("Coefficients (A21, A22)      : (%s)", paste(sprintf("%.4f", c(A21, A22)), collapse = ", ")),
  sprintf("Coefficients (A31, A32, A33) : (%s)", paste(sprintf("%.4f", c(A31, A32, A33)), collapse = ", ")),
  sprintf("Coefficients (A41..A44)      : (%s)", paste(sprintf("%.4f", c(A41, A42, A43, A44)), collapse = ", ")),
  sprintf("Standardized Z_tilde         : (%s)", paste(sprintf("%.4f", Z_tilde), collapse = ", ")),
  sprintf("Final realization W          : (%s)", paste(sprintf("%.4f", W), collapse = ", "))
)

# 7. Write to C:/conjointMVN/inst/output/example_3_5.txt and preview in console
out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "example_3_5.txt")
writeLines(out_lines, out_file)

cat(out_lines, sep = "\n")
cat("\nSaved to:", out_file, "\n")
