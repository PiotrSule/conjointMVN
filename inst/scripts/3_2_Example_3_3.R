library(conjointMVN)
library(here)

# 1. Parameters from Example 3.3
mu    <- c(5, 10, 15)
sigma <- c(2, 1, 4)

rho_12 <- 0.36
rho_13 <- 0.25
rho_23 <- 0.16

# 2. Given standard normal variates
X11 <-  0.50
X12 <- -0.80
X13 <-  1.20
X22 <- -0.40
X23 <-  0.60
X33 <- -1.10

# 3. Compute standardized components Z_tilde (Definition 3.3, Eq. 16)
Z1_tilde <- X11 * sqrt(1 - rho_12 - rho_13) + X12 * sqrt(rho_12) + X13 * sqrt(rho_13)
Z2_tilde <- X12 * sqrt(rho_12) + X22 * sqrt(1 - rho_12 - rho_23) + X23 * sqrt(rho_23)
Z3_tilde <- X13 * sqrt(rho_13) + X23 * sqrt(rho_23) + X33 * sqrt(1 - rho_13 - rho_23)

Z_tilde <- c(Z1_tilde, Z2_tilde, Z3_tilde)
W <- mu + sigma * Z_tilde

# 4. Prepare compact summary output
out_lines <- c(
  "=== VERIFICATION OF EXAMPLE 3.3 (NEW_3D_2) ===",
  sprintf("Standardized Z_tilde : (%s)", paste(sprintf("%.4f", Z_tilde), collapse = ", ")),
  sprintf("Final realization W  : (%s)", paste(sprintf("%.4f", W), collapse = ", "))
)

# 5. Write to C:/conjointMVN/inst/output/example_3_3.txt and preview in console
out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "example_3_3.txt")
writeLines(out_lines, out_file)

cat(out_lines, sep = "\n")
cat("\nSaved to:", out_file, "\n")
