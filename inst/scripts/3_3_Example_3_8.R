library(conjointMVN)
library(here)

set.seed(123)

# 1. Parameters matching Example 3.7
N <- 1e6
k <- 4

mu    <- c(10, 20, 30, 40)
sigma <- c(1, 2, 1, 5)

rho_12 <- 0.36; rho_13 <- 0.25; rho_14 <- 0.03
rho_23 <- 0.16; rho_24 <- 0.12; rho_34 <- 0.10

R_tilde <- matrix(c(
  1.00,   rho_12, rho_13, rho_14,
  rho_12, 1.00,   rho_23, rho_24,
  rho_13, rho_23, 1.00,   rho_34,
  rho_14, rho_24, rho_34, 1.00
), nrow = k, byrow = TRUE)

# 2. Construct the 4 x 10 loading matrix M of explicit Eq. (27) and verify M * M^T == R_tilde
d1 <- sqrt(1 - rho_12 - rho_13 - rho_14)
d2 <- sqrt(1 - rho_12 - rho_23 - rho_24)
d3 <- sqrt(1 - rho_13 - rho_23 - rho_34)
d4 <- sqrt(1 - rho_14 - rho_24 - rho_34)

M <- matrix(0, nrow = 4, ncol = 10)
M[1, c(1, 2, 3, 4)]  <- c(d1, sqrt(rho_12), sqrt(rho_13), sqrt(rho_14))
M[2, c(2, 5, 6, 7)]  <- c(sqrt(rho_12), d2, sqrt(rho_23), sqrt(rho_24))
M[3, c(3, 6, 8, 9)]  <- c(sqrt(rho_13), sqrt(rho_23), d3, sqrt(rho_34))
M[4, c(4, 7, 9, 10)] <- c(sqrt(rho_14), sqrt(rho_24), sqrt(rho_34), d4)

max_diff_R <- max(abs(M %*% t(M) - R_tilde))

# Verify covariance identity of W: Sigma_W = diag(sigma) * (M * M^T) * diag(sigma)
Sigma_W_theo <- diag(sigma) %*% R_tilde %*% diag(sigma)
Sigma_W_exp  <- diag(sigma) %*% (M %*% t(M)) %*% diag(sigma)
max_diff_Cov <- max(abs(Sigma_W_exp - Sigma_W_theo))

# 3. Simulate N = 10^6 realizations via the explicit shared-summand equations (Eq. 27)
X <- matrix(rnorm(N * 10), nrow = N, ncol = 10)

C12 <- X[, 2] * sqrt(rho_12)
C13 <- X[, 3] * sqrt(rho_13)
C14 <- X[, 4] * sqrt(rho_14)
C23 <- X[, 6] * sqrt(rho_23)
C24 <- X[, 7] * sqrt(rho_24)
C34 <- X[, 9] * sqrt(rho_34)

Z_tilde <- matrix(0, nrow = N, ncol = k)
Z_tilde[, 1] <- X[, 1] * d1 + C12 + C13 + C14
Z_tilde[, 2] <- C12 + X[, 5] * d2 + C23 + C24
Z_tilde[, 3] <- C13 + C23 + X[, 8] * d3 + C34
Z_tilde[, 4] <- C14 + C24 + C34 + X[, 10] * d4

W <- sweep(sweep(Z_tilde, 2, sigma, "*"), 2, mu, "+")

# 4. Compute marginal moments and sample correlation matrix of W
means       <- colMeans(W)
vars        <- apply(W, 2, var)
skew        <- apply(W, 2, function(x) mean((x - mean(x))^3) / sd(x)^3)
kurt        <- apply(W, 2, function(x) mean((x - mean(x))^4) / sd(x)^4 - 3)
cor_mat     <- cor(W)
max_cor_err <- max(abs(cor_mat - R_tilde))

# 5. Format clean LaTeX table code (identical structure to Tables 1, 2 & 3)
fmt <- function(x) {
  x <- round(x, 4) + 0
  sprintf("$%.4f$", x)
}

make_moment_row <- function(label, theo_str, emp_values) {
  paste0(label, " & ", theo_str, " & ", paste(fmt(emp_values), collapse = " & "), " \\\\")
}

make_cor_row <- function(label, emp_values, is_first = FALSE) {
  prefix <- if (is_first) "\\rule{0pt}{3ex}" else ""
  paste0(prefix, label, " &  & ", paste(fmt(emp_values), collapse = " & "), " \\\\")
}

col_headers <- paste(sprintf("$W_%d$", 1:k), collapse = " & ")

latex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{Theoretical and empirical moments alongside the sample correlation matrix $\\widehat{\\mathbf{R}}$ of $\\mathbf{W}$ generated via the explicit $\\text{NEW}_4\\text{D}_2$ equations ($\\boldsymbol{\\mu} = (10,20,30,40)^\\top$, $\\boldsymbol{\\sigma} = (1,2,1,5)^\\top$, $N = 10^6$ replications).}",
  "\\label{tab:mc_verification_new4d2}",
  sprintf("\\begin{tabular}{lc%s}", paste(rep("c", k), collapse = "")),
  "\\toprule",
  paste0("\\textbf{Statistic} & \\textbf{Theoretical} & ", col_headers, " \\\\"),
  "\\midrule",
  make_moment_row("Mean ($\\mu_i$)", "$(10,20,30,40)$", means),
  make_moment_row("Variance ($\\sigma_i^2$)", "$(1,4,1,25)$", vars),
  make_moment_row("Skewness", "$0.0000$", skew),
  make_moment_row("Excess Kurtosis", "$0.0000$", kurt),
  "\\midrule",
  sprintf("\\multicolumn{%d}{l}{\\textit{Sample Correlation Matrix $\\widehat{\\mathbf{R}}$}} \\\\", k + 2),
  "\\midrule",
  sapply(1:k, function(i) make_cor_row(sprintf("$W_%d$", i), cor_mat[i, ], is_first = (i == 1))),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

# 6. Write table exclusively to file and print concise diagnostics in console
out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "table4.tex")
writeLines(latex_lines, out_file)

cat("=== EXAMPLE 3.8 VERIFICATION SUMMARY ===\n")
cat(sprintf("Max |M * M^T - R_tilde|       : %.2e (machine precision)\n", max_diff_R))
cat(sprintf("Max |Cov_explicit - Cov_theo| : %.2e (machine precision)\n", max_diff_Cov))
cat(sprintf("Max MC correlation error      : %.4f\n", max_cor_err))
cat("LaTeX table saved silently to :", out_file, "\n")
