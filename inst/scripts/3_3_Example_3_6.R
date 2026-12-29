library(conjointMVN)
library(here)

set.seed(123)

# 1. Parameters matching Example 3.5 (AR(1) correlation, non-standard mu & sigma)
N <- 1e6
k <- 4
c <- 6
n <- 12

mu    <- c(1, 2, 3, 4)
sigma <- c(2, 2, 2, 2)

R_tilde <- outer(1:k, 1:k, function(i, j) 0.5^abs(i - j))

# 2. Algebraic verification: Explicit Eq. (26) vs. general build_triangular_A()
A_general <- build_triangular_A(R_tilde, c = c, n = n)
L_tilde   <- t(chol(R_tilde))

A_explicit <- matrix(0, nrow = 4, ncol = 4)
A_explicit[1, 1] <- 1
A_explicit[2, 1] <- L_tilde[2, 1] - (sqrt(3) / 3) * L_tilde[2, 2]
A_explicit[2, 2] <- (2 * sqrt(3) / 3) * L_tilde[2, 2]

A_explicit[3, 1] <- L_tilde[3, 1] - (sqrt(3) / 3) * L_tilde[3, 2] - (sqrt(6) / 6) * L_tilde[3, 3]
A_explicit[3, 2] <- (2 * sqrt(3) / 3) * L_tilde[3, 2] - (sqrt(6) / 6) * L_tilde[3, 3]
A_explicit[3, 3] <- (sqrt(6) / 2) * L_tilde[3, 3]

A_explicit[4, 1] <- L_tilde[4, 1] - (sqrt(3) / 3) * L_tilde[4, 2] - (sqrt(6) / 6) * L_tilde[4, 3] - (sqrt(10) / 10) * L_tilde[4, 4]
A_explicit[4, 2] <- (2 * sqrt(3) / 3) * L_tilde[4, 2] - (sqrt(6) / 6) * L_tilde[4, 3] - (sqrt(10) / 10) * L_tilde[4, 4]
A_explicit[4, 3] <- (sqrt(6) / 2) * L_tilde[4, 3] - (sqrt(10) / 10) * L_tilde[4, 4]
A_explicit[4, 4] <- (2 * sqrt(10) / 5) * L_tilde[4, 4]

max_diff_A <- max(abs(A_explicit - A_general))

# Verify covariance identity: A * Sigma * A^T == R_tilde
Sigma_base <- matrix(c / n, nrow = k, ncol = k)
diag(Sigma_base) <- 1
max_diff_R <- max(abs(A_explicit %*% Sigma_base %*% t(A_explicit) - R_tilde))

# 3. Simulate N = 10^6 realizations using the explicit scalar equations (Eq. 25)
Z_base <- r_new_kd1_base(N = N, k = k, c = c, n = n)

Z_tilde <- matrix(0, nrow = N, ncol = k)
Z_tilde[, 1] <- Z_base[, 1]
Z_tilde[, 2] <- A_explicit[2, 1] * Z_base[, 1] + A_explicit[2, 2] * Z_base[, 2]
Z_tilde[, 3] <- A_explicit[3, 1] * Z_base[, 1] + A_explicit[3, 2] * Z_base[, 2] + A_explicit[3, 3] * Z_base[, 3]
Z_tilde[, 4] <- A_explicit[4, 1] * Z_base[, 1] + A_explicit[4, 2] * Z_base[, 2] + A_explicit[4, 3] * Z_base[, 3] + A_explicit[4, 4] * Z_base[, 4]

W <- sweep(sweep(Z_tilde, 2, sigma, "*"), 2, mu, "+")

# 4. Compute marginal moments and sample correlation matrix of W
means       <- colMeans(W)
vars        <- apply(W, 2, var)
skew        <- apply(W, 2, function(x) mean((x - mean(x))^3) / sd(x)^3)
kurt        <- apply(W, 2, function(x) mean((x - mean(x))^4) / sd(x)^4 - 3)
cor_mat     <- cor(W)
max_cor_err <- max(abs(cor_mat - R_tilde))

# 5. Format clean LaTeX table code (identical structure to Tables 1 & 2)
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
  "\\caption{Theoretical and empirical moments alongside the sample correlation matrix $\\widehat{\\mathbf{R}}$ of $\\mathbf{W}$ generated via the explicit $\\text{NEW}_4\\text{D}_1$ equations ($\\boldsymbol{\\mu} = (1,2,3,4)^\\top$, $\\boldsymbol{\\sigma} = (2,2,2,2)^\\top$, $\\text{AR}(1)$ with $\\tilde{\\rho}_{ij} = 0.5^{|i-j|}$, $N = 10^6$ replications).}",
    "\\label{tab:mc_verification_new4d1}",
  sprintf("\\begin{tabular}{lc%s}", paste(rep("c", k), collapse = "")),
  "\\toprule",
  paste0("\\textbf{Statistic} & \\textbf{Theoretical} & ", col_headers, " \\\\"),
  "\\midrule",
  make_moment_row("Mean ($\\mu_i$)", "$(1,2,3,4)$", means),
  make_moment_row("Variance ($\\sigma_i^2$)", "$4.0000$", vars),
  make_moment_row("Skewness", "$0.0000$", skew),
  make_moment_row("Excess Kurtosis", "$-0.1000$", kurt),
  "\\midrule",
  sprintf("\\multicolumn{%d}{l}{\\textit{Sample Correlation Matrix $\\widehat{\\mathbf{R}}$ (Theoretical $\\text{AR}(1)$: $0.5^{|i-j|}$)}} \\\\", k + 2),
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

out_file <- file.path(out_dir, "table3.tex")
writeLines(latex_lines, out_file)

cat("=== EXAMPLE 3.6 VERIFICATION SUMMARY ===\n")
cat(sprintf("Max |A_explicit - A_general|    : %.2e (machine precision)\n", max_diff_A))
cat(sprintf("Max |A * Sigma * A^T - R_tilde| : %.2e (machine precision)\n", max_diff_R))
cat(sprintf("Max MC correlation error        : %.4f\n", max_cor_err))
cat("LaTeX table saved silently to   :", out_file, "\n")
