library(conjointMVN)
library(here)

set.seed(123)

# 1. Simulation parameters from Example 3.4
N <- 1e6
k <- 4

R_tilde <- matrix(c(
  1.00, 0.40, 0.25, 0.15,
  0.40, 1.00, 0.30, 0.20,
  0.25, 0.30, 1.00, 0.35,
  0.15, 0.20, 0.35, 1.00
), nrow = k, byrow = TRUE)

# Automatically dispatches to Regime 2 (new_kd2_conjoint_cpp)
Z_tilde <- r_new_kd2(N = N, R_tilde = R_tilde)

# 2. Compute marginal moments and sample correlation matrix
means   <- colMeans(Z_tilde)
vars    <- apply(Z_tilde, 2, var)
skew    <- apply(Z_tilde, 2, function(x) mean((x - mean(x))^3) / sd(x)^3)
kurt    <- apply(Z_tilde, 2, function(x) mean((x - mean(x))^4) / sd(x)^4 - 3)
cor_mat <- cor(Z_tilde)

# 3. Format LaTeX table code
fmt <- function(x) {
  x <- round(x, 4) + 0
  sprintf("$%.4f$", x)
}

make_moment_row <- function(label, theo_val, emp_values) {
  paste0(label, " & ", fmt(theo_val), " & ", paste(fmt(emp_values), collapse = " & "), " \\\\")
}

make_cor_row <- function(label, emp_values, is_first = FALSE) {
  prefix <- if (is_first) "\\rule{0pt}{3ex}" else ""
  paste0(prefix, label, " &  & ", paste(fmt(emp_values), collapse = " & "), " \\\\")
}

col_headers <- paste(sprintf("$\\tilde{Z}_%d$", 1:k), collapse = " & ")

latex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  sprintf("\\caption{Theoretical and empirical moments alongside the sample correlation matrix $\\widehat{\\mathbf{R}}$ of $\\tilde{\\mathbf{Z}}$ generated via $\\text{NEW}_%d\\text{D}_2$ ($k = %d$, $N = 10^6$ replications).}", k, k),
  "\\label{tab:mc_verification_newkd2}",
  sprintf("\\begin{tabular}{lc%s}", paste(rep("c", k), collapse = "")),
  "\\toprule",
  paste0("\\textbf{Statistic} & \\textbf{Theoretical} & ", col_headers, " \\\\"),
  "\\midrule",
  make_moment_row("Mean ($\\mu_i$)", 0, means),
  make_moment_row("Variance ($\\sigma_i^2$)", 1, vars),
  make_moment_row("Skewness", 0, skew),
  make_moment_row("Excess Kurtosis", 0, kurt),
  "\\midrule",
  sprintf("\\multicolumn{%d}{l}{\\textit{Sample Correlation Matrix $\\widehat{\\mathbf{R}}$}} \\\\", k + 2),
  "\\midrule",
  sapply(1:k, function(i) make_cor_row(sprintf("$\\tilde{Z}_%d$", i), cor_mat[i, ], is_first = (i == 1))),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

# 4. Write to C:/conjointMVN/inst/output/table2.tex and preview in console
out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "table2.tex")
writeLines(latex_lines, out_file)

cat("=== EXAMPLE 3.4 (TABLE 2) GENERATED ===\n")
cat("Saved to:", out_file, "\n\n")
cat(latex_lines, sep = "\n")
