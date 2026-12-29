library(conjointMVN)
library(here)

set.seed(123)

# 1. Simulation parameters from Example 3.2
N <- 1e6
k <- 4
c <- 4
n <- 12

Z <- r_new_kd1_base(N = N, k = k, c = c, n = n)

# 2. Compute marginal moments and sample correlation matrix
means   <- colMeans(Z)
vars    <- apply(Z, 2, var)
skew    <- apply(Z, 2, function(x) mean((x - mean(x))^3) / sd(x)^3)
kurt    <- apply(Z, 2, function(x) mean((x - mean(x))^4) / sd(x)^4 - 3)
cor_mat <- cor(Z)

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

col_headers <- paste(sprintf("$\\overline{\\overline{Z}}_%d$", 1:k), collapse = " & ")
rho_theo    <- c / n
kurt_theo   <- -6 / (5 * n) # Theoretical excess kurtosis of the Irwin-Hall sum

latex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  sprintf("\\caption{Theoretical and empirical moments alongside the sample correlation matrix $\\widehat{\\mathbf{\\Sigma}}$ of $\\overline{\\overline{\\mathbf{Z}}}$ for $k = %d$, $c = %d$ ($\\rho = %d/%d$), and $N = 10^6$ replications.}", k, c, c, n),
  "\\label{tab:mc_verification}",
  sprintf("\\begin{tabular}{lc%s}", paste(rep("c", k), collapse = "")),
  "\\toprule",
  paste0("\\textbf{Statistic} & \\textbf{Theoretical} & ", col_headers, " \\\\"),
  "\\midrule",
  make_moment_row("Mean ($\\mu_i$)", 0, means),
  make_moment_row("Variance ($\\sigma_i^2$)", 1, vars),
  make_moment_row("Skewness", 0, skew),
  make_moment_row("Excess Kurtosis", kurt_theo, kurt),
  "\\midrule",
  sprintf("\\multicolumn{%d}{l}{\\textit{Sample Correlation Matrix $\\widehat{\\mathbf{\\Sigma}}$ (Theoretical off-diagonal: $%.4f$)}} \\\\", k + 2, rho_theo),
  "\\midrule",
  sapply(1:k, function(i) make_cor_row(sprintf("$\\overline{\\overline{Z}}_%d$", i), cor_mat[i, ], is_first = (i == 1))),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

# 4. Write to C:/conjointMVN/inst/output/table1.tex and preview in console
out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "table1.tex")
writeLines(latex_lines, out_file)

cat("=== EXAMPLE 3.2 (TABLE 1) GENERATED ===\n")
cat("Saved to:", out_file, "\n\n")
cat(latex_lines, sep = "\n")
