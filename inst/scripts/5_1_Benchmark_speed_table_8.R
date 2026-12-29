library(conjointMVN)
library(MASS)
library(mvtnorm)
library(here)

set.seed(2026)

ar1_cor <- function(k, rho) {
  outer(1:k, 1:k, function(i, j) rho^abs(i - j))
}

time_method <- function(expr_fn, n_reps = 15) {
  invisible(expr_fn()) # warm-up
  times <- numeric(n_reps)
  for (r in seq_len(n_reps)) {
    gc(verbose = FALSE, full = FALSE)
    t0 <- proc.time()["elapsed"]
    res <- expr_fn()
    times[r] <- (proc.time()["elapsed"] - t0) * 1000
    rm(res)
  }
  median(times)
}

cat("Running speed benchmark for k = 3, 10, 25, 50, 100 (Table 8)...\n")

N_speed <- 1e6
n_reps  <- 15

configs <- list(
  list(scen = "A (Equi)", k = 3,   N = N_speed, R = matrix(0.5, 3, 3) + 0.5 * diag(3)),
  list(scen = "A (Equi)", k = 10,  N = N_speed, R = matrix(0.5, 10, 10) + 0.5 * diag(10)),
  list(scen = "A (Equi)", k = 25,  N = N_speed, R = matrix(0.5, 25, 25) + 0.5 * diag(25)),
  list(scen = "A (Equi)", k = 50,  N = N_speed, R = matrix(0.5, 50, 50) + 0.5 * diag(50)),
  list(scen = "A (Equi)", k = 100, N = N_speed, R = matrix(0.5, 100, 100) + 0.5 * diag(100)),
  list(scen = "B (Het.)",  k = 3,   N = N_speed, R = ar1_cor(3, 0.4)),
  list(scen = "B (Het.)",  k = 10,  N = N_speed, R = ar1_cor(10, 0.3)),
  list(scen = "B (Het.)",  k = 25,  N = N_speed, R = ar1_cor(25, 0.3)),
  list(scen = "B (Het.)",  k = 50,  N = N_speed, R = ar1_cor(50, 0.7)),
  list(scen = "B (Het.)",  k = 100, N = N_speed, R = ar1_cor(100, 0.7))
)

bench_rows <- character(length(configs))

for (idx in seq_along(configs)) {
  cfg <- configs[[idx]]
  k <- cfg$k; N <- cfg$N; R <- cfg$R
  mu <- rep(0, k)

  cat(sprintf("  [%d/%d] %s | k = %d, N = %g ... ", idx, length(configs), cfg$scen, k, N))
  flush.console()

  m_mass <- time_method(function() MASS::mvrnorm(N, mu = mu, Sigma = R), n_reps)
  m_mvtn <- time_method(function() mvtnorm::rmvnorm(N, mean = mu, sigma = R, method = "chol"), n_reps)
  m_kd1  <- time_method(function() r_new_kd1(N, R_tilde = R, mu = mu, c = 6), n_reps)
  m_kd2  <- time_method(function() r_new_kd2(N, R_tilde = R, mu = mu), n_reps)

  cat(sprintf("MASS: %.1f ms | mvtnorm: %.1f ms | NEW_kD1: %.1f ms | NEW_kD2: %.1f ms\n",
              m_mass, m_mvtn, m_kd1, m_kd2))

  bench_rows[idx] <- sprintf("%s & $%d$ & $%.1f$ & $%.1f$ & $%.1f$ & $%.1f$ \\\\",
                             cfg$scen, k, m_mass, m_mvtn, m_kd1, m_kd2)
}

table8_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\footnotesize",
  "\\setlength{\\tabcolsep}{4.5pt}",
  "\\caption{Median wall-clock execution time (in ms, over $15$ runs) for generating $N = 10^6$ realizations of a $k$-dimensional normal vector using \\texttt{C++} (\\texttt{Rcpp}) kernels.}",
  "\\label{tab:speed_benchmark}",
  "\\begin{tabular}{lccccc}",
  "\\toprule",
  "\\textbf{Scenario} & $k$ & \\texttt{MASS::mvrnorm} & \\texttt{mvtnorm} (chol) & $\\text{NEW}_k\\text{D}_1$ & $\\text{NEW}_k\\text{D}_2$ \\\\",
  "\\midrule",
  bench_rows[1:5],
  "\\midrule",
  bench_rows[6:10],
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "table8.tex")
writeLines(table8_lines, out_file)

cat("\n=== TABLE 8 BENCHMARK SUMMARY ===\n")
cat("LaTeX table saved silently to:", out_file, "\n")
