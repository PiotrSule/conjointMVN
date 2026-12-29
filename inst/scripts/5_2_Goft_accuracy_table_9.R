library(conjointMVN)
library(here)

set.seed(2026)

ar1_cor <- function(k, rho) {
  outer(1:k, 1:k, function(i, j) rho^abs(i - j))
}

cat("Running GoFT accuracy study (Table 9)...\n")

goft_pvals <- function(X) {
  n <- nrow(X); p <- ncol(X)
  Xc <- sweep(X, 2L, colMeans(X), check.margin = FALSE)
  S_inv <- solve(crossprod(Xc) / n)
  D <- Xc %*% S_inv %*% t(Xc)
  d_ii <- diag(D)

  # 1. Mardia skewness & kurtosis
  b1p <- sum(D * D * D) / (n * n)
  b2p <- sum(d_ii * d_ii) / n

  stat_skew <- n * b1p / 6
  df_skew   <- p * (p + 1) * (p + 2) / 6
  p_skew    <- pchisq(stat_skew, df = df_skew, lower.tail = FALSE)

  stat_kurt <- (b2p - p * (p + 2)) / sqrt(8 * p * (p + 2) / n)
  p_kurt    <- 2 * pnorm(abs(stat_kurt), lower.tail = FALSE)

  # 2. Henze-Zirkler
  D_sq <- matrix(d_ii, n, n) + rep(d_ii, each = n) - 2 * D
  beta <- (1 / sqrt(2)) * ((2 * p + 1) / 4)^(1 / (p + 4)) * (n^(1 / (p + 4)))
  b2   <- beta * beta

  term1 <- sum(exp(-0.5 * b2 * D_sq)) / (n * n)
  term2 <- 2 * ((1 + b2)^(-p / 2)) * mean(exp(-0.5 * (b2 / (1 + b2)) * d_ii))
  term3 <- (1 + 2 * b2)^(-p / 2)
  HZ    <- n * (term1 - term2 + term3)

  a <- 1 + 2 * b2
  wb <- (1 + b2) * (1 + 3 * b2)
  mu_hz <- 1 - (a^(-p / 2)) * (1 + p * b2 / a + p * (p + 2) * (b2^2) / (2 * a^2))
  si2_hz <- 2 * (1 + 4 * b2)^(-p / 2) +
    2 * (a^(-p)) * (1 + 2 * p * (b2^2) / (a^2) + 3 * p * (p + 2) * (b2^4) / (4 * a^4)) -
    4 * (wb^(-p / 2)) * (1 + 3 * p * (b2^2) / (2 * wb) + p * (p + 2) * (b2^4) / (2 * wb^2))

  pmu <- log(sqrt(mu_hz^4 / (si2_hz + mu_hz^2)))
  psi <- sqrt(log((si2_hz + mu_hz^2) / (mu_hz^2)))
  p_hz <- plnorm(HZ, meanlog = pmu, sdlog = psi, lower.tail = FALSE)

  c(p_hz = p_hz, p_skew = p_skew, p_kurt = p_kurt)
}

M_trials <- 500
goft_configs <- list(
  list(scen = "A (Equi)", k = 3, N = 500,  R = matrix(0.5, 3, 3) + 0.5 * diag(3)),
  list(scen = "A (Equi)", k = 3, N = 2000, R = matrix(0.5, 3, 3) + 0.5 * diag(3)),
  list(scen = "B (Het.)",  k = 4, N = 500,  R = ar1_cor(4, 0.4)),
  list(scen = "B (Het.)",  k = 4, N = 2000, R = ar1_cor(4, 0.4))
)

goft_rows <- character(length(goft_configs) * 2)
row_idx <- 1
t_start <- proc.time()["elapsed"]

for (c_idx in seq_along(goft_configs)) {
  cfg <- goft_configs[[c_idx]]
  k <- cfg$k; N <- cfg$N; R <- cfg$R

  for (meth in c("NEW_kD_1", "NEW_kD_2")) {
    cat(sprintf("[%d/%d] %s | k = %d, N = %d | %s: ",
                c_idx, length(goft_configs), cfg$scen, k, N, meth))
    flush.console()

    rej_hz <- 0; rej_sk <- 0; rej_ku <- 0; max_err <- numeric(M_trials)

    for (m in 1:M_trials) {
      X <- if (meth == "NEW_kD_1") r_new_kd1(N, R_tilde = R, c = 6) else r_new_kd2(N, R_tilde = R)
      pv <- goft_pvals(X)
      if (pv["p_hz"]   < 0.05) rej_hz <- rej_hz + 1
      if (pv["p_skew"] < 0.05) rej_sk <- rej_sk + 1
      if (pv["p_kurt"] < 0.05) rej_ku <- rej_ku + 1
      max_err[m] <- max(abs(cor(X) - R))

      if (m %% 50 == 0) {
        cat(sprintf("%d%% ", round(100 * m / M_trials)))
        flush.console()
      }
    }
    cat(sprintf("(elapsed: %.1fs)\n", proc.time()["elapsed"] - t_start))

    m_label <- ifelse(meth == "NEW_kD_1", "$\\text{NEW}_k\\text{D}_1$", "$\\text{NEW}_k\\text{D}_2$")
    goft_rows[row_idx] <- sprintf("%s & $%d$ & $%d$ & %s & $%.3f$ & $%.3f$ & $%.3f$ & $%.4f$ \\\\",
                                  cfg$scen, k, N, m_label,
                                  rej_hz / M_trials, rej_sk / M_trials, rej_ku / M_trials, mean(max_err))
    row_idx <- row_idx + 1
  }
}

table9_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\footnotesize",
  "\\setlength{\\tabcolsep}{3.5pt}",
  "\\caption{Empirical rejection rates at $\\alpha = 0.05$ for Henze--Zirkler ($\\text{HZ}$), Mardia skewness ($b_{1,k}$), and Mardia kurtosis ($b_{2,k}$) tests alongside mean maximum correlation error $\\Delta_{\\mathbf{R}}$ ($M = 500$ trials).}",
  "\\label{tab:goft_accuracy}",
  "\\begin{tabular}{lcclcccc}",
  "\\toprule",
  "\\textbf{Scen.} & $k$ & $N$ & \\textbf{Method} & $\\text{HZ}$ & $b_{1,k}$ & $b_{2,k}$ & $\\Delta_{\\mathbf{R}}$ \\\\",
  "\\midrule",
  goft_rows[1:4],
  "\\midrule",
  goft_rows[5:8],
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)

out_dir <- here("inst", "output")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

out_file <- file.path(out_dir, "table9.tex")
writeLines(table9_lines, out_file)

cat("\n=== TABLE 9 GOFT SUMMARY ===\n")
cat("LaTeX table saved silently to:", out_file, "\n")
