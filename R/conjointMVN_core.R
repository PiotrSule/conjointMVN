#' @useDynLib conjointMVN, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

# Internal helper to validate correlation matrix and marginal parameters
.validate_mvn_args <- function(N, R_tilde, mu, sigma) {
  if (!is.numeric(N) || length(N) != 1 || N < 1) {
    stop("'N' must be a positive integer.")
  }
  if (!is.matrix(R_tilde) || nrow(R_tilde) != ncol(R_tilde) || nrow(R_tilde) < 2) {
    stop("'R_tilde' must be a square correlation matrix of dimension k >= 2.")
  }
  if (!isSymmetric(R_tilde, tol = 1e-10)) {
    stop("'R_tilde' must be symmetric.")
  }
  if (any(abs(diag(R_tilde) - 1) > 1e-10)) {
    stop("Diagonal entries of 'R_tilde' must equal 1.")
  }
  k <- nrow(R_tilde)
  if (!is.null(mu) && (length(mu) != k || !is.numeric(mu))) {
    stop("'mu' must be a numeric vector of length k.")
  }
  if (!is.null(sigma) && (length(sigma) != k || !is.numeric(sigma) || any(sigma <= 0))) {
    stop("'sigma' must be a positive numeric vector of length k.")
  }
}

#' Base Equicorrelated Random Vector Generator (\eqn{\mathrm{NEW}_k\mathrm{D}_1})
#'
#' Generates an \eqn{N \times k} matrix of standardized equicorrelated
#' pseudo-random vectors using shifted sums of uniform variates partitioned
#' into one common block of size \code{c} and \code{k} individual blocks of
#' size \code{n - c}.
#'
#' @param N Integer sample size (\eqn{N \ge 1}).
#' @param k Integer vector dimension (\eqn{k \ge 2}).
#' @param c Integer size of the common uniform block (\eqn{0 \le c \le n});
#'   defaults to \code{6} (yielding correlation \eqn{\rho = 0.5}).
#' @param n Integer total number of uniform summands per component;
#'   defaults to \code{12} (ensuring unit variance).
#'
#' @return An \eqn{N \times k} numeric matrix with approximate \eqn{N(0, 1)}
#'   marginals and pairwise correlation \eqn{\rho = c / n}.
#' @export
#'
#' @examples
#' set.seed(42)
#' Z <- r_new_kd1_base(1000, k = 4, c = 6)
#' round(cor(Z), 3)
r_new_kd1_base <- function(N, k, c = 6, n = 12) {
  if (k < 2 || c < 0 || c > n) {
    stop("Require k >= 2 and 0 <= c <= n.")
  }
  new_kd1_base_cpp(as.integer(N), as.integer(k), as.integer(c), as.integer(n))
}

#' Closed-Form Lower-Triangular Transition Matrix
#'
#' Computes the lower-triangular transition matrix
#' \eqn{\mathbf{A} = \tilde{\mathbf{L}}\mathbf{L}_{\mathbf{\Sigma}}^{-1}}
#' mapping the equicorrelated base vector (\eqn{\rho = c/n}) to an arbitrary
#' positive definite target correlation matrix \code{R_tilde}.
#'
#' @param R_tilde A \eqn{k \times k} positive definite target correlation matrix.
#' @param c Integer size of the common uniform block (\eqn{0 \le c < n});
#'   defaults to \code{6}.
#' @param n Integer total number of uniform summands per component;
#'   defaults to \code{12}.
#' @param rho Optional base correlation parameter; defaults to \code{c / n}.
#'
#' @return A \eqn{k \times k} lower-triangular numeric transition matrix.
#' @export
#'
#' @examples
#' R_tilde <- matrix(c(1, 0.5, 0.25, 0.5, 1, 0.5, 0.25, 0.5, 1), 3, 3)
#' build_triangular_A(R_tilde, c = 6)
build_triangular_A <- function(R_tilde, c = 6, n = 12, rho = c / n) {
  k <- nrow(R_tilde)
  if (rho < 0 || rho >= 1) {
    stop("Require 0 <= rho < 1 so that the base correlation matrix is invertible.")
  }
  L_Sigma_inv <- matrix(0, nrow = k, ncol = k)

  for (i in seq_len(k)) {
    denom <- (1 - rho) * (1 + (i - 1) * rho)
    L_Sigma_inv[i, i] <- sqrt((1 + (i - 2) * rho) / denom)
    if (i > 1) {
      L_Sigma_inv[i, 1:(i - 1)] <- -rho / sqrt(denom * (1 + (i - 2) * rho))
    }
  }
  A <- t(chol(R_tilde)) %*% L_Sigma_inv
  A[upper.tri(A)] <- 0
  A
}

#' Uniform-Based Multivariate Normal Generator (\eqn{\mathrm{NEW}_k\mathrm{D}_1})
#'
#' Generates \eqn{N} independent realizations of a \eqn{k}-dimensional normal
#' random vector via the uniform-based conjoint summands method. Automatically
#' dispatches to an \eqn{\mathcal{O}(Nk)} scalar C++ kernel when \code{R_tilde}
#' is equicorrelated, or to a lower-triangular C++ kernel otherwise.
#'
#' @param N Integer sample size (\eqn{N \ge 1}).
#' @param R_tilde A \eqn{k \times k} positive definite target correlation matrix.
#' @param mu Optional numeric vector of target means of length \code{k}
#'   (defaults to zeros).
#' @param sigma Optional numeric vector of positive target standard deviations
#'   of length \code{k} (defaults to ones).
#' @param c Integer size of the common uniform block (\eqn{0 \le c < n});
#'   defaults to \code{6}.
#' @param n Integer total number of uniform summands per component;
#'   defaults to \code{12}.
#'
#' @return An \eqn{N \times k} numeric matrix of simulated realizations.
#' @export
#'
#' @examples
#' set.seed(42)
#' R_tilde <- matrix(c(1, 0.6, -0.3, 0.6, 1, 0.2, -0.3, 0.2, 1), 3, 3)
#' W <- r_new_kd1(1000, R_tilde = R_tilde, mu = c(10, 20, 30), sigma = c(1, 2, 3))
#' round(cor(W), 3)
r_new_kd1 <- function(N, R_tilde, mu = NULL, sigma = NULL, c = 6, n = 12) {
  .validate_mvn_args(N, R_tilde, mu, sigma)
  k <- nrow(R_tilde)
  if (is.null(mu))    mu    <- rep(0, k)
  if (is.null(sigma)) sigma <- rep(1, k)

  off_diag <- R_tilde[row(R_tilde) != col(R_tilde)]
  if (length(off_diag) > 0 && max(abs(off_diag - off_diag[1])) < 1e-12) {
    if (off_diag[1] <= -1 / (k - 1) || off_diag[1] >= 1) {
      stop("Equicorrelation matrix is not positive definite.")
    }
    return(new_kd1_equi_cpp(as.integer(N), as.integer(k), off_diag[1],
                            as.numeric(mu), as.numeric(sigma),
                            as.integer(c), as.integer(n)))
  }
  A <- build_triangular_A(R_tilde, c = c, n = n)
  new_kd1_tri_cpp(as.integer(N), A, as.numeric(mu), as.numeric(sigma),
                  as.integer(c), as.integer(n))
}

#' Equicorrelated Normal-Based Generator (\eqn{\mathrm{NEW}_k\mathrm{D}_2})
#'
#' Generates \eqn{N} realizations of a \eqn{k}-dimensional equicorrelated normal
#' vector with non-negative correlation \code{rho} in linear \eqn{\mathcal{O}(Nk)}
#' time using \eqn{k + 1} standard normal variates per vector.
#'
#' @param N Integer sample size (\eqn{N \ge 1}).
#' @param k Integer vector dimension (\eqn{k \ge 2}).
#' @param rho Numeric equicorrelation parameter in \eqn{[0, 1)}; defaults to \code{0.5}.
#' @param mu Optional numeric vector of target means of length \code{k}.
#' @param sigma Optional numeric vector of positive target standard deviations.
#'
#' @return An \eqn{N \times k} numeric matrix of simulated realizations.
#' @export
#'
#' @examples
#' set.seed(42)
#' W <- r_new_kd2_equi(1000, k = 4, rho = 0.6)
#' round(cor(W), 3)
r_new_kd2_equi <- function(N, k, rho = 0.5, mu = NULL, sigma = NULL) {
  if (k < 2 || rho < 0 || rho >= 1) {
    stop("Require k >= 2 and 0 <= rho < 1.")
  }
  if (is.null(mu))    mu    <- rep(0, k)
  if (is.null(sigma)) sigma <- rep(1, k)
  new_kd2_equi_cpp(as.integer(N), as.integer(k), as.numeric(rho),
                   as.numeric(mu), as.numeric(sigma))
}

#' Normal-Based Multivariate Normal Generator (\eqn{\mathrm{NEW}_k\mathrm{D}_2})
#'
#' Generates \eqn{N} exact realizations of a \eqn{k}-dimensional normal random
#' vector via the normal-based conjoint summands method. Automatically dispatches
#' to the \eqn{(k+1)}-factor equicorrelated kernel, the decomposition-free direct
#' conjoint kernel (for non-negative diagonally dominant \code{R_tilde}), or the
#' general lower-triangular C++ kernel.
#'
#' @param N Integer sample size (\eqn{N \ge 1}).
#' @param R_tilde A \eqn{k \times k} positive definite target correlation matrix.
#' @param mu Optional numeric vector of target means of length \code{k}.
#' @param sigma Optional numeric vector of positive target standard deviations.
#' @param rho_base Base equicorrelation in \eqn{[0, 1)} used when falling back
#'   to the lower-triangular regime; defaults to \code{0.5}.
#'
#' @return An \eqn{N \times k} numeric matrix of simulated realizations.
#' @export
#'
#' @examples
#' set.seed(42)
#' R_tilde <- matrix(c(1, 0.36, 0.25, 0.36, 1, 0.16, 0.25, 0.16, 1), 3, 3)
#' W <- r_new_kd2(1000, R_tilde = R_tilde)
#' round(cor(W), 3)
r_new_kd2 <- function(N, R_tilde, mu = NULL, sigma = NULL, rho_base = 0.5) {
  .validate_mvn_args(N, R_tilde, mu, sigma)
  k <- nrow(R_tilde)
  if (is.null(mu))    mu    <- rep(0, k)
  if (is.null(sigma)) sigma <- rep(1, k)

  off_mat <- R_tilde
  diag(off_mat) <- 0
  off_vec <- R_tilde[row(R_tilde) != col(R_tilde)]

  # Regime 1: Non-negative equicorrelated target matrix
  if (length(off_vec) > 0 && off_vec[1] >= 0 &&
      max(abs(off_vec - off_vec[1])) < 1e-12) {
    return(new_kd2_equi_cpp(as.integer(N), as.integer(k), off_vec[1],
                            as.numeric(mu), as.numeric(sigma)))
  }
  # Regime 2: Non-negative diagonally dominant matrix (decomposition-free)
  if (all(off_mat >= 0) && all(rowSums(off_mat) <= 1 + 1e-12)) {
    return(new_kd2_conjoint_cpp(as.integer(N), R_tilde,
                                as.numeric(mu), as.numeric(sigma)))
  }
  # Regime 3: General positive definite matrix via lower-triangular transition
  A <- build_triangular_A(R_tilde, rho = rho_base)
  new_kd2_tri_cpp(as.integer(N), A, as.numeric(mu), as.numeric(sigma),
                  rho_base = rho_base)
}
