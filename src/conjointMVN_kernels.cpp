#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>
using namespace Rcpp;

inline double sum_unif(int count) {
  if (count == 6) {
    return R::unif_rand() + R::unif_rand() + R::unif_rand() +
      R::unif_rand() + R::unif_rand() + R::unif_rand();
  }
  double s = 0.0;
  for (int m = 0; m < count; ++m) s += R::unif_rand();
  return s;
}

// [[Rcpp::export]]
NumericMatrix new_kd1_base_cpp(int N, int k, int c = 6, int n = 12) {
  RNGScope scope;
  NumericMatrix Z(N, k);
  double* z_ptr = Z.begin();
  const double shift = 0.5 * static_cast<double>(n);
  const int indiv_len = n - c;

  for (int row = 0; row < N; ++row) {
    const double base_val = sum_unif(c) - shift;
    for (int col = 0; col < k; ++col) {
      z_ptr[row + static_cast<size_t>(col) * N] = base_val + sum_unif(indiv_len);
    }
  }
  return Z;
}

// [[Rcpp::export]]
NumericMatrix new_kd1_tri_cpp(int N, NumericMatrix A, NumericVector mu,
                              NumericVector sigma, int c = 6, int n = 12) {
  RNGScope scope;
  const int k = A.nrow();
  NumericMatrix W(N, k);
  double* w_ptr = W.begin();
  const double* mu_ptr = mu.begin();
  const double* sig_ptr = sigma.begin();

  std::vector<double> A_flat;
  A_flat.reserve(k * (k + 1) / 2);
  for (int i = 0; i < k; ++i) {
    const double s_i = sig_ptr[i];
    for (int j = 0; j <= i; ++j) {
      A_flat.push_back(s_i * A(i, j));
    }
  }

  std::vector<double> z_base(k);
  const double shift = 0.5 * static_cast<double>(n);
  const int indiv_len = n - c;

  for (int row = 0; row < N; ++row) {
    const double base_val = sum_unif(c) - shift;
    for (int j = 0; j < k; ++j) {
      z_base[j] = base_val + sum_unif(indiv_len);
    }

    const double* a_row = A_flat.data();
    for (int i = 0; i < k; ++i) {
      double acc = 0.0;
      for (int j = 0; j <= i; ++j) {
        acc += a_row[j] * z_base[j];
      }
      a_row += (i + 1);
      w_ptr[row + static_cast<size_t>(i) * N] = mu_ptr[i] + acc;
    }
  }
  return W;
}

// [[Rcpp::export]]
NumericMatrix new_kd1_equi_cpp(int N, int k, double rho_tilde,
                               NumericVector mu, NumericVector sigma,
                               int c = 6, int n = 12) {
  RNGScope scope;
  NumericMatrix W(N, k);
  double* w_ptr = W.begin();
  const double* mu_ptr = mu.begin();
  const double* sig_ptr = sigma.begin();

  std::vector<double> z_base(k);
  const double rho = static_cast<double>(c) / static_cast<double>(n);
  const double alpha = std::sqrt((1.0 - rho_tilde) / (1.0 - rho));
  const double beta  = std::sqrt((1.0 + (k - 1) * rho_tilde) /
                                 (1.0 + (k - 1) * rho)) - alpha;
  const double shift = 0.5 * static_cast<double>(n);
  const int indiv_len = n - c;
  const double inv_k = 1.0 / static_cast<double>(k);

  for (int row = 0; row < N; ++row) {
    const double base_val = sum_unif(c) - shift;
    double z_sum = 0.0;

    for (int i = 0; i < k; ++i) {
      const double zi = base_val + sum_unif(indiv_len);
      z_base[i] = zi;
      z_sum += zi;
    }
    const double beta_zbar = beta * (z_sum * inv_k);

    for (int i = 0; i < k; ++i) {
      const double z_tilde = alpha * z_base[i] + beta_zbar;
      w_ptr[row + static_cast<size_t>(i) * N] = mu_ptr[i] + sig_ptr[i] * z_tilde;
    }
  }
  return W;
}

// [[Rcpp::export]]
NumericMatrix new_kd2_conjoint_cpp(int N, NumericMatrix R_tilde,
                                   NumericVector mu, NumericVector sigma) {
  RNGScope scope;
  const int k = R_tilde.nrow();
  NumericMatrix W(N, k);
  double* w_ptr = W.begin();
  const double* mu_ptr = mu.begin();
  const double* sig_ptr = sigma.begin();

  std::vector<double> diag_w(k);
  struct PairWeight {
    int i;
    int j;
    double wi;
    double wj;
  };
  std::vector<PairWeight> pairs;
  pairs.reserve(k * (k - 1) / 2);

  for (int i = 0; i < k; ++i) {
    double r_sum = 0.0;
    for (int j = 0; j < k; ++j) {
      if (i != j) {
        const double r_ij = R_tilde(i, j);
        r_sum += r_ij;
        if (j > i && r_ij > 0.0) {
          const double sq = std::sqrt(r_ij);
          pairs.push_back({i, j, sig_ptr[i] * sq, sig_ptr[j] * sq});
        }
      }
    }
    diag_w[i] = sig_ptr[i] * std::sqrt(std::max(0.0, 1.0 - r_sum));
  }

  std::vector<double> w_row(k);
  for (int row = 0; row < N; ++row) {
    for (int i = 0; i < k; ++i) {
      w_row[i] = mu_ptr[i] + R::norm_rand() * diag_w[i];
    }
    for (const auto& p : pairs) {
      const double x = R::norm_rand();
      w_row[p.i] += x * p.wi;
      w_row[p.j] += x * p.wj;
    }
    for (int i = 0; i < k; ++i) {
      w_ptr[row + static_cast<size_t>(i) * N] = w_row[i];
    }
  }
  return W;
}

// [[Rcpp::export]]
NumericMatrix new_kd2_equi_cpp(int N, int k, double rho,
                               NumericVector mu, NumericVector sigma) {
  RNGScope scope;
  NumericMatrix W(N, k);
  double* w_ptr = W.begin();
  const double* mu_ptr = mu.begin();
  const double* sig_ptr = sigma.begin();

  const double s_common = std::sqrt(rho);
  const double s_indiv  = std::sqrt(1.0 - rho);

  for (int row = 0; row < N; ++row) {
    const double common = R::norm_rand() * s_common;
    for (int i = 0; i < k; ++i) {
      const double z_i = common + R::norm_rand() * s_indiv;
      w_ptr[row + static_cast<size_t>(i) * N] = mu_ptr[i] + sig_ptr[i] * z_i;
    }
  }
  return W;
}

// [[Rcpp::export]]
NumericMatrix new_kd2_tri_cpp(int N, NumericMatrix A, NumericVector mu,
                              NumericVector sigma, double rho_base = 0.5) {
  RNGScope scope;
  const int k = A.nrow();
  NumericMatrix W(N, k);
  double* w_ptr = W.begin();
  const double* mu_ptr = mu.begin();
  const double* sig_ptr = sigma.begin();

  std::vector<double> A_flat;
  A_flat.reserve(k * (k + 1) / 2);
  for (int i = 0; i < k; ++i) {
    const double s_i = sig_ptr[i];
    for (int j = 0; j <= i; ++j) {
      A_flat.push_back(s_i * A(i, j));
    }
  }

  std::vector<double> z_base(k);
  const double s_common = std::sqrt(rho_base);
  const double s_indiv  = std::sqrt(1.0 - rho_base);

  for (int row = 0; row < N; ++row) {
    const double common = R::norm_rand() * s_common;
    for (int j = 0; j < k; ++j) {
      z_base[j] = common + R::norm_rand() * s_indiv;
    }

    const double* a_row = A_flat.data();
    for (int i = 0; i < k; ++i) {
      double acc = 0.0;
      for (int j = 0; j <= i; ++j) {
        acc += a_row[j] * z_base[j];
      }
      a_row += (i + 1);
      w_ptr[row + static_cast<size_t>(i) * N] = mu_ptr[i] + acc;
    }
  }
  return W;
}
