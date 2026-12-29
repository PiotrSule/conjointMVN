# conjointMVN

An R package implementing the generalized conjoint summands methodology for generating k-dimensional normal pseudo-random vectors (\(\mathrm{NEW}_k\mathrm{D}_1\) and \(\mathrm{NEW}_k\mathrm{D}_2\)):

- Uniform-based equicorrelated base generator (`r_new_kd1_base`) and general lower-triangular multivariate normal generator (`r_new_kd1`) with automatic \(\mathcal{O}(Nk)\) equicorrelated dispatch.
- Closed-form lower-triangular transition matrix builder (`build_triangular_A`).
- Normal-based conjoint summands generator (`r_new_kd2`) with automatic dispatch across (k+1)-factor equicorrelated (`r_new_kd2_equi`), decomposition-free direct conjoint, and general lower-triangular C++ (`Rcpp`) kernels.
- Full standalone replication scripts (`inst/scripts/`) and pre-generated outputs (`inst/output/`) covering step-by-step numerical examples, portfolio VaR/ES risk estimation (`.txt`), and LaTeX simulation tables (`.tex`).

## Package Structure

```text
conjointMVN/
├── DESCRIPTION, NAMESPACE, LICENSE, README.md
├── R/
│   ├── conjointMVN_core.R
│   └── RcppExports.R
├── src/
│   ├── conjointMVN_kernels.cpp
│   └── RcppExports.cpp
├── man/
│   └── build_triangular_A.Rd, r_new_kd1.Rd, r_new_kd1_base.Rd,
│       r_new_kd2.Rd, r_new_kd2_equi.Rd
└── inst/
    ├── scripts/
    │   ├── 3_1_Example_3_1.R, 3_1_Example_3_2.R
    │   ├── 3_2_Example_3_3.R, 3_2_Example_3_4.R
    │   ├── 3_3_Example_3_5.R, 3_3_Example_3_6.R,
    │   │   3_3_Example_3_7.R, 3_3_Example_3_8.R
    │   └── 5_1_Benchmark_speed_table_8.R,
    │       5_2_Goft_accuracy_table_9.R, 5_3_Portfolio_VaR_example.R
    └── output/
        ├── example_3_1.txt, example_3_3.txt,
        │   example_3_5.txt, example_3_7.txt, example_5_3.txt
        └── table1.tex, table2.tex, table3.tex,
            table4.tex, table8.tex, table9.tex
```

## Installation

```r
# install.packages("devtools")
devtools::install_github("PiotrSule/conjointMVN")
```

## Quick Example

```r
library(conjointMVN)
set.seed(42)

R_tilde <- matrix(c(
  1.00, 0.40, 0.25,
  0.40, 1.00, 0.30,
  0.25, 0.30, 1.00
), nrow = 3, byrow = TRUE)

W1 <- r_new_kd1(10000, R_tilde = R_tilde, mu = c(5, 10, 15), sigma = c(2, 1, 4))
W2 <- r_new_kd2(10000, R_tilde = R_tilde, mu = c(5, 10, 15), sigma = c(2, 1, 4))

round(cor(W1), 3)
round(cor(W2), 3)
```

## Citation

If you use `conjointMVN` in your research, please cite:

- Sulewski, P. (2026). *Generalized Conjoint Summands Methods for Generating $k$-Dimensional Normal Pseudo-Random Numbers*. (Manuscript submitted to *Statistics and Computing*).
- Sulewski, P. (2022). Two methods of conjoint summands of generating bivariate and trivariate normal pseudo-random numbers. *Journal of Statistical Computation and Simulation*, 92(8), 1714–1739. https://doi.org
