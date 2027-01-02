// Normal approximations to the law of shared effects given their likelihood
#include <R.h>
#include <Rinternals.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {

// Lower Cholesky factor in the lower triangle of a column-major matrix
bool factorize(std::vector<double>& a, const int r) {
  for (int j = 0; j < r; ++j) {
    double* cj = a.data() + static_cast<size_t>(j) * r;
    for (int l = 0; l < j; ++l) {
      const double* cl = a.data() + static_cast<size_t>(l) * r;
      const double f = cl[j];
      if (f != 0.) for (int i = j; i < r; ++i) cj[i] -= f * cl[i];
    }
    if (!(cj[j] > 1e-8) || !std::isfinite(cj[j])) return false;
    const double d = 1. / std::sqrt(cj[j]);
    for (int i = j; i < r; ++i) cj[i] *= d;
  }
  return true;
}

void forward(const std::vector<double>& a, double* x, const int r) {
  for (int j = 0; j < r; ++j) {
    const double* cj = a.data() + static_cast<size_t>(j) * r;
    const double f = x[j] /= cj[j];
    if (f != 0.) for (int i = j + 1; i < r; ++i) x[i] -= f * cj[i];
  }
}

void add_square(std::vector<double>& a, const double* x, const double w, const int r) {
  for (int j = 0; j < r; ++j) {
    const double f = w * x[j];
    double* cj = a.data() + static_cast<size_t>(j) * r;
    if (f != 0.) for (int i = j; i < r; ++i) cj[i] += f * x[i];
  }
}

}  // namespace

// See `bt_effect_law()` in R for the model and derivation. `rows` and `residual` are the standardized normal rows with powers
// `weights`, and `sites` the loadings of the rows with site precision `lambda` and linear term `nu`, all with draws first.
// `summary` asks for the normal law as r standardized rows, otherwise for the moments of the sites.
extern "C" SEXP bt_effect_law(SEXP rows, SEXP residual, SEXP weights, SEXP sites, SEXP lambda, SEXP nu, SEXP summary) {
  const int n = Rf_nrows(lambda), k = Rf_ncols(residual), q = Rf_ncols(lambda);
  const int r = q && n ? static_cast<int>(XLENGTH(sites) / (static_cast<R_xlen_t>(n) * q)) : 0;
  if (!Rf_isReal(rows) || !Rf_isReal(residual) || !Rf_isReal(weights) || !Rf_isReal(sites) || !Rf_isReal(lambda) || !Rf_isReal(nu) || !r ||
      XLENGTH(rows) != static_cast<R_xlen_t>(n) * k * r || Rf_length(weights) != k || Rf_nrows(residual) != n || Rf_nrows(nu) != n || Rf_ncols(nu) != q ||
      XLENGTH(sites) != static_cast<R_xlen_t>(n) * q * r || !Rf_isLogical(summary) || Rf_length(summary) != 1) {
    Rf_error("Invalid effect law input.");
  }
  const bool final = LOGICAL(summary)[0];
  const R_xlen_t N = n;
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, Rf_allocMatrix(REALSXP, n, final ? r : q));
  SET_VECTOR_ELT(out, 1, final ? Rf_alloc3DArray(REALSXP, n, r, r) : Rf_allocMatrix(REALSXP, n, q));
  SET_VECTOR_ELT(out, 2, Rf_allocVector(REALSXP, n));
  double *first = REAL(VECTOR_ELT(out, 0)), *second = REAL(VECTOR_ELT(out, 1)), *used = REAL(VECTOR_ELT(out, 2));
  {
    std::vector<double> base(static_cast<size_t>(r) * r), a, x(r), b0(r), b(r), M(static_cast<size_t>(q) * r);
    for (int i = 0; i < n; ++i) {
      std::fill(base.begin(), base.end(), 0.);
      std::fill(b0.begin(), b0.end(), 0.);
      for (int j = 0; j < k; ++j) {
        const double w = REAL(weights)[j];
        if (w == 0.) continue;
        for (int l = 0; l < r; ++l) x[l] = REAL(rows)[i + N * (j + static_cast<R_xlen_t>(k) * l)];
        const double f = w * REAL(residual)[i + N * j];
        for (int l = 0; l < r; ++l) b0[l] += f * x[l];
        add_square(base, x.data(), w, r);
      }
      for (int j = 0; j < q; ++j) for (int l = 0; l < r; ++l) M[static_cast<size_t>(j) * r + l] = REAL(sites)[i + N * (j + static_cast<R_xlen_t>(q) * l)];
      // Shrink the sites until the precision is positive definite.
      double scale = 1.;
      std::vector<double> total;
      for (;;) {
        a = base;
        b = b0;
        if (scale > 0.) for (int j = 0; j < q; ++j) {
          const double* m = M.data() + static_cast<size_t>(j) * r;
          add_square(a, m, scale * REAL(lambda)[i + N * j], r);
          const double f = scale * REAL(nu)[i + N * j];
          for (int l = 0; l < r; ++l) b[l] += f * m[l];
        }
        if (final) total = a;
        for (int l = 0; l < r; ++l) a[static_cast<size_t>(l) * r + l] += 1.;
        if (factorize(a, r) || scale == 0.) break;
        scale = scale > .2 ? scale / 2. : 0.;
      }
      used[i] = scale;
      if (!final) {
        forward(a, b.data(), r);
        for (int j = 0; j < q; ++j) {
          double* m = M.data() + static_cast<size_t>(j) * r;
          forward(a, m, r);
          double mean = 0., variance = 0.;
          for (int l = 0; l < r; ++l) {
            mean += m[l] * b[l];
            variance += m[l] * m[l];
          }
          first[i + N * j] = mean;
          second[i + N * j] = variance;
        }
        continue;
      }
      // total = LL' up to small pivots. The columns of L are the rows of the summary.
      double size = 1., slope = 1.;
      for (int j = 0; j < r; ++j) {
        size = std::max(size, total[static_cast<size_t>(j) * (r + 1)]);
        slope = std::max(slope, std::fabs(b[j]));
      }
      for (int j = 0; j < r; ++j) {
        double* cj = total.data() + static_cast<size_t>(j) * r;
        for (int l = 0; l < j; ++l) {
          const double* cl = total.data() + static_cast<size_t>(l) * r;
          const double f = cl[j];
          if (f != 0.) for (int h = j; h < r; ++h) cj[h] -= f * cl[h];
        }
        if (cj[j] > 1e-4) {
          const double d = 1. / std::sqrt(cj[j]);
          for (int h = j; h < r; ++h) cj[h] *= d;
        } else {
          for (int h = j + 1; h < r; ++h) cj[h] = 0.;
          cj[j] = std::fabs(cj[j]) < 1e-12 * size && std::fabs(b[j]) < 1e-9 * slope ? 0. : .01;
        }
        b[j] = cj[j] > 0. ? b[j] / cj[j] : 0.;
        for (int h = j + 1; h < r; ++h) b[h] -= cj[h] * b[j];
        first[i + N * j] = b[j];
        for (int h = 0; h < r; ++h) second[i + N * (j + static_cast<R_xlen_t>(r) * h)] = h < j ? 0. : cj[h];
      }
    }
  }
  UNPROTECT(1);
  return out;
}


// Products of the matrices of an array and the vectors of a matrix, by draw. Zero elements are skipped by column of the matrices.
extern "C" SEXP bt_row_product(SEXP M, SEXP x) {
  const R_xlen_t n = Rf_nrows(x);
  const int r = Rf_ncols(x);
  if (!Rf_isReal(M) || !Rf_isReal(x) || XLENGTH(M) != n * r * r) Rf_error("Invalid product by draw.");
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n, r));
  std::fill(REAL(out), REAL(out) + n * r, 0.);
  for (int j = 0; j < r; ++j) for (int i = 0; i < r; ++i) {
    const double* m = REAL(M) + n * (i + static_cast<R_xlen_t>(r) * j);
    const double* u = REAL(x) + n * j;
    double* y = REAL(out) + n * i;
    if (n && m[0] == 0. && m[n - 1] == 0. && std::all_of(m, m + n, [](double v) { return v == 0.; })) continue;
    for (R_xlen_t d = 0; d < n; ++d) y[d] += m[d] * u[d];
  }
  UNPROTECT(1);
  return out;
}
