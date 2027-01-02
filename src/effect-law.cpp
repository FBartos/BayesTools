// Normal approximations to the law of shared effects given their likelihood
#include <algorithm>
#include <cmath>
#include <vector>
#include <BayesTools_cpp20.hpp>
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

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

// The factor of `factorize()` for the matrix I + AA' and the solution of its forward substitution, from the standardized `rows` and their values, which are
// rotated into the identity one by one. Returns the sum of squares that is left. See `bt_normal_effects()` in R.
double rotate(std::vector<double>& a, std::vector<double>& b, std::vector<double>& x, const double* rows, const double* left, const double* sd, const int step, const int k, const int r) {
  a.assign(static_cast<size_t>(r) * r, 0.);
  std::fill(b.begin(), b.end(), 0.);
  for (int h = 0; h < r; ++h) a[static_cast<size_t>(h) * r + h] = 1.;
  double squares = 0.;
  for (int j = 0; j < k; ++j) {
    const double s = sd[static_cast<size_t>(step) * j];
    for (int h = 0; h < r; ++h) x[h] = rows[static_cast<size_t>(j) * r + h] / s;
    double y = left[j] / s;
    for (int h = 0; h < r; ++h) {
      if (x[h] == 0.) continue;
      double* ch = a.data() + static_cast<size_t>(h) * r;
      const double d = std::hypot(ch[h], x[h]), c = ch[h] / d, f = x[h] / d;
      for (int i = h; i < r; ++i) {
        const double old = ch[i];
        ch[i] = c * old + f * x[i];
        x[i] = c * x[i] - f * old;
      }
      const double old = b[h];
      b[h] = c * old + f * y;
      y = c * y - f * old;
    }
    squares += y * y;
  }
  return squares;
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

// See `bt_averaged_loglik()` in R for the model and derivation. `loadings` is a list of arrays of draws x rows x effects. Orthonormal
// directions of the effects that change a row, as an array of draws x effects x directions with zeros after the rank of a draw.
extern "C" SEXP bt_effect_basis(SEXP loadings) {
  if (TYPEOF(loadings) != VECSXP || !Rf_length(loadings)) Rf_error("Invalid effect basis input.");
  int n = 0, r = 0, rows = 0;
  for (int s = 0; s < Rf_length(loadings); ++s) {
    SEXP x = VECTOR_ELT(loadings, s), dim = Rf_getAttrib(x, R_DimSymbol);
    if (!Rf_isReal(x) || Rf_length(dim) != 3 || (s && (INTEGER(dim)[0] != n || INTEGER(dim)[2] != r))) Rf_error("Invalid effect basis input.");
    n = INTEGER(dim)[0];
    rows += INTEGER(dim)[1];
    r = INTEGER(dim)[2];
  }
  SEXP out = PROTECT(Rf_alloc3DArray(REALSXP, n, r, r));
  double* result = REAL(out);
  std::fill(result, result + XLENGTH(out), 0.);
  {
    const size_t width = r;
    std::vector<double> a, error, v(width), basis(width * width);
    for (int i = 0; i < n; ++i) {
      a.assign(rows * width, 0.);
      error.assign(rows * width, 0.);
      int at = 0;
      for (int s = 0; s < Rf_length(loadings); ++s) {
        const double* x = REAL(VECTOR_ELT(loadings, s));
        const int k = INTEGER(Rf_getAttrib(VECTOR_ELT(loadings, s), R_DimSymbol))[1];
        for (int j = 0; j < k; ++j) {
          bool any = false;
          for (int q = 0; q < r; ++q) {
            const double value = x[i + static_cast<size_t>(n) * (j + static_cast<size_t>(k) * q)];
            a[at * width + q] = value;
            error[at * width + q] = 4. * std::numeric_limits<double>::epsilon() * std::fabs(value);
            any = any || value != 0.;
          }
          if (any) ++at;
        }
      }
      const int rank = bt::echelon_rows(a, error, at, r);
      int kept = 0;
      for (int o = 0; o < rank; ++o) {
        std::copy_n(&a[o * width], width, v.begin());
        if (!bt::append_orthonormal(basis, kept, v, r)) continue;
        for (int q = 0; q < r; ++q) result[i + static_cast<size_t>(n) * (q + width * kept)] = basis[kept * width + q];
        ++kept;
      }
    }
  }
  UNPROTECT(1);
  return out;
}

// See `bt_normal_effects()` in R for the model and derivation. `residual` is rows x draws, `loadings` effects x rows x draws, `sd` has one row per
// evaluation, and `rows` are the places of the rows whose effects are summarized.
extern "C" SEXP bt_normal_effects(SEXP residual, SEXP loadings, SEXP sd, SEXP draw, SEXP rows) {
  const int k = Rf_nrows(residual), N = Rf_ncols(residual), n = Rf_nrows(sd), q = Rf_length(rows);
  const int r = N && k ? static_cast<int>(XLENGTH(loadings) / (static_cast<R_xlen_t>(N) * k)) : 0;
  if (!Rf_isReal(residual) || !Rf_isReal(loadings) || !Rf_isReal(sd) || !Rf_isInteger(draw) || !Rf_isInteger(rows) || !N || Rf_ncols(sd) != k ||
      Rf_length(draw) != n || XLENGTH(loadings) != static_cast<R_xlen_t>(N) * k * r) {
    Rf_error("Invalid normal effects input.");
  }
  for (int e = 0; e < n; ++e) if (INTEGER(draw)[e] < 1 || INTEGER(draw)[e] > N) Rf_error("Invalid normal effects input.");
  for (int j = 0; j < q; ++j) if (INTEGER(rows)[j] < 1 || INTEGER(rows)[j] > k) Rf_error("Invalid normal effects input.");
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, Rf_allocVector(REALSXP, n));
  SET_VECTOR_ELT(out, 1, Rf_allocMatrix(REALSXP, n, q));
  SET_VECTOR_ELT(out, 2, Rf_allocMatrix(REALSXP, n, q));
  double *value = REAL(VECTOR_ELT(out, 0)), *mean = REAL(VECTOR_ELT(out, 1)), *variance = REAL(VECTOR_ELT(out, 2));
  const double *y = REAL(residual), *l = REAL(loadings), *s = REAL(sd);
  {
    std::vector<double> a, b(r), x(r), mode(r), size(r);
    for (int e = 0; e < n; ++e) {
      const int i = INTEGER(draw)[e] - 1;
      const double *own = l + static_cast<R_xlen_t>(r) * k * i, *left = y + static_cast<R_xlen_t>(k) * i;
      a.assign(static_cast<size_t>(r) * r, 0.);
      std::fill(b.begin(), b.end(), 0.);
      double total = -.5 * k * std::log(2. * M_PI);
      for (int j = 0; j < k; ++j) {
        const double* m = own + static_cast<size_t>(j) * r;
        const double scale = s[e + static_cast<R_xlen_t>(n) * j];
        total -= std::log(scale);
        add_square(a, m, 1. / (scale * scale), r);
        const double f = left[j] / scale / scale;
        for (int h = 0; h < r; ++h) b[h] += f * m[h];
      }
      for (int h = 0; h < r; ++h) size[h] = a[static_cast<size_t>(h) * r + h] += 1.;
      bool ok = factorize(a, r), exact = ok;
      for (int h = 0; h < r && exact; ++h) exact = a[static_cast<size_t>(h) * r + h] * a[static_cast<size_t>(h) * r + h] > 1e-6 * size[h];
      if (!exact) {
        total -= .5 * rotate(a, b, x, own, left, s + e, n, k, r);
        for (int h = 0; h < r; ++h) total -= std::log(a[static_cast<size_t>(h) * r + h]);
        ok = std::isfinite(total);
      } else {
        forward(a, b.data(), r);
        // The sum of squares at the mean of the effects. The one without the effects can be much larger and would cancel.
        for (int h = r - 1; h >= 0; --h) {
          double rest = b[h];
          for (int g = h + 1; g < r; ++g) rest -= a[static_cast<size_t>(h) * r + g] * mode[g];
          mode[h] = rest / a[static_cast<size_t>(h) * r + h];
          total -= .5 * mode[h] * mode[h] + std::log(a[static_cast<size_t>(h) * r + h]);
        }
        double squares = 0.;
        for (int j = 0; j < k; ++j) {
          double z = left[j];
          for (int h = 0; h < r; ++h) z -= own[static_cast<size_t>(j) * r + h] * mode[h];
          z /= s[e + static_cast<R_xlen_t>(n) * j];
          squares += z * z;
        }
        total -= .5 * squares;
      }
      value[e] = ok ? total : NA_REAL;
      for (int j = 0; j < q; ++j) {
        const double* m = own + static_cast<size_t>(INTEGER(rows)[j] - 1) * r;
        double first = 0., second = 0.;
        if (ok) {
          std::copy(m, m + r, x.begin());
          forward(a, x.data(), r);
          for (int h = 0; h < r; ++h) {
            first += x[h] * b[h];
            second += x[h] * x[h];
          }
        }
        mean[e + static_cast<R_xlen_t>(n) * j] = ok ? first : NA_REAL;
        variance[e + static_cast<R_xlen_t>(n) * j] = ok ? second : NA_REAL;
      }
    }
  }
  UNPROTECT(1);
  return out;
}
