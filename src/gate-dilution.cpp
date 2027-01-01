// The R function bt_gate_dilution() defines the model weights.
#define R_NO_REMAP
#include <Rinternals.h>
#include <R_ext/Error.h>

#include <cmath>
#include <exception>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

// See Orthogonal::sum() for the native dilution calculation.
class Orthogonal {
public:
  Orthogonal(const double* x, std::size_t rows) : x_(x), rows_(rows) {}
  // Keeps the columns that the last sequence began with as well
  // See Orthogonal::sum() for the column order.
  void set(const std::vector<int>& columns) {
    std::size_t same = 0;
    while (same < columns.size() && same < columns_.size() && columns[same] == columns_[same]) ++same;
    columns_.resize(same);
    logs_.resize(same);
    q_.resize(same*rows_);
    for (std::size_t j = same; j < columns.size(); ++j) add(columns[j]);
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Log determinant contributed by a group of terms
  //'
  //' Computes the unpowered log weight for `bt_gate_dilution()` in R.
  //'
  //' @section Model and estimand of the native dilution factor:
  //' For each row of `active` with full-rank design, group terms with identical
  //' predictor sets. Let \eqn{Q_g} span group \eqn{g} after removing included
  //' strict subsets, with orthonormal columns. Concatenate the groups into
  //' \eqn{Q}. The native result is \eqn{\log\det(Q^\top Q)}. R multiplies
  //' this by `power` before adding it to the log prior mass.
  //'
  //' @section Derivation:
  //' 1. Use the determinant identity in `bt_gate_dilution()`. In `add` subtract
  //'    projections onto preceding orthonormal columns of `x`. The squared
  //'    length `size` is the squared diagonal of the triangular QR factor.
  //'    Thus `sum(from)` accumulates the change in log Gram determinant from
  //'    appending the remaining columns to the first `from` columns.
  //' 2. Start with `all.sum(0)` for all included columns. For each present
  //'    `group` put its included `strict` subsets first (`below` columns),
  //'    then its own columns, using `owner`. Subtract `part.sum(below)`.
  //'    Reuse a result only for the same group and included set (`key`).
  //'
  //' @section What must not change:
  //' Project out only included lower terms. Orthogonalize terms reading
  //' the same predictors together even when the first such term is absent.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-gate-prior.R`
  //' * `tests/testthat/test-maths-allocation-gates.R`
  //' @noRd
  double sum(std::size_t from) const {
    double out = 0.;
    for (std::size_t j = from; j < logs_.size(); ++j) out += logs_[j];
    return out;
  }

private:
  // See Orthogonal::sum() for the squared residual lengths.
  void add(int column) {
    std::vector<double> v(x_ + rows_*column, x_ + rows_*(column + 1));
    for (std::size_t j = 0; j < columns_.size(); ++j) {
      const double* q = q_.data() + rows_*j;
      double r = 0.;
      for (std::size_t i = 0; i < rows_; ++i) r += q[i]*v[i];
      for (std::size_t i = 0; i < rows_; ++i) v[i] -= r*q[i];
    }
    double size = 0.;
    for (double value : v) size += value*value;
    const double scale = size > 0. ? 1./std::sqrt(size) : 0.;
    for (double value : v) q_.push_back(scale*value);
    columns_.push_back(column);
    logs_.push_back(std::log(size));
  }
  const double* x_;
  std::size_t rows_;
  std::vector<int> columns_;
  std::vector<double> logs_, q_;
};

}  // namespace

// 'active' has a row per model and a column per term, 'owner' the term of each
// column of 'x', 'group' the first term of the group of each term, and 'strict'
// marks the terms (rows) that are lower than a term (columns).
// See Orthogonal::sum() for the native calculation and bt_gate_dilution() in R for the prior.
extern "C" SEXP bt_gate_dilution(SEXP active, SEXP x, SEXP owner, SEXP group, SEXP strict) {
  const std::size_t models = Rf_nrows(active), terms = Rf_ncols(active), rows = Rf_nrows(x), columns = Rf_ncols(x);
  SEXP out = PROTECT(Rf_allocVector(REALSXP, models));
  const char* message = nullptr;
  try {
    const int *on = LOGICAL(active), *own = INTEGER(owner), *first = INTEGER(group), *lower = LOGICAL(strict);
    Orthogonal all(REAL(x), rows), part(REAL(x), rows);
    std::vector<std::unordered_map<std::string, double>> known(terms);
    std::vector<int> set;
    std::string key(terms, '0');
    for (std::size_t s = 0; s < models; ++s) {
      const auto open = [&](std::size_t term) { return on[s + models*term] != 0; };
      // The first terms change most often between models.
      set.clear();
      for (std::size_t c = columns; c-- > 0;) if (open(own[c] - 1)) set.push_back(static_cast<int>(c));
      all.set(set);
      double value = all.sum(0);
      for (std::size_t g = 0; g < terms; ++g) {
        if (first[g] != static_cast<int>(g) + 1) continue;
        bool present = false;
        for (std::size_t t = 0; t < terms; ++t) {
          const bool member = first[t] == first[g] && open(t);
          present = present || member;
          key[t] = member || (lower[t + terms*g] && open(t)) ? '1' : '0';
        }
        if (!present) continue;
        const auto found = known[g].find(key);
        if (found != known[g].end()) {
          value -= found->second;
          continue;
        }
        set.clear();
        for (std::size_t c = 0; c < columns; ++c) if (key[own[c] - 1] == '1' && first[own[c] - 1] != first[g]) set.push_back(static_cast<int>(c));
        const std::size_t below = set.size();
        for (std::size_t c = 0; c < columns; ++c) if (key[own[c] - 1] == '1' && first[own[c] - 1] == first[g]) set.push_back(static_cast<int>(c));
        part.set(set);
        value -= known[g][key] = part.sum(below);
      }
      REAL(out)[s] = value;
    }
  } catch (const std::exception&) {
    message = "The dilution weights could not be computed.";
  }
  UNPROTECT(1);
  if (message) Rf_error("%s", message);
  return out;
}
