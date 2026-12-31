// The log weight of every model under the dilution prior of bt_gate_dilution().
//
// The terms of one group read the same predictors. The columns of a group lose
// the span of its included lower terms and become orthonormal, and the weight
// is the determinant of the cross-product of the columns of all groups. This is
// det(all) / prod_g [det(lower_g, own_g) / det(lower_g)] with the determinants
// of the cross-products of the original columns, because the changes of basis
// are block triangular in the order of the groups.

#define R_NO_REMAP
#include <Rinternals.h>
#include <R_ext/Error.h>

#include <cmath>
#include <exception>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

// Orthogonalizes columns one after another and keeps the logarithms of their
// squared distances from the span of the preceding ones.
// See bt_gate_dilution() for the model and derivation.
class Orthogonal {
public:
  Orthogonal(const double* x, std::size_t rows) : x_(x), rows_(rows) {}
  // Keeps the columns that the last sequence began with as well
  // See bt_gate_dilution() for the model and derivation.
  void set(const std::vector<int>& columns) {
    std::size_t same = 0;
    while (same < columns.size() && same < columns_.size() && columns[same] == columns_[same]) ++same;
    columns_.resize(same);
    logs_.resize(same);
    q_.resize(same*rows_);
    for (std::size_t j = same; j < columns.size(); ++j) add(columns[j]);
  }
  // See bt_gate_dilution() for the model and derivation.
  double sum(std::size_t from) const {
    double out = 0.;
    for (std::size_t j = from; j < logs_.size(); ++j) out += logs_[j];
    return out;
  }

private:
  // See bt_gate_dilution() for the model and derivation.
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
// See bt_gate_dilution() for the model and derivation.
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
