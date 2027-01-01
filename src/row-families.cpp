// Access from R to the likelihoods of row_families.h
#define R_NO_REMAP
#include "r_native_rng.h"
#include "row_updates.h"
#include "deleted_rows.h"

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Random.h>

#include <cstdio>

namespace {

template<class Body>
void guarded(Body&& body) {
  char message[512];
  try {
    body();
    return;
  } catch (const std::exception& e) {
    std::snprintf(message, sizeof(message), "%s", e.what());
  }
  Rf_error("%s", message);
}

}  // namespace

// The constant of every row
// Data terms in bt::rows::log_density() for bt_rows().
extern "C" SEXP bt_row_constants(SEXP law, SEXP y, SEXP size) {
  const int n = Rf_length(y);
  if (TYPEOF(y) != REALSXP || TYPEOF(size) != REALSXP || Rf_length(size) != n) Rf_error("Invalid data of a likelihood.");
  SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
  guarded([&] {
    for (int i = 0; i < n; ++i) REAL(out)[i] = bt::rows::constant(static_cast<bt::rows::Law>(Rf_asInteger(law)), REAL(y)[i], REAL(size)[i]);
  });
  UNPROTECT(1);
  return out;
}

// Log density of every row (rows) and draw (columns). 'linear' stacks the
// linear predictors of a draw, and 'scalar' has its other parameters.
// Native evaluation of bt_row_loglik() by bt::rows::log_density().
extern "C" SEXP bt_row_values(SEXP data_, SEXP linear, SEXP scalar) {
  if (TYPEOF(data_) != REALSXP || TYPEOF(linear) != REALSXP || TYPEOF(scalar) != REALSXP || !Rf_isMatrix(linear) || !Rf_isMatrix(scalar) ||
      Rf_ncols(linear) != Rf_ncols(scalar)) Rf_error("Invalid parameters of a likelihood.");
  const std::size_t draws = Rf_ncols(linear), length = Rf_nrows(linear), scalars = Rf_nrows(scalar);
  std::size_t n = 0;
  guarded([&] { n = bt::rows::Data(REAL(data_), Rf_xlength(data_)).n; });
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), static_cast<int>(draws)));
  guarded([&] {
    const bt::rows::Data data(REAL(data_), Rf_xlength(data_));
    bt::rows::Vec eta;
    for (std::size_t s = 0; s < draws; ++s) {
      data.gather(REAL(linear) + s*length, length, REAL(scalar) + s*scalars, scalars, eta);
      for (std::size_t i = 0; i < n; ++i) REAL(out)[i + n*s] = bt::rows::log_density(data, i, eta.data() + i*data.m) + data.constant[i];
    }
  });
  UNPROTECT(1);
  return out;
}

// Scores of the deleted rows 'own' (rows) at every draw (columns), the nodes
// of each draw, and the weights of the nodes given the other rows.
// 'parameters' has one matrix, rows by draws, or one vector of draws each.
// See `bt_deleted_loglik()` in R for the integrals and the rule.
extern "C" SEXP bt_deleted_rows(SEXP law, SEXP y, SEXP size, SEXP center, SEXP loading, SEXP start, SEXP parameters, SEXP own, SEXP keep) {
  const std::size_t n = Rf_nrows(center), draws = Rf_ncols(center), m = Rf_length(parameters), count = Rf_length(own);
  const bool nodes = Rf_asLogical(keep) == TRUE;
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(out, 0, Rf_allocMatrix(REALSXP, static_cast<int>(count), static_cast<int>(draws)));
  std::vector<std::vector<double>> at(nodes ? draws : 0), weight(nodes ? draws : 0);
  std::size_t most = 0;
  guarded([&] {
    using bt::rows::Vec;
    bt::deleted::Rows rows(Rf_asInteger(law), REAL(y), REAL(size), n, m);
    Vec eta(n), term(n), value, top(count + 1), z;
    for (std::size_t s = 0; s < draws; ++s) {
      const double *c = REAL(center) + n*s, *M = REAL(loading) + n*s, origin = REAL(start)[s];
      for (std::size_t j = 0; j < m; ++j) {
        SEXP own_values = VECTOR_ELT(parameters, static_cast<int>(j));
        const bool by_row = Rf_isMatrix(own_values);
        for (std::size_t i = 0; i < n; ++i) rows.x[i*(m + 1) + j + 1] = REAL(own_values)[by_row ? i + n*s : s];
      }
      rows.update();
      value.clear();
      z.clear();
      // log integrands at a node
      const auto evaluate = [&](double node) {
        for (std::size_t i = 0; i < n; ++i) eta[i] = c[i] + M[i]*node;
        rows.values(eta.data(), term.data());
        z.push_back(node);
        value.resize(value.size() + count + 1);
        double* last = value.data() + value.size() - count - 1;
        bt::deleted::sums(term, INTEGER(own), count, last);
        for (std::size_t k = 0; k <= count; ++k) last[k] -= .5*node*node;
      };
      // Newton steps from the start place the nodes near the maximum.
      double widest = 0.;
      for (std::size_t i = 0; i < n; ++i) widest = std::max(widest, std::abs(M[i])/rows.unit(i));
      const double h = 1e-3/std::max(1., widest);
      const auto joint = [&](double node) {
        for (std::size_t i = 0; i < n; ++i) eta[i] = c[i] + M[i]*node;
        rows.values(eta.data(), term.data());
        double sum = -.5*node*node;
        for (double v : term) sum += v;
        return sum;
      };
      double middle_node = origin, precision = 1.;
      for (int k = 0; k < 50; ++k) {
        const double middle = joint(middle_node), below = joint(middle_node - h), above = joint(middle_node + h);
        if (!std::isfinite(middle)) throw std::domain_error("The likelihood is not representable at the sampled effects.");
        const double slope = (above - below)/(2.*h);
        precision = (2.*middle - below - above)/(h*h);
        if (!std::isfinite(precision) || !std::isfinite(slope)) {
          precision = 1.;
          break;
        }
        precision = std::max(precision, 1.);
        // in units of the SD of the normal approximation
        const double move = std::max(-5., std::min(5., slope/std::sqrt(precision)));
        middle_node += move/std::sqrt(precision);
        if (std::abs(move) < .3) break;
      }
      const double step = std::min(.84/std::sqrt(precision), .7/std::max(widest, 1e-300));
      value.clear();
      z.clear();
      evaluate(middle_node);
      std::copy(value.begin(), value.end(), top.begin());
      for (int side = -1; side < 2; side += 2) {
        std::size_t last = 0;
        for (int k = 1;; ++k) {
          if (k > 50000) throw std::domain_error("The likelihood is too narrow for its average over an effect.");
          evaluate(middle_node + side*k*step);
          const std::size_t now = z.size() - 1;
          bool more = false;
          for (std::size_t j = 0; j <= count; ++j) {
            const double v = value[now*(count + 1) + j];
            top[j] = std::max(top[j], v);
            more = more || v > top[j] - 20. || v > value[last*(count + 1) + j];
          }
          last = now;
          if (!more) break;
        }
      }
      // log sums over the nodes
      const std::size_t size_z = z.size();
      Vec sum(count + 1, 0.);
      for (std::size_t q = 0; q < size_z; ++q) for (std::size_t k = 0; k <= count; ++k) sum[k] += std::exp(value[q*(count + 1) + k] - top[k]);
      for (std::size_t k = 0; k < count; ++k) {
        const std::size_t i = INTEGER(own)[k] - 1;
        REAL(VECTOR_ELT(out, 0))[k + count*s] = top[0] + std::log(sum[0]) - top[k + 1] - std::log(sum[k + 1]) + rows.rest(i);
      }
      if (!nodes) continue;
      // Nodes that matter for any deletion, or for the density of a deleted row
      for (std::size_t q = 0; q < size_z; ++q) {
        bool use = false;
        for (std::size_t k = 0; k <= count; ++k) use = use || value[q*(count + 1) + k] > top[k] - 18.;
        if (!use) continue;
        at[s].push_back(z[q]);
        for (std::size_t k = 1; k <= count; ++k) weight[s].push_back(std::exp(value[q*(count + 1) + k] - top[k])/sum[k]);
      }
      most = std::max(most, at[s].size());
    }
  });
  if (nodes) {
    SET_VECTOR_ELT(out, 1, Rf_allocMatrix(REALSXP, static_cast<int>(most), static_cast<int>(draws)));
    SET_VECTOR_ELT(out, 2, Rf_alloc3DArray(REALSXP, static_cast<int>(count), static_cast<int>(draws), static_cast<int>(most)));
    std::fill(REAL(VECTOR_ELT(out, 1)), REAL(VECTOR_ELT(out, 1)) + most*draws, 0.);
    std::fill(REAL(VECTOR_ELT(out, 2)), REAL(VECTOR_ELT(out, 2)) + most*draws*count, 0.);
    for (std::size_t s = 0; s < draws; ++s) for (std::size_t q = 0; q < at[s].size(); ++q) {
      REAL(VECTOR_ELT(out, 1))[q + most*s] = at[s][q];
      for (std::size_t k = 0; k < count; ++k) REAL(VECTOR_ELT(out, 2))[k + count*(s + draws*q)] = weight[s][q*count + k];
    }
  }
  UNPROTECT(1);
  return out;
}

// Draws of the Gaussian form of every row in the predictor of one parameter,
// the weights and then the linear terms, for tests
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Conditional Gaussian coefficients on the response scale
//'
//' Tests use the same conditional coefficients as the distributional sampler.
//'
//' @section Model and estimand of Gaussian and Student location updates:
//' Given the other parameters of `bt_rows()`, a Gaussian response has
//' variance \eqn{\sigma_i^2/d_i} for weight \eqn{d_i}. A Student response
//' has scale \eqn{\sigma_i} and degrees of freedom \eqn{\nu_i}. At the
//' current location \eqn{x_i}, obtain the coefficients of the log
//' kernel \eqn{k_i x-w_i x^2/2} in a candidate location \eqn{x}.
//'
//' @section Derivation:
//' 1. For a Gaussian row expand the squared residual to obtain
//'    \eqn{w_i=d_i/\sigma_i^2} and \eqn{k_i=w_i y_i}.
//' 2. For Student errors draw the relative precision \eqn{\lambda_i}
//'    as in `bt::reduced::RowLaw::draw()` with the row's own scale and
//'    degrees of freedom. `gaussian_rows` divides by the squared scale
//'    here, so \eqn{w_i=\lambda_i/\sigma_i^2} and \eqn{k_i=w_i y_i}.
//'
//' @section What must not change:
//' Return response-scale coefficients here. The sampler uses unit scale
//' except for the Gaussian mean with `average` \eqn{A}. Then
//' `gaussian_update()` passes \eqn{A^2 w_i,A^2 k_i} as relative coefficients
//' to `weigh()`. The Student layout retains the squared-response term
//' and \eqn{-n\log A} when evaluating the plan at scale \eqn{A}.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-rows.R`
//' * `tests/testthat/test-maths-likelihood-kernels.R`
//'
//' @param data_ Packed response and links.
//' @param linear,scalar Stacked predictors and encoded scalars.
//' @param parameter One-based index of the location.
//' @param count Number of draws.
//' @return One column per draw, all precisions followed by all linear terms.
//' @noRd
extern "C" SEXP bt_row_draws(SEXP data_, SEXP linear, SEXP scalar, SEXP parameter, SEXP count) {
  const std::size_t draws = Rf_asInteger(count), j = Rf_asInteger(parameter) - 1;
  std::size_t n = 0;
  guarded([&] { n = bt::rows::Data(REAL(data_), Rf_xlength(data_)).n; });
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(2*n), static_cast<int>(draws)));
  GetRNGstate();
  guarded([&] {
    const bt::rows::Data data(REAL(data_), Rf_xlength(data_));
    bt::rows::Vec eta, x(n), k, w;
    data.gather(REAL(linear), Rf_xlength(linear), REAL(scalar), Rf_xlength(scalar), eta);
    if (j >= data.m) throw std::domain_error("Unknown parameter.");
    for (std::size_t i = 0; i < n; ++i) x[i] = eta[i*data.m + j];
    const bt::rows::Conditional target(data, j, eta);
    if (!target.gaussian()) throw std::domain_error("These rows have no Gaussian form.");
    bt::r::RNative rng;
    for (std::size_t s = 0; s < draws; ++s) {
      target.gaussian_rows(x, k, w, rng);
      std::copy(w.begin(), w.end(), REAL(out) + 2*n*s);
      std::copy(k.begin(), k.end(), REAL(out) + 2*n*s + n);
    }
  });
  PutRNGstate();
  UNPROTECT(1);
  return out;
}
