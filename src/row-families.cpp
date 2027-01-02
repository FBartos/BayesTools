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
  char message[512] = "";
  {
    // Every owner of memory ends before the error.
    std::vector<std::vector<double>> at, weight;
    std::size_t most = 0;
    try {
      using bt::rows::Vec;
      at.resize(nodes ? draws : 0);
      weight.resize(nodes ? draws : 0);
      bt::deleted::Rows rows(Rf_asInteger(law), REAL(y), REAL(size), n, m);
      bt::deleted::Integrand integrand(rows, INTEGER(own), count, n);
      // averages of the squared mean and of the variance need nodes where the likelihood is negligible
      const double power = rows.power();
      const std::size_t moments = nodes && power > 0. ? count : 0, width = count + 1;
      double trials = 0.;
      for (std::size_t i = 0; i < n; ++i) trials += REAL(size)[i];
      trials = std::max(1., std::log(trials));
      bool common = true;
      for (std::size_t j = 0; j < m; ++j) common = common && !Rf_isMatrix(VECTOR_ELT(parameters, static_cast<int>(j)));
      Vec value, z, last(width), top(width + moments), before(width + moments), now(width + moments);
      for (std::size_t s = 0; s < draws; ++s) {
        const double *c = REAL(center) + n*s, *M = REAL(loading) + n*s;
        for (std::size_t j = 0; j < m; ++j) {
          SEXP own_values = VECTOR_ELT(parameters, static_cast<int>(j));
          const bool by_row = Rf_isMatrix(own_values);
          for (std::size_t i = 0; i < n; ++i) rows.x[i*(m + 1) + j + 1] = REAL(own_values)[by_row ? i + n*s : s];
        }
        rows.update(common);
        integrand.set(c, M, REAL(start)[s]);

        // Newton steps from the start place the first node near a maximum.
        double widest = 0.;
        for (std::size_t i = 0; i < n; ++i) widest = std::max(widest, std::abs(M[i])/rows.unit(i, trials));
        const double h = 1e-3/std::max(1., widest);
        double center_node = REAL(start)[s], precision = 1., height = integrand.joint(center_node);
        if (!std::isfinite(height)) throw std::domain_error("The likelihood is not representable at the start of an integral.");
        for (int k = 0; k < 100; ++k) {
          double slope;
          integrand.derivatives(center_node, height, h, slope, precision);
          if (!std::isfinite(precision) || !std::isfinite(slope)) {
            precision = 1.;
            break;
          }
          precision = std::max(precision, 1.);
          // in units of the SD of the normal approximation
          const double move = slope/std::sqrt(precision);
          if (std::abs(move) < .05) break;
          double part = std::max(-3., std::min(3., slope/precision)), next = height;
          int half = 0;
          for (; half < 40; ++half, part *= .5) {
            next = integrand.joint(center_node + part);
            if (next >= height) break;
          }
          if (half == 40) break;
          center_node += part;
          height = next;
          if (!half && std::abs(move) < .3) break;
        }
        if (rows.student()) {
          // Another mode can be narrower. No mode is narrower than that of rows that all peak there.
          double most_precise = 1.;
          for (std::size_t i = 0; i < n; ++i) most_precise += std::pow(M[i]/rows.unit(i, trials), 2);
          precision = std::max(precision, most_precise);
        }
        const double step = std::min(.84/std::sqrt(precision), .7/std::max(widest, 1e-300));

        value.clear();
        z.clear();
        integrand.begin(center_node, step);
        const auto evaluate = [&](double node, int direction) {
          integrand.next(node, direction, last.data());
          z.push_back(node);
          value.insert(value.end(), last.begin(), last.end());
          std::copy(last.begin(), last.end(), now.begin());
          for (double x : last) if (std::isnan(x) || x == HUGE_VAL) throw std::domain_error("The likelihood is not representable at a node of an integral.");
          for (std::size_t k = 0; k < moments; ++k) now[width + k] = last[k + 1] + power*M[INTEGER(own)[k] - 1]*node;
        };
        integrand.side();
        evaluate(center_node, 0);
        top = now;
        const Vec first = now;
        const bool several = rows.several_modes();
        double extra = 0.;
        for (std::size_t k = 0; k < moments; ++k) extra = std::max(extra, power*std::abs(M[INTEGER(own)[k] - 1]));
        for (int side = -1; side < 2; side += 2) {
          integrand.side();
          before = first;
          std::size_t used = 0;
          for (int k = 1;; ++k) {
            if (++used > 50000) throw std::domain_error("The likelihood is too narrow for its average over an effect.");
            const double node = center_node + side*k*step;
            evaluate(node, side);
            bool rising = false;
            double room = HUGE_VAL;
            for (std::size_t j = 0; j < now.size(); ++j) {
              top[j] = std::max(top[j], now[j]);
              room = std::min(room, top[j] - 20. - now[j]);
              rising = rising || now[j] > before[j];
            }
            before = now;
            if (!(room >= 0.)) continue;
            if (!several) {
              if (rising) continue;
              break;
            }
            // All integrands are negligible. Over the distance d they rise by at most slope*d - d^2/2.
            const double slope = integrand.rise(node, side) + extra - side*node, rest = slope*slope - 2.*room;
            if (slope <= 0. || !(rest > 0.)) break;
            const int skip = static_cast<int>(std::min(1e4, 2.*room/(slope + std::sqrt(rest))/step));
            if (!skip) continue;
            integrand.jump();
            k += skip;
          }
        }

        // log sums over the nodes
        const std::size_t size_z = z.size();
        Vec sum(width, 0.);
        for (std::size_t q = 0; q < size_z; ++q) for (std::size_t k = 0; k < width; ++k) sum[k] += std::exp(value[q*width + k] - top[k]);
        for (std::size_t k = 0; k < count; ++k) {
          REAL(VECTOR_ELT(out, 0))[k + count*s] = top[0] + std::log(sum[0]) - top[k + 1] - std::log(sum[k + 1]) + integrand.rest(k);
        }
        if (!nodes) continue;
        // Nodes that matter for any deletion, for the density of a deleted row, or for the moments of its mean, and all between them
        double from = std::numeric_limits<double>::infinity(), to = -from;
        for (std::size_t q = 0; q < size_z; ++q) {
          bool use = false;
          for (std::size_t k = 0; k < width; ++k) use = use || value[q*width + k] > top[k] - 18.;
          for (std::size_t k = 0; k < moments; ++k) use = use || value[q*width + k + 1] + power*M[INTEGER(own)[k] - 1]*z[q] > top[width + k] - 18.;
          if (!use) continue;
          from = std::min(from, z[q]);
          to = std::max(to, z[q]);
        }
        for (std::size_t q = 0; q < size_z; ++q) {
          if (z[q] < from || z[q] > to) continue;
          at[s].push_back(z[q]);
          for (std::size_t k = 1; k < width; ++k) weight[s].push_back(std::exp(value[q*width + k] - top[k])/sum[k]);
        }
        most = std::max(most, at[s].size());
      }
    } catch (const std::exception& e) {
      std::snprintf(message, sizeof(message), "%s", e.what());
    }
    if (nodes && !message[0]) {
      SET_VECTOR_ELT(out, 1, Rf_allocMatrix(REALSXP, static_cast<int>(most), static_cast<int>(draws)));
      SET_VECTOR_ELT(out, 2, Rf_alloc3DArray(REALSXP, static_cast<int>(count), static_cast<int>(draws), static_cast<int>(most)));
      std::fill(REAL(VECTOR_ELT(out, 1)), REAL(VECTOR_ELT(out, 1)) + most*draws, 0.);
      std::fill(REAL(VECTOR_ELT(out, 2)), REAL(VECTOR_ELT(out, 2)) + most*draws*count, 0.);
      for (std::size_t s = 0; s < draws; ++s) for (std::size_t q = 0; q < at[s].size(); ++q) {
        REAL(VECTOR_ELT(out, 1))[q + most*s] = at[s][q];
        for (std::size_t k = 0; k < count; ++k) REAL(VECTOR_ELT(out, 2))[k + count*(s + draws*q)] = weight[s][q*count + k];
      }
    }
  }
  if (message[0]) Rf_error("%s", message);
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

// Log likelihoods of rows whose locations move with effects, summed by 'part'.
// 'effects' has one row per element of 'draw', or is NULL for the terms of each draw without the location.
// See `bt_effect_loglik()` in R.
extern "C" SEXP bt_effect_rows(SEXP law_, SEXP y, SEXP size, SEXP center, SEXP design, SEXP parameters, SEXP part_, SEXP parts, SEXP effects, SEXP draw) {
  using bt::vec::Real;
  using bt::reduced::Family;
  const std::size_t n = Rf_nrows(center), m = Rf_length(parameters), count = Rf_asInteger(parts), q = Rf_ncols(design);
  const bool rest = Rf_isNull(effects);
  const std::size_t size_ = Rf_length(draw);
  const int* part = INTEGER(part_);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(size_), static_cast<int>(count)));
  std::fill(REAL(out), REAL(out) + size_*count, 0.);
  guarded([&] {
    const int law = Rf_asInteger(law_), first = static_cast<int>(bt::rows::kLaws);
    bt::deleted::Rows rows(law, REAL(y), REAL(size), n, m);
    const bool latent = law > first;
    const Family family = latent ? static_cast<Family>(law - first) : Family::kProbit;
    bool common = true;
    for (std::size_t j = 0; j < m; ++j) common = common && !Rf_isMatrix(VECTOR_ELT(parameters, static_cast<int>(j)));
    // the nonzero elements of the design by row
    std::vector<std::size_t> start(n + 1, 0), column;
    std::vector<double> element;
    for (std::size_t i = 0; i < n && !rest; ++i) {
      for (std::size_t j = 0; j < q; ++j) {
        const double x = REAL(design)[i + n*j];
        if (x == 0.) continue;
        column.push_back(j);
        element.push_back(x);
      }
      start[i + 1] = column.size();
    }
    std::vector<double> eta(n + 1), value(n + 1), b(q), total(count), y_(REAL(y), REAL(y) + n), trials(REAL(size), REAL(size) + n), power(n + 1), scale(n + 1), degrees(n + 1);
    for (std::vector<double>* x : {&y_, &trials}) x->push_back(1.);
    int last = -1;
    for (std::size_t k = 0; k < size_; ++k) {
      const int s = INTEGER(draw)[k] - 1;
      if (s != last) {
        for (std::size_t j = 0; j < m; ++j) {
          SEXP own = VECTOR_ELT(parameters, static_cast<int>(j));
          const bool by_row = Rf_isMatrix(own);
          for (std::size_t i = 0; i < n; ++i) rows.x[i*(m + 1) + j + 1] = REAL(own)[by_row ? i + n*s : s];
        }
        rows.update(common);
        if (latent && (family == Family::kNegBinomial || family == Family::kStudent)) for (std::size_t i = 0; i < n; ++i) {
          const double* own = &rows.x[i*(m + 1)];
          const bool copy = common && i;
          scale[i] = copy ? scale[0] : family == Family::kStudent ? std::exp(-own[1] - .5*own[2]) : own[1];
          degrees[i] = copy ? degrees[0] : std::exp(own[m]);
          power[i] = family == Family::kStudent ? .5*(degrees[i] + 1.) : y_[i] + degrees[i];
        }
        last = s;
      }
      std::fill(total.begin(), total.end(), 0.);
      if (rest) {
        for (std::size_t i = 0; i < n; ++i) total[part[i] - 1] += rows.rest(i);
      } else {
        for (std::size_t j = 0; j < q; ++j) b[j] = REAL(effects)[k + size_*j];
        double largest = 0.;
        for (std::size_t i = 0; i < n; ++i) {
          double x = REAL(center)[i + n*s];
          for (std::size_t e = start[i]; e < start[i + 1]; ++e) x += element[e]*b[column[e]];
          eta[i] = x;
          largest = std::max(largest, std::abs(x));
        }
        // the kernels of bt::reduced::row_log_likelihood() two rows at a time
        const auto apply = [&](auto f) {
          for (std::size_t i = 0; i < n; i += bt::vec::kLanes) bt::vec::store(f(i, bt::vec::load(&eta[i])), &value[i]);
        };
        const auto at = [](const std::vector<double>& x, std::size_t i) { return bt::vec::load(&x[i]); };
        const auto softplus = [](Real x) {
          const Real size = bt::vec::select(reinterpret_cast<bt::vec::Whole>(x > 0.), x, -x);
          return .5*(x + size) + bt::vec::log1p(bt::vec::exp(-size));
        };
        eta[n] = value[n] = 0.;
        if (latent && family == Family::kPoisson && largest < 650.) {
          apply([&](std::size_t i, Real x) { return at(y_, i)*x - bt::vec::exp(x); });
        } else if (latent && family == Family::kLogit && largest < 650.) {
          apply([&](std::size_t i, Real x) { return at(y_, i)*x - at(trials, i)*softplus(x); });
        } else if (latent && family == Family::kNegBinomial && largest < 300.) {
          apply([&](std::size_t i, Real x) {
            const Real z = x - at(scale, i);
            return at(y_, i)*z - at(power, i)*softplus(z);
          });
        } else if (latent && family == Family::kStudent && largest < 1e100) {
          apply([&](std::size_t i, Real x) {
            const Real z = (at(y_, i) - x)*at(scale, i);
            return -at(power, i)*bt::vec::log1p(z*z);
          });
        } else {
          for (std::size_t i = 0; i < n; ++i) value[i] = rows.value(i, eta[i]);
        }
        for (std::size_t i = 0; i < n; ++i) total[part[i] - 1] += value[i];
      }
      for (std::size_t j = 0; j < count; ++j) REAL(out)[k + size_*j] = total[j];
    }
  });
  UNPROTECT(1);
  return out;
}
