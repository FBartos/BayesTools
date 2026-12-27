#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#include <BayesTools_api.h>
#include <BayesTools_cpp20.hpp>

#include "bt_allocation_conv.h"
#include "bt_bridge_core.h"
#include "bt_covariance_factors.h"
#include "bt_proposal_hook_registry.h"
#include "bt_summaries.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <mutex>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

struct RegisteredHook {
  std::string owner;
  bt::ProposalHookPtr entry;
};

std::mutex& hook_mutex() {
  static std::mutex m;
  return m;
}

std::unordered_map<std::string, RegisteredHook>& hook_registry() {
  static std::unordered_map<std::string, RegisteredHook> reg;
  return reg;
}

void invalidate_hook_entry(const bt::ProposalHookPtr& entry) noexcept {
  if (!entry) return;
  std::lock_guard<std::shared_mutex> lock(entry->call_mtx);
  entry->active = false;
  entry->hook = {};
}

bt_status_t api_register_proposal_hook(
    const char* owner,
    const char* dist_name,
    const bt_proposal_hook_v2* hook,
    bt_error_v1* err) noexcept {
  return bt::guard_abi(err, [&]() {
    if (!owner || !owner[0] || !dist_name || !dist_name[0] || !hook) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Proposal hook registration requires owner, dist_name, and hook.");
    }
    if (hook->struct_size < sizeof(bt_proposal_hook_v2)) {
      throw bt::Error(BT_ERR_ABI_MISMATCH, "Incompatible bt_proposal_hook_v2 struct size.");
    }
    if (!hook->evaluate_proposal || hook->expected_n_parents < 0) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Invalid proposal hook callback or expected parent arity.");
    }
    auto fresh = std::make_shared<bt::ProposalHookEntry>();
    fresh->active = true;
    fresh->hook = *hook;
    bt::ProposalHookPtr replaced;
    {
      std::lock_guard<std::mutex> lock(hook_mutex());
      auto& reg = hook_registry();
      const std::string key(dist_name);
      const std::string own(owner);
      auto it = reg.find(key);
      if (it != reg.end() && it->second.owner != own) {
        throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Proposal hook for distribution already registered by another owner.");
      }
      if (it != reg.end()) replaced = it->second.entry;
      reg[key] = RegisteredHook{own, std::move(fresh)};
    }
    invalidate_hook_entry(replaced);
  });
}

bt_status_t api_unregister_proposal_hooks(
    const char* owner,
    bt_error_v1* err) noexcept {
  return bt::guard_abi(err, [&]() {
    if (!owner || !owner[0]) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Proposal hook unregistration requires a nonempty owner.");
    }
    std::vector<bt::ProposalHookPtr> removed;
    {
      std::lock_guard<std::mutex> lock(hook_mutex());
      auto& reg = hook_registry();
      const std::string own(owner);
      for (auto it = reg.begin(); it != reg.end(); ) {
        if (it->second.owner == own) {
          removed.push_back(it->second.entry);
          it = reg.erase(it);
        } else {
          ++it;
        }
      }
    }
    for (const auto& entry : removed) invalidate_hook_entry(entry);
  });
}

bt_status_t api_cholesky_lower(
    const bt_matrix_view_v1* sym,
    int32_t allow_singular,
    bt_matrix_mut_v1* lower_out,
    bt_error_v1* err) noexcept {
  return bt::guard_abi(err, [&]() {
    if (!sym || !lower_out) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Null matrix view in cholesky_lower.");
    }
    bt::MatConst s(*sym);
    bt::MatMut l(*lower_out);
    bt::cholesky_lower(s, allow_singular != 0, l);
  });
}

bt_status_t api_project_gaussian_batch(
    const bt_matrix_view_v1* cov,
    const bt_matrix_view_v1* z_batch,
    bt_matrix_mut_v1* out_batch,
    bt_error_v1* err) noexcept {
  return bt::guard_abi(err, [&]() {
    if (!cov || !z_batch || !out_batch) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Null matrix view in project_gaussian_batch.");
    }
    bt::MatConst c(*cov);
    bt::MatConst z(*z_batch);
    bt::MatMut out(*out_batch);
    if (c.nrow != c.ncol || z.ncol != c.nrow || out.nrow != z.nrow || out.ncol != z.ncol) {
      throw bt::Error(BT_ERR_DIMENSION_MISMATCH, "Mismatched dimensions in project_gaussian_batch.");
    }
    const std::int64_t k = c.nrow;
    if (k > 65536) {
      throw bt::Error(BT_ERR_DIMENSION_MISMATCH, "Covariance block dimension exceeds supported limit.");
    }
    std::vector<double> L(static_cast<std::size_t>(k) * static_cast<std::size_t>(k), 0.0);
    bt_matrix_mut_v1 lv{L.data(), k, k, k};
    bt::MatMut lm(lv);
    bt::cholesky_lower(c, true, lm);
    for (std::int64_t r = 0; r < z.nrow; ++r) {
      for (std::int64_t i = k - 1; i >= 0; --i) {
        double acc = 0.0;
        for (std::int64_t j = 0; j <= i; ++j) acc += lm(i, j) * z(r, j);
        out(r, i) = acc;
      }
    }
  });
}

bt_status_t api_solve_bridge(
    const double* post_scores,
    const uint8_t* post_covered,
    int64_t n_post,
    const double* prop_scores,
    int64_t n_prop,
    const int32_t* chain_ids,
    int32_t maxiter,
    double tol,
    bt_bridge_result_v1* out_result,
    bt_error_v1* err) noexcept {
  return bt::guard_abi(err, [&]() {
    if (!post_scores || !post_covered || !prop_scores || !chain_ids || !out_result ||
        n_post <= 0 || n_prop <= 0) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Invalid bridge ABI arguments.");
    }
    *out_result = bt::solve_bridge_core(
        std::span<const double>(post_scores, static_cast<std::size_t>(n_post)),
        std::span<const std::uint8_t>(post_covered, static_cast<std::size_t>(n_post)),
        std::span<const double>(prop_scores, static_cast<std::size_t>(n_prop)),
        std::span<const std::int32_t>(chain_ids, static_cast<std::size_t>(n_post)),
        static_cast<int>(maxiter),
        tol);
  });
}

bt_status_t api_reflect_kde(
    const double* x,
    int64_t n,
    double lo,
    double hi,
    double bw,
    const double* eval_x,
    int64_t n_eval,
    double* out_y,
    bt_error_v1* err) noexcept {
  return bt::guard_abi(err, [&]() {
    if (!x || n <= 0 || n_eval < 0 || (n_eval > 0 && (!eval_x || !out_y))) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Invalid reflected KDE ABI arguments.");
    }
    bt::reflect_kde(
        std::span<const double>(x, static_cast<std::size_t>(n)),
        lo, hi, bw,
        std::span<const double>(eval_x, static_cast<std::size_t>(n_eval)),
        std::span<double>(out_y, static_cast<std::size_t>(n_eval)));
  });
}

bt_status_t api_log_beta_product_pdf(
    const double* alpha,
    const double* beta,
    int32_t n_factors,
    const double* u_eval,
    int64_t n_eval,
    double rel_tol,
    double abs_tol,
    double* out_log_pdf,
    bt_error_v1* err) noexcept {
  return bt::guard_abi(err, [&]() {
    if (!alpha || !beta || n_factors <= 0 || n_eval < 0 ||
        (n_eval > 0 && (!u_eval || !out_log_pdf))) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Invalid Beta product ABI arguments.");
    }
    bt::beta_product_log_pdf(
        std::span<const double>(alpha, static_cast<std::size_t>(n_factors)),
        std::span<const double>(beta, static_cast<std::size_t>(n_factors)),
        std::span<const double>(u_eval, static_cast<std::size_t>(n_eval)),
        std::span<double>(out_log_pdf, static_cast<std::size_t>(n_eval)),
        rel_tol, abs_tol);
  });
}

const bt_api_v2 kApiV2 = {
    BT_API_VERSION_2,
    static_cast<uint32_t>(sizeof(bt_api_v2)),
    &api_register_proposal_hook,
    &api_unregister_proposal_hooks,
    &api_cholesky_lower,
    &api_project_gaussian_batch,
    &api_solve_bridge,
    &api_reflect_kde,
    &api_log_beta_product_pdf
};

SEXP get_list_element(SEXP list, const char* name) {
  SEXP names = Rf_getAttrib(list, R_NamesSymbol);
  if (TYPEOF(names) != STRSXP) return R_NilValue;
  const R_xlen_t n = XLENGTH(list);
  for (R_xlen_t i = 0; i < n; ++i) {
    if (std::strcmp(CHAR(STRING_ELT(names, i)), name) == 0) return VECTOR_ELT(list, i);
  }
  return R_NilValue;
}

std::vector<int> read_int_vec(SEXP x, const char* what) {
  if (x == R_NilValue || XLENGTH(x) == 0) return {};
  if (TYPEOF(x) != INTSXP) throw bt::Error(BT_ERR_INVALID_ARGUMENT, std::string("Expected integer vector for ") + what);
  const R_xlen_t n = XLENGTH(x);
  const int* ptr = INTEGER(x);
  std::vector<int> out(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) {
    if (ptr[i] == NA_INTEGER) throw bt::Error(BT_ERR_INVALID_ARGUMENT, std::string("Missing integer in ") + what);
    out[static_cast<std::size_t>(i)] = ptr[i];
  }
  return out;
}

std::vector<double> read_real_vec(SEXP x, const char* what) {
  if (x == R_NilValue || XLENGTH(x) == 0) return {};
  if (TYPEOF(x) != REALSXP) throw bt::Error(BT_ERR_INVALID_ARGUMENT, std::string("Expected numeric vector for ") + what);
  const R_xlen_t n = XLENGTH(x);
  const double* ptr = REAL(x);
  std::vector<double> out(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) {
    if (!std::isfinite(ptr[i])) throw bt::Error(BT_ERR_DOMAIN, std::string("Nonfinite value in ") + what);
    out[static_cast<std::size_t>(i)] = ptr[i];
  }
  return out;
}

}  // namespace

extern "C" const bt_api_v2* bt_get_api_v2(void) {
  return &kApiV2;
}

namespace bt {
ProposalHookPtr lookup_proposal_hook(const std::string& dist_name) {
  std::lock_guard<std::mutex> lock(hook_mutex());
  const auto& reg = hook_registry();
  auto it = reg.find(dist_name);
  if (it == reg.end()) return nullptr;
  return it->second.entry;
}
}  // namespace bt

extern "C" SEXP bt_abi_info(void) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(names, 0, Rf_mkChar("version"));
  SET_STRING_ELT(names, 1, Rf_mkChar("struct_size"));
  SET_VECTOR_ELT(out, 0, Rf_ScalarInteger(static_cast<int>(kApiV2.api_version)));
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(static_cast<int>(kApiV2.struct_size)));
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(2);
  return out;
}

extern "C" SEXP bt_covariance_eval(SEXP spec, SEXP draws_sexp) {
  if (TYPEOF(spec) != VECSXP || !Rf_isMatrix(draws_sexp) || TYPEOF(draws_sexp) != REALSXP) {
    Rf_error("Invalid covariance evaluation arguments.");
  }
  char problem[512] = {};
  SEXP out = R_NilValue;
  try {
    bt::CovPlan plan;
    SEXP s_type = get_list_element(spec, "structure");
    SEXP s_p = get_list_element(spec, "p");
    SEXP s_q = get_list_element(spec, "q");
    SEXP s_leading = get_list_element(spec, "leading");
    SEXP s_het = get_list_element(spec, "heterogeneous");
    SEXP s_vine = get_list_element(spec, "use_vine");
    SEXP s_vmult = get_list_element(spec, "variance_multiplier");
    SEXP s_cor_col = get_list_element(spec, "cor_col");
    if (TYPEOF(s_type) != INTSXP || XLENGTH(s_type) != 1 ||
        TYPEOF(s_p) != INTSXP || XLENGTH(s_p) != 1 ||
        TYPEOF(s_q) != INTSXP || XLENGTH(s_q) != 1 ||
        TYPEOF(s_leading) != INTSXP || XLENGTH(s_leading) != 1 ||
        TYPEOF(s_het) != LGLSXP || XLENGTH(s_het) != 1 ||
        TYPEOF(s_vine) != LGLSXP || XLENGTH(s_vine) != 1 ||
        TYPEOF(s_vmult) != REALSXP || XLENGTH(s_vmult) != 1 ||
        TYPEOF(s_cor_col) != INTSXP || XLENGTH(s_cor_col) != 1) {
      throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Incomplete native covariance plan.");
    }
    plan.structure = static_cast<bt::CovStructure>(INTEGER(s_type)[0]);
    plan.p = INTEGER(s_p)[0];
    plan.q = INTEGER(s_q)[0];
    plan.leading = INTEGER(s_leading)[0];
    plan.heterogeneous = LOGICAL(s_het)[0] == TRUE;
    plan.use_vine = LOGICAL(s_vine)[0] == TRUE;
    plan.variance_multiplier = REAL(s_vmult)[0];
    plan.cor_col = INTEGER(s_cor_col)[0];
    plan.sd_index = read_int_vec(get_list_element(spec, "sd_index"), "sd_index");
    plan.vine_order = read_int_vec(get_list_element(spec, "vine_order"), "vine_order");
    plan.car_index = read_real_vec(get_list_element(spec, "car_index"), "car_index");
    plan.pair_i = read_int_vec(get_list_element(spec, "pair_i"), "pair_i");
    plan.pair_j = read_int_vec(get_list_element(spec, "pair_j"), "pair_j");
    plan.share_cols = read_int_vec(get_list_element(spec, "share_cols"), "share_cols");
    plan.axis_cols = read_int_vec(get_list_element(spec, "axis_cols"), "axis_cols");
    plan.cpc_i = read_int_vec(get_list_element(spec, "cpc_i"), "cpc_i");
    plan.cpc_j = read_int_vec(get_list_element(spec, "cpc_j"), "cpc_j");
    plan.cpc_col = read_int_vec(get_list_element(spec, "cpc_col"), "cpc_col");

    const R_xlen_t n = Rf_nrows(draws_sexp);
    const R_xlen_t ncol = Rf_ncols(draws_sexp);
    const R_xlen_t npairs = static_cast<R_xlen_t>(plan.pair_i.size());
    if (plan.p < 1 || plan.q < 1 ||
        static_cast<int>(plan.sd_index.size()) != plan.p ||
        static_cast<int>(plan.vine_order.size()) != plan.p ||
        plan.pair_i.size() != plan.pair_j.size() ||
        (!plan.axis_cols.empty() && static_cast<int>(plan.axis_cols.size()) != plan.q) ||
        (plan.axis_cols.empty() && plan.heterogeneous && static_cast<int>(plan.share_cols.size()) != plan.q - 1) ||
        plan.cpc_i.size() != plan.cpc_j.size() || plan.cpc_i.size() != plan.cpc_col.size()) {
      throw bt::Error(BT_ERR_DIMENSION_MISMATCH, "Inconsistent native covariance plan vectors.");
    }
    for (int col : plan.share_cols) {
      if (col < 0 || col >= ncol) throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Share column out of range.");
    }
    for (int col : plan.axis_cols) {
      if (col < 0 || col >= ncol) throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Axis column out of range.");
    }
    if (plan.cor_col >= ncol) throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Correlation column out of range.");
    for (int col : plan.cpc_col) {
      if (col < 0 || col >= ncol) throw bt::Error(BT_ERR_INVALID_ARGUMENT, "CPC column out of range.");
    }

    SEXP w_mat = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), static_cast<int>(npairs)));
    SEXP sd_mat = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), plan.p));
    SEXP cor_mat = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), static_cast<int>(npairs)));

    bt_matrix_view_v1 dv{REAL(draws_sexp), n, ncol, n};
    bt_matrix_mut_v1 wv{REAL(w_mat), n, npairs, n};
    bt_matrix_mut_v1 sdv{REAL(sd_mat), n, plan.p, n};
    bt_matrix_mut_v1 cv{REAL(cor_mat), n, npairs, n};
    bt::MatConst dm(dv);
    bt::MatMut wm(wv), sdm(sdv), cm(cv);
    bt::evaluate_covariance_factors(plan, dm, wm, sdm, cm);

    out = PROTECT(Rf_allocVector(VECSXP, 3));
    SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
    SET_STRING_ELT(names, 0, Rf_mkChar("weights"));
    SET_STRING_ELT(names, 1, Rf_mkChar("sd"));
    SET_STRING_ELT(names, 2, Rf_mkChar("cor"));
    SET_VECTOR_ELT(out, 0, w_mat);
    SET_VECTOR_ELT(out, 1, sd_mat);
    SET_VECTOR_ELT(out, 2, cor_mat);
    Rf_setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(5);
    return out;
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "Native covariance evaluation failed.");
  }
  Rf_error("%s", problem);
}

extern "C" SEXP bt_bridge_solve_cpp(SEXP post_scores, SEXP post_covered, SEXP prop_scores,
                                    SEXP chain_ids, SEXP maxiter, SEXP tol) {
  if (TYPEOF(post_scores) != REALSXP || TYPEOF(post_covered) != LGLSXP ||
      TYPEOF(prop_scores) != REALSXP || TYPEOF(chain_ids) != INTSXP ||
      TYPEOF(maxiter) != INTSXP || XLENGTH(maxiter) != 1 ||
      TYPEOF(tol) != REALSXP || XLENGTH(tol) != 1) {
    Rf_error("Invalid bridge solver arguments.");
  }
  const R_xlen_t n_post = XLENGTH(post_scores);
  const R_xlen_t n_prop = XLENGTH(prop_scores);
  if (n_post < 1 || n_prop < 1 || XLENGTH(post_covered) != n_post || XLENGTH(chain_ids) != n_post) {
    Rf_error("Mismatched bridge solver vector lengths.");
  }
  char problem[512] = {};
  bt_bridge_result_v1 res{};
  try {
    std::vector<std::uint8_t> cov(static_cast<std::size_t>(n_post));
    const int* cov_in = LOGICAL(post_covered);
    for (R_xlen_t i = 0; i < n_post; ++i) {
      if (cov_in[i] == NA_LOGICAL) throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Missing post_covered indicator.");
      cov[static_cast<std::size_t>(i)] = cov_in[i] == TRUE ? 1u : 0u;
    }
    const int* ch_in = INTEGER(chain_ids);
    std::vector<std::int32_t> ch(static_cast<std::size_t>(n_post));
    for (R_xlen_t i = 0; i < n_post; ++i) {
      if (ch_in[i] == NA_INTEGER) throw bt::Error(BT_ERR_INVALID_ARGUMENT, "Missing chain ID.");
      ch[static_cast<std::size_t>(i)] = static_cast<std::int32_t>(ch_in[i]);
    }
    res = bt::solve_bridge_core(
        std::span<const double>(REAL(post_scores), static_cast<std::size_t>(n_post)),
        cov,
        std::span<const double>(REAL(prop_scores), static_cast<std::size_t>(n_prop)),
        ch,
        INTEGER(maxiter)[0],
        REAL(tol)[0]);
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "Native bridge solver failed.");
  }
  if (problem[0]) Rf_error("%s", problem);

  SEXP out = PROTECT(Rf_allocVector(VECSXP, 12));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 12));
  const char* keys[12] = {
      "logml", "residual", "overlap", "overlap_count", "posterior_ess", "mcse_logml",
      "coverage_rate", "niter", "root_converged", "overlap_adequate", "sampling_adequate",
      "usable_evidence"};
  for (int i = 0; i < 12; ++i) SET_STRING_ELT(names, i, Rf_mkChar(keys[i]));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(res.logml));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(res.residual));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(res.overlap));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(res.overlap_count));
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(res.posterior_ess));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(res.mcse_logml));
  SET_VECTOR_ELT(out, 6, Rf_ScalarReal(res.coverage_rate));
  SET_VECTOR_ELT(out, 7, Rf_ScalarInteger(res.niter));
  SET_VECTOR_ELT(out, 8, Rf_ScalarLogical(res.root_converged != 0));
  SET_VECTOR_ELT(out, 9, Rf_ScalarLogical(res.overlap_adequate != 0));
  SET_VECTOR_ELT(out, 10, Rf_ScalarLogical(res.sampling_adequate != 0));
  SET_VECTOR_ELT(out, 11, Rf_ScalarLogical(res.usable_evidence != 0));
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(2);
  return out;
}

extern "C" SEXP bt_weighted_summary_cpp(SEXP draws_sexp, SEXP log_weights_sexp, SEXP probs_sexp) {
  if (!Rf_isMatrix(draws_sexp) || TYPEOF(draws_sexp) != REALSXP ||
      TYPEOF(log_weights_sexp) != REALSXP || TYPEOF(probs_sexp) != REALSXP) {
    Rf_error("Invalid weighted summary arguments.");
  }
  const R_xlen_t n = Rf_nrows(draws_sexp);
  const R_xlen_t p = Rf_ncols(draws_sexp);
  const R_xlen_t np = XLENGTH(probs_sexp);
  if (n < 1 || XLENGTH(log_weights_sexp) != n) {
    Rf_error("Mismatched weighted summary dimensions.");
  }
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(p), static_cast<int>(2 + np)));
  char problem[512] = {};
  try {
    bt_matrix_view_v1 dv{REAL(draws_sexp), n, p, n};
    bt_matrix_mut_v1 ov{REAL(out), p, 2 + np, p};
    bt::MatConst dm(dv);
    bt::MatMut om(ov);
    bt::weighted_summaries(
        dm,
        std::span<const double>(REAL(log_weights_sexp), static_cast<std::size_t>(n)),
        std::span<const double>(REAL(probs_sexp), static_cast<std::size_t>(np)),
        om);
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "Native weighted summary failed.");
  }
  UNPROTECT(1);
  if (problem[0]) Rf_error("%s", problem);
  return out;
}

extern "C" SEXP bt_reflect_kde_cpp(SEXP x_sexp, SEXP lo_sexp, SEXP hi_sexp,
                                   SEXP bw_sexp, SEXP eval_sexp) {
  if (TYPEOF(x_sexp) != REALSXP || XLENGTH(x_sexp) < 1 ||
      TYPEOF(lo_sexp) != REALSXP || XLENGTH(lo_sexp) != 1 ||
      TYPEOF(hi_sexp) != REALSXP || XLENGTH(hi_sexp) != 1 ||
      TYPEOF(bw_sexp) != REALSXP || XLENGTH(bw_sexp) != 1 ||
      TYPEOF(eval_sexp) != REALSXP) {
    Rf_error("Invalid reflected KDE arguments.");
  }
  const R_xlen_t n_eval = XLENGTH(eval_sexp);
  SEXP out = PROTECT(Rf_allocVector(REALSXP, n_eval));
  char problem[512] = {};
  try {
    bt::reflect_kde(
        std::span<const double>(REAL(x_sexp), static_cast<std::size_t>(XLENGTH(x_sexp))),
        REAL(lo_sexp)[0], REAL(hi_sexp)[0], REAL(bw_sexp)[0],
        std::span<const double>(REAL(eval_sexp), static_cast<std::size_t>(n_eval)),
        std::span<double>(REAL(out), static_cast<std::size_t>(n_eval)));
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "Native reflected KDE failed.");
  }
  UNPROTECT(1);
  if (problem[0]) Rf_error("%s", problem);
  return out;
}

extern "C" SEXP bt_beta_product_log_pdf_cpp(SEXP alpha_sexp, SEXP beta_sexp, SEXP u_sexp,
                                            SEXP rel_tol_sexp, SEXP abs_tol_sexp,
                                            SEXP neg_log_sexp) {
  if (TYPEOF(alpha_sexp) != REALSXP || TYPEOF(beta_sexp) != REALSXP ||
      XLENGTH(alpha_sexp) < 1 || XLENGTH(alpha_sexp) != XLENGTH(beta_sexp) ||
      TYPEOF(u_sexp) != REALSXP ||
      TYPEOF(rel_tol_sexp) != REALSXP || XLENGTH(rel_tol_sexp) != 1 ||
      TYPEOF(abs_tol_sexp) != REALSXP || XLENGTH(abs_tol_sexp) != 1 ||
      TYPEOF(neg_log_sexp) != LGLSXP || XLENGTH(neg_log_sexp) != 1 ||
      LOGICAL(neg_log_sexp)[0] == NA_LOGICAL) {
    Rf_error("Invalid Beta product density arguments.");
  }
  const R_xlen_t n_eval = XLENGTH(u_sexp);
  SEXP out = PROTECT(Rf_allocVector(REALSXP, n_eval));
  char problem[512] = {};
  try {
    bt::beta_product_log_pdf(
        std::span<const double>(REAL(alpha_sexp), static_cast<std::size_t>(XLENGTH(alpha_sexp))),
        std::span<const double>(REAL(beta_sexp), static_cast<std::size_t>(XLENGTH(beta_sexp))),
        std::span<const double>(REAL(u_sexp), static_cast<std::size_t>(n_eval)),
        std::span<double>(REAL(out), static_cast<std::size_t>(n_eval)),
        REAL(rel_tol_sexp)[0], REAL(abs_tol_sexp)[0],
        LOGICAL(neg_log_sexp)[0] != 0);
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "Native Beta product density failed.");
  }
  UNPROTECT(1);
  if (problem[0]) Rf_error("%s", problem);
  return out;
}
