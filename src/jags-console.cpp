// Stage B2 JAGS 5 Console session handle with lifecycle-scoped sampler binding.
// Exposes open/update/adapt_finish/set_monitors/collect/close behind a finalized
// R external pointer so Ctrl+C interrupts unwind safely in R without longjmp
// over live C++ Console frames.
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#ifdef ERROR
#undef ERROR
#endif
#ifdef WARNING
#undef WARNING
#endif
#endif

#define R_NO_REMAP
#include <Console.h>
#include <version.h>
#include <model/BUGSModel.h>
#include <sarray/Range.h>
#include <sarray/SArray.h>
#include <util/nainf.h>

#include "bt_sampler_runtime.h"

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <condition_variable>
#include <csetjmp>
#include <cstdio>
#include <cstring>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

namespace {

using Table = std::map<std::string, jags::SArray>;

// JAGS for Windows contains a BLAS that starts OpenMP threads for matrices of
// about 64 rows and more, which is much slower than one thread. Its setting
// belongs to the calling thread.
class OneBlasThread {
public:
  OneBlasThread() {
#ifdef _WIN32
    const std::string dll_name = "libjags-" + std::to_string(JAGS_MAJOR) + ".dll";
    if (HMODULE dll = GetModuleHandleA(dll_name.c_str())) {
      const auto get = reinterpret_cast<int (*)()>(reinterpret_cast<void*>(GetProcAddress(dll, "omp_get_max_threads")));
      set_ = reinterpret_cast<void (*)(int)>(reinterpret_cast<void*>(GetProcAddress(dll, "omp_set_num_threads")));
      if (get && set_) {
        before_ = get();
        set_(1);
      }
    }
#endif
  }
  ~OneBlasThread() { if (before_) set_(before_); }
  OneBlasThread(const OneBlasThread&) = delete;
  OneBlasThread& operator=(const OneBlasThread&) = delete;
private:
  void (*set_)(int) = nullptr;
  int before_ = 0;
};

SEXP session_tag() { return Rf_install("BayesTools_jags5_session"); }

struct JagsSession {
  std::ostringstream out;
  std::ostringstream err;
  std::unique_ptr<jags::Console> console;
  std::shared_ptr<std::vector<bt::RecordPtr>> collector;
  int nchain = 0;
  bool adapting = false;
};

void release_jags_session(SEXP handle) {
  auto* sess = static_cast<JagsSession*>(R_ExternalPtrAddr(handle));
  delete sess;
  R_ClearExternalPtr(handle);
}

JagsSession* require_session(SEXP handle) {
  if (TYPEOF(handle) != EXTPTRSXP || R_ExternalPtrTag(handle) != session_tag() ||
      !R_ExternalPtrAddr(handle)) {
    Rf_error("Invalid or closed JAGS console session handle.");
  }
  return static_cast<JagsSession*>(R_ExternalPtrAddr(handle));
}

SEXP list_field(SEXP list, const char* name) {
  if (list == R_NilValue || TYPEOF(list) != VECSXP) return R_NilValue;
  SEXP names = Rf_getAttrib(list, R_NamesSymbol);
  if (TYPEOF(names) != STRSXP) return R_NilValue;
  const R_xlen_t n = XLENGTH(list);
  for (R_xlen_t i = 0; i < n; ++i) {
    if (std::strcmp(CHAR(STRING_ELT(names, i)), name) == 0) return VECTOR_ELT(list, i);
  }
  return R_NilValue;
}

std::string require_string(SEXP x, const char* what) {
  if (TYPEOF(x) != STRSXP || XLENGTH(x) != 1 || STRING_ELT(x, 0) == NA_STRING) {
    throw std::runtime_error(std::string("Expected scalar string for ") + what);
  }
  return std::string(CHAR(STRING_ELT(x, 0)));
}

int require_int(SEXP x, const char* what) {
  if (TYPEOF(x) == INTSXP && XLENGTH(x) == 1 && INTEGER(x)[0] != NA_INTEGER) {
    return INTEGER(x)[0];
  }
  if (TYPEOF(x) == REALSXP && XLENGTH(x) == 1 && std::isfinite(REAL(x)[0]) &&
      REAL(x)[0] == std::floor(REAL(x)[0])) {
    return static_cast<int>(REAL(x)[0]);
  }
  throw std::runtime_error(std::string("Expected scalar integer for ") + what);
}

double require_double(SEXP x, const char* what) {
  if (TYPEOF(x) == REALSXP && XLENGTH(x) == 1 && std::isfinite(REAL(x)[0])) {
    return REAL(x)[0];
  }
  if (TYPEOF(x) == INTSXP && XLENGTH(x) == 1 && INTEGER(x)[0] != NA_INTEGER) {
    return static_cast<double>(INTEGER(x)[0]);
  }
  throw std::runtime_error(std::string("Expected finite number for ") + what);
}

bool require_bool(SEXP x, const char* what) {
  if (TYPEOF(x) != LGLSXP || XLENGTH(x) != 1 || LOGICAL(x)[0] == NA_LOGICAL) {
    throw std::runtime_error(std::string("Expected logical scalar for ") + what);
  }
  return LOGICAL(x)[0] != 0;
}

std::vector<double> read_double_vec(SEXP x, const char* what) {
  if (x == R_NilValue) return {};
  if (TYPEOF(x) == REALSXP) {
    const R_xlen_t n = XLENGTH(x);
    if (n == 0) return {};
    const double* p = REAL(x);
    std::vector<double> out(static_cast<std::size_t>(n));
    for (R_xlen_t i = 0; i < n; ++i) {
      if (!std::isfinite(p[i])) throw std::runtime_error(std::string("Nonfinite value in ") + what);
      out[static_cast<std::size_t>(i)] = p[i];
    }
    return out;
  }
  if (TYPEOF(x) == INTSXP) {
    const R_xlen_t n = XLENGTH(x);
    if (n == 0) return {};
    const int* p = INTEGER(x);
    std::vector<double> out(static_cast<std::size_t>(n));
    for (R_xlen_t i = 0; i < n; ++i) {
      if (p[i] == NA_INTEGER) throw std::runtime_error(std::string("Missing value in ") + what);
      out[static_cast<std::size_t>(i)] = static_cast<double>(p[i]);
    }
    return out;
  }
  throw std::runtime_error(std::string("Expected numeric vector for ") + what);
}

std::vector<int> read_int_vec(SEXP x, const char* what) {
  if (x == R_NilValue) return {};
  if (TYPEOF(x) == INTSXP) {
    const R_xlen_t n = XLENGTH(x);
    if (n == 0) return {};
    const int* p = INTEGER(x);
    std::vector<int> out(static_cast<std::size_t>(n));
    for (R_xlen_t i = 0; i < n; ++i) {
      if (p[i] == NA_INTEGER) throw std::runtime_error(std::string("Missing integer in ") + what);
      out[static_cast<std::size_t>(i)] = p[i];
    }
    return out;
  }
  if (TYPEOF(x) == REALSXP) {
    const R_xlen_t n = XLENGTH(x);
    if (n == 0) return {};
    const double* p = REAL(x);
    std::vector<int> out(static_cast<std::size_t>(n));
    for (R_xlen_t i = 0; i < n; ++i) {
      if (!std::isfinite(p[i]) || p[i] != std::floor(p[i])) {
        throw std::runtime_error(std::string("Invalid integer in ") + what);
      }
      out[static_cast<std::size_t>(i)] = static_cast<int>(p[i]);
    }
    return out;
  }
  throw std::runtime_error(std::string("Expected integer vector for ") + what);
}

std::vector<std::string> read_string_vec(SEXP x, const char* what) {
  if (x == R_NilValue) return {};
  if (TYPEOF(x) != STRSXP) throw std::runtime_error(std::string("Expected character vector for ") + what);
  const R_xlen_t n = XLENGTH(x);
  if (n == 0) return {};
  std::vector<std::string> out;
  out.reserve(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) {
    if (STRING_ELT(x, i) == NA_STRING) throw std::runtime_error(std::string("Missing string in ") + what);
    out.emplace_back(CHAR(STRING_ELT(x, i)));
  }
  return out;
}

void write_table(SEXP data, Table& table) {
  if (data == R_NilValue) return;
  if (TYPEOF(data) != VECSXP) throw std::runtime_error("Expected named list for JAGS table");
  if (XLENGTH(data) == 0) return;
  SEXP names = Rf_getAttrib(data, R_NamesSymbol);
  if (TYPEOF(names) != STRSXP || XLENGTH(names) != XLENGTH(data)) {
    throw std::runtime_error("JAGS data/parameter list must be named");
  }
  const R_xlen_t n_elem = XLENGTH(data);
  for (R_xlen_t i = 0; i < n_elem; ++i) {
    SEXP raw = VECTOR_ELT(data, i);
    if (raw == R_NilValue) continue;
    const std::string nm(CHAR(STRING_ELT(names, i)));
    if (TYPEOF(raw) != REALSXP && TYPEOF(raw) != INTSXP && TYPEOF(raw) != LGLSXP) {
      throw std::runtime_error("Non-numeric entry in JAGS data/inits: " + nm);
    }
    const R_xlen_t len = XLENGTH(raw);
    if (len == 0) continue;
    SEXP dim = Rf_getAttrib(raw, R_DimSymbol);
    std::vector<unsigned long> shape;
    if (dim == R_NilValue) {
      shape.assign(1, static_cast<unsigned long>(len));
    } else if (TYPEOF(dim) == INTSXP) {
      for (R_xlen_t j = 0; j < XLENGTH(dim); ++j) {
        shape.push_back(static_cast<unsigned long>(INTEGER(dim)[j]));
      }
    } else {
      throw std::runtime_error("Invalid dim attribute in JAGS data/inits: " + nm);
    }
    std::vector<double> vals(static_cast<std::size_t>(len));
    if (TYPEOF(raw) == REALSXP) {
      const double* p = REAL(raw);
      for (R_xlen_t j = 0; j < len; ++j) vals[static_cast<std::size_t>(j)] = R_IsNA(p[j]) ? JAGS_NA : p[j];
    } else if (TYPEOF(raw) == INTSXP) {
      const int* p = INTEGER(raw);
      for (R_xlen_t j = 0; j < len; ++j) {
        vals[static_cast<std::size_t>(j)] = (p[j] == NA_INTEGER) ? JAGS_NA : static_cast<double>(p[j]);
      }
    } else {
      const int* p = LOGICAL(raw);
      for (R_xlen_t j = 0; j < len; ++j) {
        vals[static_cast<std::size_t>(j)] = (p[j] == NA_LOGICAL) ? JAGS_NA : static_cast<double>(p[j]);
      }
    }
    jags::SArray arr(shape);
    arr.setValue(vals);
    table.insert(std::make_pair(nm, arr));
  }
}

SEXP read_table(const Table& table, bool preserve_1d_dim) {
  const R_xlen_t n = static_cast<R_xlen_t>(table.size());
  SEXP out = PROTECT(Rf_allocVector(VECSXP, n));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, n));
  R_xlen_t i = 0;
  for (auto it = table.begin(); it != table.end(); ++it, ++i) {
    const std::vector<double>& vals = it->second.value();
    const R_xlen_t len = static_cast<R_xlen_t>(vals.size());
    SEXP e = PROTECT(Rf_allocVector(REALSXP, len));
    double* dst = REAL(e);
    for (R_xlen_t j = 0; j < len; ++j) {
      const double v = vals[static_cast<std::size_t>(j)];
      dst[j] = jags_isna(v) ? NA_REAL : v;
    }
    const std::vector<unsigned long>& shape = it->second.dim(false);
    if (preserve_1d_dim || shape.size() > 1) {
      SEXP dim = PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(shape.size())));
      for (std::size_t k = 0; k < shape.size(); ++k) {
        INTEGER(dim)[static_cast<R_xlen_t>(k)] = static_cast<int>(shape[k]);
      }
      Rf_setAttrib(e, R_DimSymbol, dim);
      UNPROTECT(1);
    }
    SET_VECTOR_ELT(out, i, e);
    SET_STRING_ELT(names, i, Rf_mkChar(it->first.c_str()));
    UNPROTECT(1);
  }
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(2);
  return out;
}

std::shared_ptr<bt::WorkingChartData> parse_working_chart(SEXP s_wc, jags::BUGSModel& bm) {
  if (s_wc == R_NilValue) return nullptr;
  auto wc = std::make_shared<bt::WorkingChartData>();
  const int kind_id = require_int(list_field(s_wc, "kind"), "working.kind");
  if (kind_id < 1 || kind_id > 9) throw std::runtime_error("Invalid working chart kind");
  wc->kind = static_cast<bt::WorkingChartKind>(kind_id);
  const int pred_id = require_int(list_field(s_wc, "pred_mode"), "working.pred_mode");
  if (pred_id < 0 || pred_id > 1) throw std::runtime_error("Invalid working predictor mode");
  wc->pred_mode = static_cast<bt::PredictorMode>(pred_id);

  wc->y = read_double_vec(list_field(s_wc, "y"), "working.y");
  wc->X = read_double_vec(list_field(s_wc, "X"), "working.X");
  wc->n = wc->y.size();
  if (wc->n == 0 || wc->X.empty() || wc->X.size() % wc->n != 0) {
    throw std::runtime_error("Invalid working chart design dimensions");
  }
  wc->p = wc->X.size() / wc->n;
  wc->weight = read_double_vec(list_field(s_wc, "weight"), "working.weight");
  wc->rows = read_int_vec(list_field(s_wc, "rows"), "working.rows");
  if (!wc->rows.empty() && wc->rows.size() != wc->n) {
    throw std::runtime_error("Mismatched working row permutation");
  }

  if (wc->pred_mode == bt::PredictorMode::kNode) {
    const std::string pred_expr = require_string(list_field(s_wc, "predictor"), "working.predictor");
    wc->predictor_ref = bt::resolve_node_ref(bm, pred_expr);
    if (wc->predictor_ref.len != wc->n) {
      throw std::runtime_error("Mismatched working predictor length: " + pred_expr);
    }
  } else {
    wc->fixed_design_X = read_double_vec(list_field(s_wc, "fixed_design_X"), "working.fixed_design_X");
    SEXP s_terms = list_field(s_wc, "fixed_design_terms");
    if (TYPEOF(s_terms) != VECSXP) throw std::runtime_error("Expected fixed_design_terms list");
    const R_xlen_t p_all = XLENGTH(s_terms);
    if (wc->fixed_design_X.size() != static_cast<std::size_t>(p_all) * wc->n) {
      throw std::runtime_error("Mismatched fixed_design_X dimensions");
    }
    wc->fixed_design_terms.reserve(static_cast<std::size_t>(p_all));
    for (R_xlen_t k = 0; k < p_all; ++k) {
      SEXP s_t = VECTOR_ELT(s_terms, k);
      bt::FixedDesignTerm term;
      term.is_fixed = require_bool(list_field(s_t, "is_fixed"), "fixed_design_term.is_fixed");
      if (term.is_fixed) {
        term.fixed_value = require_double(list_field(s_t, "value"), "fixed_design_term.value");
      } else {
        term.node = bt::resolve_node_ref(bm, require_string(list_field(s_t, "node"), "fixed_design_term.node"));
        if (term.node.len != 1) throw std::runtime_error("Expected scalar fixed design term node");
      }
      wc->fixed_design_terms.push_back(std::move(term));
    }
  }

  switch (wc->kind) {
    case bt::WorkingChartKind::kScalarPrec:
      if (wc->weight.size() != wc->n) throw std::runtime_error("Mismatched working weight length");
      wc->prec_ref = bt::resolve_node_ref(bm, require_string(list_field(s_wc, "prec"), "working.prec"));
      if (wc->prec_ref.len != wc->n) throw std::runtime_error("Mismatched working precision node length");
      break;
    case bt::WorkingChartKind::kScalarSeSpread:
      if (wc->weight.size() != wc->n) throw std::runtime_error("Mismatched working weight length");
      wc->se = read_double_vec(list_field(s_wc, "se"), "working.se");
      if (wc->se.size() != wc->n) throw std::runtime_error("Mismatched working SE length");
      {
        SEXP s_sp = list_field(s_wc, "spread");
        if (s_sp == R_NilValue) {
          wc->use_spread = false;
        } else if (TYPEOF(s_sp) == LGLSXP) {
          wc->use_spread = require_bool(s_sp, "working.spread");
          if (wc->use_spread) {
            wc->spread_ref = bt::resolve_node_ref(bm, "spread[]");
          }
        } else if (TYPEOF(s_sp) == STRSXP) {
          wc->use_spread = true;
          wc->spread_ref = bt::resolve_node_ref(bm, require_string(s_sp, "working.spread"));
        } else {
          throw std::runtime_error("Invalid working.spread specification");
        }
        if (wc->use_spread && wc->spread_ref.len != 1 && wc->spread_ref.len != wc->n) {
          throw std::runtime_error("Mismatched working spread node length");
        }
      }
      break;
    case bt::WorkingChartKind::kClusterPrec:
      if (wc->weight.size() != wc->n) throw std::runtime_error("Mismatched working weight length");
      wc->prec_ref = bt::resolve_node_ref(bm, require_string(list_field(s_wc, "prec"), "working.prec"));
      wc->loading_ref = bt::resolve_node_ref(bm, require_string(list_field(s_wc, "loading"), "working.loading"));
      wc->membership = read_double_vec(list_field(s_wc, "membership"), "working.membership");
      if (wc->prec_ref.len != wc->n ||
          (wc->loading_ref.len != 1 && wc->loading_ref.len != wc->n) ||
          wc->membership.size() != wc->n) {
        throw std::runtime_error("Mismatched cluster working chart dimensions");
      }
      break;
    case bt::WorkingChartKind::kClusterBlock1x1: {
      if (wc->weight.size() != wc->n) throw std::runtime_error("Mismatched working weight length");
      wc->loading_ref = bt::resolve_node_ref(bm, require_string(list_field(s_wc, "loading"), "working.loading"));
      wc->membership = read_double_vec(list_field(s_wc, "membership"), "working.membership");
      const auto block_exprs = read_string_vec(list_field(s_wc, "prec_blocks"), "working.prec_blocks");
      if (block_exprs.size() != wc->n ||
          (wc->loading_ref.len != 1 && wc->loading_ref.len != wc->n) ||
          wc->membership.size() != wc->n) {
        throw std::runtime_error("Mismatched singleton-block cluster chart dimensions");
      }
      wc->cov_blocks.reserve(block_exprs.size());
      for (const auto& be : block_exprs) {
        bt::NodeRef r = bt::resolve_node_ref(bm, be);
        if (r.len != 1) throw std::runtime_error("Expected scalar 1x1 block variance: " + be);
        wc->cov_blocks.push_back(std::move(r));
      }
      break;
    }
    case bt::WorkingChartKind::kBlockFixedChol:
      wc->fixed_chol = read_double_vec(list_field(s_wc, "fixed_chol"), "working.fixed_chol");
      if (wc->fixed_chol.size() != 1 + wc->n * wc->n) {
        throw std::runtime_error("Invalid fixed Cholesky working factor");
      }
      break;
    case bt::WorkingChartKind::kBlockDynamicCov: {
      const auto cov_exprs = read_string_vec(list_field(s_wc, "covariance"), "working.covariance");
      wc->block_sizes = read_int_vec(list_field(s_wc, "block_sizes"), "working.block_sizes");
      if (cov_exprs.size() != wc->block_sizes.size() || cov_exprs.empty()) {
        throw std::runtime_error("Mismatched dynamic covariance working blocks");
      }
      wc->cov_blocks.reserve(cov_exprs.size());
      std::size_t sum_sz = 0;
      for (std::size_t h = 0; h < cov_exprs.size(); ++h) {
        if (wc->block_sizes[h] <= 0) throw std::runtime_error("Invalid covariance block size");
        const std::size_t sz = static_cast<std::size_t>(wc->block_sizes[h]);
        bt::NodeRef r = bt::resolve_node_ref(bm, cov_exprs[h]);
        if (r.len != sz * sz) {
          throw std::runtime_error("Covariance block length mismatch: " + cov_exprs[h]);
        }
        wc->cov_blocks.push_back(std::move(r));
        sum_sz += sz;
      }
      if (sum_sz != wc->n) throw std::runtime_error("Working covariance blocks do not partition observations");
      break;
    }
    case bt::WorkingChartKind::kClusterBlockCov: {
      const auto cov_exprs = read_string_vec(list_field(s_wc, "covariance"), "working.covariance");
      wc->block_sizes = read_int_vec(list_field(s_wc, "block_sizes"), "working.block_sizes");
      wc->loading_ref = bt::resolve_node_ref(bm, require_string(list_field(s_wc, "loading"), "working.loading"));
      wc->membership = read_double_vec(list_field(s_wc, "membership"), "working.membership");
      if (cov_exprs.size() != wc->block_sizes.size() || cov_exprs.empty() ||
          (wc->loading_ref.len != 1 && wc->loading_ref.len != wc->n) ||
          wc->membership.size() != wc->n) {
        throw std::runtime_error("Mismatched cluster dynamic covariance working blocks");
      }
      wc->cov_blocks.reserve(cov_exprs.size());
      std::size_t sum_sz = 0;
      for (std::size_t h = 0; h < cov_exprs.size(); ++h) {
        if (wc->block_sizes[h] <= 0) throw std::runtime_error("Invalid covariance block size");
        const std::size_t sz = static_cast<std::size_t>(wc->block_sizes[h]);
        bt::NodeRef r = bt::resolve_node_ref(bm, cov_exprs[h]);
        if (r.len != sz * sz) {
          throw std::runtime_error("Covariance block length mismatch: " + cov_exprs[h]);
        }
        wc->cov_blocks.push_back(std::move(r));
        sum_sz += sz;
      }
      if (sum_sz != wc->n) throw std::runtime_error("Working covariance blocks do not partition observations");
      break;
    }
    case bt::WorkingChartKind::kBlockEig2: {
      wc->block_sizes = read_int_vec(list_field(s_wc, "block_sizes"), "working.block_sizes");
      wc->eig_has_Q = read_int_vec(list_field(s_wc, "eig_has_Q"), "working.eig_has_Q");
      wc->eig_Q = read_double_vec(list_field(s_wc, "eig_Q"), "working.eig_Q");
      wc->eig_lam = read_double_vec(list_field(s_wc, "eig_lam"), "working.eig_lam");
      wc->eig_u = read_double_vec(list_field(s_wc, "eig_u"), "working.eig_u");
      const auto a_exprs = read_string_vec(list_field(s_wc, "eig_a"), "working.eig_a");
      const auto b_exprs = read_string_vec(list_field(s_wc, "eig_b"), "working.eig_b");
      const std::size_t nblk = wc->block_sizes.size();
      if (nblk == 0 || wc->eig_has_Q.size() != nblk || a_exprs.size() != nblk || b_exprs.size() != nblk ||
          wc->eig_lam.size() != wc->n || wc->eig_u.size() != wc->n) {
        throw std::runtime_error("Mismatched eig2 working chart dimensions");
      }
      std::size_t sum_sz = 0, sum_q = 0;
      wc->eig_a_refs.reserve(nblk);
      wc->eig_b_refs.reserve(nblk);
      for (std::size_t h = 0; h < nblk; ++h) {
        if (wc->block_sizes[h] <= 0) throw std::runtime_error("Invalid eig2 block size");
        const std::size_t sz = static_cast<std::size_t>(wc->block_sizes[h]);
        sum_sz += sz;
        if (wc->eig_has_Q[h] != 0) sum_q += sz * sz;
        if (a_exprs[h].empty()) {
          wc->eig_a_refs.push_back(bt::NodeRef{});
        } else {
          bt::NodeRef ra = bt::resolve_node_ref(bm, a_exprs[h]);
          if (ra.len != 1) throw std::runtime_error("Expected scalar eig2 a node: " + a_exprs[h]);
          wc->eig_a_refs.push_back(std::move(ra));
        }
        if (b_exprs[h].empty()) {
          wc->eig_b_refs.push_back(bt::NodeRef{});
        } else {
          bt::NodeRef rb = bt::resolve_node_ref(bm, b_exprs[h]);
          if (rb.len != 1) throw std::runtime_error("Expected scalar eig2 b node: " + b_exprs[h]);
          wc->eig_b_refs.push_back(std::move(rb));
        }
      }
      if (sum_sz != wc->n || sum_q != wc->eig_Q.size()) {
        throw std::runtime_error("Working eig2 blocks do not match observations or Q size");
      }
      break;
    }
    case bt::WorkingChartKind::kBlockDynamicChol: {
      const auto chol_exprs = read_string_vec(list_field(s_wc, "covariance"), "working.covariance");
      wc->block_sizes = read_int_vec(list_field(s_wc, "block_sizes"), "working.block_sizes");
      if (chol_exprs.size() != wc->block_sizes.size() || chol_exprs.empty()) {
        throw std::runtime_error("Mismatched dynamic Cholesky working blocks");
      }
      wc->cov_blocks.reserve(chol_exprs.size());
      std::size_t sum_sz = 0;
      for (std::size_t h = 0; h < chol_exprs.size(); ++h) {
        if (wc->block_sizes[h] <= 0) throw std::runtime_error("Invalid Cholesky block size");
        const std::size_t sz = static_cast<std::size_t>(wc->block_sizes[h]);
        bt::NodeRef r = bt::resolve_node_ref(bm, chol_exprs[h]);
        if (r.len != sz * (sz + 1) / 2) {
          throw std::runtime_error("Cholesky block length mismatch: " + chol_exprs[h]);
        }
        wc->cov_blocks.push_back(std::move(r));
        sum_sz += sz;
      }
      if (sum_sz != wc->n) throw std::runtime_error("Working Cholesky blocks do not partition observations");
      break;
    }
    default:
      throw std::runtime_error("Unsupported working chart kind");
  }
  return wc;
}

std::shared_ptr<bt::ReducedPlanData> parse_reduced(SEXP x, jags::BUGSModel& bm, int entries) {
  if (TYPEOF(x) != VECSXP) throw std::runtime_error("Missing declaration of the joint sampler");
  auto position = [&](SEXP value, const char* what) {
    const int at = require_int(value, what);
    if (at < 0 || at > entries) throw std::runtime_error("Invalid variance budget coordinate");
    return at - 1;
  };
  auto out = std::make_shared<bt::ReducedPlanData>();
  SEXP units = list_field(x, "units");
  if (Rf_xlength(units)) {
    const auto total = read_double_vec(list_field(x, "total"), "budget.total");
    if (total.size() != 2) throw std::runtime_error("Invalid variance budget total");
    out->prior.a = total[0];
    out->prior.b = total[1];
    out->prior.redistribute = require_bool(list_field(x, "redistribute"), "budget.redistribute");
  }
  out->sticks = require_bool(list_field(x, "sticks"), "budget.sticks");
  out->logit.assign(static_cast<std::size_t>(entries), 0);
  for (int at : read_int_vec(list_field(x, "logit"), "budget.logit")) {
    if (at < 1 || at > entries) throw std::runtime_error("Invalid variance budget coordinate");
    out->logit[static_cast<std::size_t>(at - 1)] = 1;
  }
  out->sd = position(list_field(x, "sd"), "budget.sd");
  out->sd_power = require_double(list_field(x, "sd_power"), "budget.sd_power");
  if (out->sd_power == 0.0) throw std::runtime_error("Invalid residual SD coordinate");
  out->sweeps = require_int(list_field(x, "sweeps"), "budget.sweeps");
  if (out->sweeps < 1) throw std::runtime_error("Invalid number of variance budget sweeps");
  out->table = read_double_vec(list_field(x, "table"), "budget.table");
  SEXP gates = list_field(x, "table_gates");
  for (R_xlen_t i = 0; i < Rf_xlength(gates); ++i) {
    out->table_gates.push_back(bt::resolve_node_ref(bm, CHAR(STRING_ELT(gates, i))));
  }
  std::size_t cells = 1;
  for (int stride : read_int_vec(list_field(x, "table_stride"), "budget.table_stride")) {
    if (stride < 1) throw std::runtime_error("Invalid gate table");
    out->stride.push_back(static_cast<std::size_t>(stride));
    cells += out->stride.back();
  }
  if (out->stride.size() != out->table_gates.size() || (!out->table.empty() && out->table.size() != cells)) {
    throw std::runtime_error("Invalid variance budget gate table");
  }
  for (R_xlen_t j = 0; j < Rf_xlength(units); ++j) {
    SEXP u = VECTOR_ELT(units, j);
    bt::budget::Unit unit;
    bt::BudgetUnitRefs refs;
    unit.alpha = require_double(list_field(u, "alpha"), "budget.alpha");
    unit.fixed = require_bool(list_field(u, "fixed"), "budget.fixed");
    unit.random = require_bool(list_field(u, "random"), "budget.random");
    const auto share = read_double_vec(list_field(u, "share"), "budget.share");
    if (share.size() != 2) throw std::runtime_error("Invalid variance budget share");
    unit.c = share[0];
    unit.d = share[1];
    for (int c : read_int_vec(list_field(u, "columns"), "budget.columns")) {
      if (c < 1) throw std::runtime_error("Invalid variance budget column");
      unit.columns.push_back(static_cast<std::size_t>(c - 1));
    }
    unit.map = read_double_vec(list_field(u, "map"), "budget.map");
    refs.share = position(list_field(u, "share_at"), "budget.share_at");
    refs.gate = position(list_field(u, "gate_at"), "budget.gate_at");
    refs.table_bit = require_int(list_field(u, "table_bit"), "budget.table_bit") - 1;
    refs.log_odds = require_double(list_field(u, "log_odds"), "budget.log_odds");
    for (int c : read_int_vec(list_field(u, "coordinates_at"), "budget.coordinates_at")) {
      if (c < 1 || c > entries) throw std::runtime_error("Invalid variance budget coordinate");
      refs.coordinates.push_back(c - 1);
    }
    for (int c : read_int_vec(list_field(u, "loadings"), "budget.loadings")) {
      if (c < 1) throw std::runtime_error("Invalid variance budget loading");
      refs.loadings.push_back(static_cast<std::size_t>(c - 1));
    }
    refs.random_always = require_bool(list_field(u, "random_always"), "budget.random_always");
    SEXP random = list_field(u, "random_gates");
    for (R_xlen_t i = 0; i < Rf_xlength(random); ++i) {
      refs.random_gates.push_back(bt::resolve_node_ref(bm, CHAR(STRING_ELT(random, i))));
    }
    if (!(unit.alpha > 0.0) || !(unit.fixed || unit.random) || (unit.split() != (refs.share >= 0)) ||
        unit.map.size() != unit.columns.size()*refs.coordinates.size() ||
        refs.table_bit >= static_cast<int>(out->table_gates.size())) {
      throw std::runtime_error("Invalid variance budget unit");
    }
    if (refs.gate < 0 && !refs.coordinates.empty()) refs.log_odds = bt::budget::kInf;
    out->prior.total_shape += unit.alpha;
    out->prior.units.push_back(std::move(unit));
    out->units.push_back(std::move(refs));
  }
  const auto coefficients = [&](SEXP value) {
    const auto at = read_int_vec(list_field(value, "at"), "coefficient.at");
    const auto column = read_int_vec(list_field(value, "column"), "coefficient.column");
    const auto factor = read_double_vec(list_field(value, "factor"), "coefficient.factor");
    const auto raw = read_int_vec(list_field(value, "raw"), "coefficient.raw");
    const auto link = read_int_vec(list_field(value, "link"), "coefficient.link");
    if (column.size() != at.size() || factor.size() != at.size() || raw.size() != at.size() || link.size() != at.size()) throw std::runtime_error("Invalid coefficients");
    std::vector<bt::CoefficientRef> refs;
    for (std::size_t i = 0; i < at.size(); ++i) {
      if (at[i] < 1 || at[i] > entries || column[i] < 1 || factor[i] == 0.0 || link[i] < 0 || link[i] > 3) throw std::runtime_error("Invalid coefficient");
      refs.push_back({at[i] - 1, static_cast<std::size_t>(column[i] - 1), factor[i], raw[i] != 0, static_cast<bt::CoefficientRef::Link>(link[i])});
    }
    return refs;
  };
  out->direct = coefficients(list_field(x, "direct"));
  SEXP spreads = list_field(x, "spreads");
  for (R_xlen_t j = 0; j < Rf_xlength(spreads); ++j) {
    SEXP u = VECTOR_ELT(spreads, j);
    bt::SpreadRef spread;
    spread.position = position(list_field(u, "at"), "spread.at");
    spread.power = require_double(list_field(u, "power"), "spread.power");
    spread.factor = require_double(list_field(u, "factor"), "spread.factor");
    spread.raw = require_bool(list_field(u, "raw"), "spread.raw");
    for (int c : read_int_vec(list_field(u, "loadings"), "spread.loadings")) {
      if (c < 1) throw std::runtime_error("Invalid loading of a random effect");
      spread.loadings.push_back(static_cast<std::size_t>(c - 1));
    }
    SEXP gate = list_field(u, "gate");
    if (Rf_xlength(gate)) spread.gate.push_back(bt::resolve_node_ref(bm, CHAR(STRING_ELT(gate, 0))));
    if (spread.position < 0 || spread.power == 0.0 || !(spread.factor > 0.0) || spread.loadings.empty()) {
      throw std::runtime_error("Invalid SD of a random effect");
    }
    out->spreads.push_back(std::move(spread));
  }
  const int predictor = require_int(list_field(x, "predictor"), "budget.predictor");
  SEXP correlations = list_field(x, "correlations");
  for (R_xlen_t j = 0; j < Rf_xlength(correlations); ++j) {
    SEXP u = VECTOR_ELT(correlations, j);
    bt::CorrelationRef own;
    own.position = position(list_field(u, "at"), "correlation.at");
    own.size = static_cast<std::size_t>(require_int(list_field(u, "size"), "correlation.size"));
    own.unit = require_int(list_field(u, "unit"), "correlation.unit") - 1;
    for (int c : read_int_vec(list_field(u, "loadings"), "correlation.loadings")) {
      if (c < 1) throw std::runtime_error("Invalid loading of a correlation");
      own.loadings.push_back(static_cast<std::size_t>(c - 1));
    }
    for (int c : read_int_vec(list_field(u, "spreads"), "correlation.spreads")) {
      if (c < 1 || static_cast<std::size_t>(c) > out->spreads.size()) throw std::runtime_error("Invalid SD of a correlation");
      own.spreads.push_back(static_cast<std::size_t>(c - 1));
    }
    if (own.position < 0 || own.size < 2 || own.loadings.size() != own.size*(own.size + 1)/2 ||
        own.unit >= static_cast<int>(out->units.size()) || (out->sd >= 0 && predictor < 1 && (own.unit < 0) == own.spreads.empty())) {
      throw std::runtime_error("Invalid correlation of random effects");
    }
    out->correlations.push_back(std::move(own));
  }
  SEXP normal = list_field(x, "normal"), columns = list_field(normal, "columns");
  bt::NormalRefs& refs = out->normal_refs;
  refs.columns = coefficients(columns);
  const std::size_t p = refs.columns.size();
  const auto sd = read_double_vec(list_field(columns, "sd"), "normal.sd");
  const auto mean = read_double_vec(list_field(columns, "mean"), "normal.mean");
  const auto innovation = read_int_vec(list_field(columns, "innovation"), "normal.innovation");
  if (sd.size() != p || mean.size() != p || innovation.size() != p) throw std::runtime_error("Invalid normal coefficients");
  for (std::size_t i = 0; i < p; ++i) {
    if (!(sd[i] >= 0.0)) throw std::runtime_error("Invalid prior SD of a coefficient");
    // A flat prior has no precision.
    const double base = sd[i] > 0.0 ? sd[i]*std::abs(refs.columns[i].factor) : bt::budget::kInf;
    out->normal.columns.push_back({refs.columns[i].column, base, mean[i]*refs.columns[i].factor,
                                   refs.columns[i].raw});
    refs.innovation.push_back(innovation[i] != 0);
  }
  const auto members = [&](SEXP value) {
    std::vector<std::size_t> out;
    for (int c : read_int_vec(value, "normal.members")) {
      if (c < 1 || static_cast<std::size_t>(c) > p) throw std::runtime_error("Invalid normal coefficient");
      out.push_back(static_cast<std::size_t>(c - 1));
    }
    if (out.empty()) throw std::runtime_error("Missing normal coefficients");
    return out;
  };
  SEXP groups = list_field(normal, "units"), scales = list_field(normal, "scales");
  for (R_xlen_t j = 0; j < Rf_xlength(groups); ++j) {
    SEXP u = VECTOR_ELT(groups, j);
    bt::NormalRefs::Unit unit;
    unit.gate = position(list_field(u, "gate_at"), "normal.gate_at");
    unit.table_bit = require_int(list_field(u, "table_bit"), "normal.table_bit") - 1;
    unit.log_odds = unit.gate < 0 ? bt::budget::kInf : require_double(list_field(u, "log_odds"), "normal.log_odds");
    if (unit.table_bit >= static_cast<int>(out->table_gates.size())) throw std::runtime_error("Invalid gate of a coefficient");
    out->normal.units.push_back({members(list_field(u, "columns")), unit.gate >= 0});
    refs.units.push_back(unit);
  }
  std::vector<std::size_t> varied;   // coefficients whose variances are parts of the budget
  for (R_xlen_t k = 0; k < Rf_xlength(scales); ++k) {
    SEXP u = VECTOR_ELT(scales, k);
    bt::NormalRefs::Scale scale;
    scale.position = position(list_field(u, "at"), "normal.scale");
    scale.power = require_double(list_field(u, "power"), "normal.power");
    scale.unit = require_int(list_field(u, "unit"), "normal.unit") - 1;
    scale.random = require_bool(list_field(u, "random"), "normal.random");
    bt::normal::Scale own;
    own.columns = members(list_field(u, "columns"));
    own.df = require_double(list_field(u, "df"), "normal.df");
    own.laplace = require_bool(list_field(u, "laplace"), "normal.laplace");
    if (scale.power == 0.0 || (own.df > 0.0) + own.laplace + (scale.position >= 0) + (scale.unit >= 0) != 1 ||
        (own.latent() && own.columns.size() != 1)) {
      throw std::runtime_error("Invalid scale of a coefficient");
    }
    if (scale.unit >= 0) {
      if (static_cast<std::size_t>(scale.unit) >= out->units.size()) throw std::runtime_error("Invalid scale of a coefficient");
      bt::BudgetUnitRefs& half = out->units[scale.unit];
      bt::budget::Unit& unit = out->prior.units[scale.unit];
      int& cell = scale.random ? half.random_cell : half.cell;
      int& term = scale.random ? half.random_term : half.term;
      if (cell >= 0 || (scale.random ? !unit.random || !half.loadings.empty() || half.random_always || !half.random_gates.empty() :
                                       !unit.fixed || !half.coordinates.empty())) {
        throw std::runtime_error("Invalid scale of a coefficient");
      }
      cell = static_cast<int>(k);
      for (std::size_t i = 0; i < out->normal.units.size(); ++i) {
        const std::vector<std::size_t>& group = out->normal.units[i].columns;
        if (std::all_of(own.columns.begin(), own.columns.end(), [&group](std::size_t c) { return std::find(group.begin(), group.end(), c) != group.end(); })) {
          term = static_cast<int>(i);
        }
      }
      if (term < 0) throw std::runtime_error("Invalid scale of a coefficient");
      std::vector<std::size_t>& at = scale.random ? unit.random_columns : unit.columns;
      at.clear();
      for (std::size_t c : own.columns) at.push_back(out->normal.columns[c].at);
      varied.insert(varied.end(), own.columns.begin(), own.columns.end());
    }
    out->normal.scales.push_back(std::move(own));
    refs.scales.push_back(scale);
  }
  if (!varied.empty()) {
    bt::normal::Scale own;
    own.columns = varied;
    out->normal.scales.push_back(std::move(own));
    refs.scales.emplace_back();
    refs.scales.back().common = true;
  }
  out->normal.gram = read_double_vec(list_field(normal, "gram"), "normal.gram");
  if (!out->normal.gram.empty() && out->normal.gram.size() != p*p) throw std::runtime_error("Invalid Gram matrix");
  const bool empty = out->units.empty() && !p && out->direct.empty() && out->spreads.empty() && out->sd < 0;
  out->latent = position(list_field(x, "latent"), "budget.latent");
  out->shape = position(list_field(x, "shape"), "budget.shape");
  if (predictor > 0) {
    if (out->latent >= 0 || out->shape >= 0) throw std::runtime_error("Invalid linear predictor");
    const std::string own = std::to_string(predictor);
    out->predictor = static_cast<std::size_t>(predictor);
    out->effects = position(list_field(x, "effects"), "budget.effects");
    for (int at : read_int_vec(list_field(x, "thresholds"), "budget.thresholds")) {
      if (at < 1 || at > entries) throw std::runtime_error("Invalid threshold");
      out->thresholds.push_back(at - 1);
    }
    SEXP positive = list_field(x, "positive");
    const auto positive_at = read_int_vec(list_field(positive, "at"), "positive.at"), scalar = read_int_vec(list_field(positive, "scalar"), "positive.scalar");
    const auto power = read_double_vec(list_field(positive, "power"), "positive.power");
    if (scalar.size() != positive_at.size() || power.size() != positive_at.size()) throw std::runtime_error("Invalid parameter of the likelihood");
    for (std::size_t j = 0; j < power.size(); ++j) {
      if (positive_at[j] < 1 || positive_at[j] > entries || scalar[j] < 1 || power[j] == 0.0) throw std::runtime_error("Invalid parameter of the likelihood");
      out->positive.push_back({positive_at[j] - 1, static_cast<std::size_t>(scalar[j]), power[j]});
    }
    if (empty && out->effects < 0 && out->thresholds.empty() && out->positive.empty()) throw std::runtime_error("Empty joint sampler");
    for (int at : read_int_vec(list_field(x, "gates"), "budget.gates")) {
      if (at < 1 || at > entries) throw std::runtime_error("Invalid gate of a random effect");
      out->gates.push_back(at - 1);
    }
    out->rows = bt::resolve_node_ref(bm, "btRows" + own + "[]");
    out->beta = bt::resolve_node_ref(bm, "btBeta" + own + "[]");
    out->loading = bt::resolve_node_ref(bm, "btLoading" + own + "[]");
    out->data = bt::resolve_node_ref(bm, "btData[]");
    out->linear = bt::resolve_node_ref(bm, "btEta[]");
    out->scalar = bt::resolve_node_ref(bm, "btScalar[]");
    return out;
  }
  if (empty) throw std::runtime_error("Empty joint sampler");
  out->plan = bt::resolve_node_ref(bm, "btPlan[]");
  if (out->latent >= 0) {
    out->joint_beta = require_bool(list_field(x, "joint"), "budget.joint");
    SEXP parts = list_field(x, "components");
    if (parts != R_NilValue) {
      auto& own = out->components;
      own.unit = require_int(list_field(parts, "unit"), "components.unit") - 1;
      own.scale = require_double(list_field(parts, "scale"), "components.scale");
      own.exchange = require_bool(list_field(parts, "exchange"), "components.exchange");
      if (own.unit < 0 || static_cast<std::size_t>(own.unit) >= out->units.size() || !(own.scale > 0.) ||
          out->prior.redistribute || !out->table.empty() || out->sweeps != 1) {
        throw std::runtime_error("Invalid random variance unit");
      }
      const auto coordinates = [&](const char* name, std::vector<int>& dest) {
        for (int at : read_int_vec(list_field(parts, name), name)) {
          if (at < 1 || at > out->latent) throw std::runtime_error("Invalid random variance coordinate");
          dest.push_back(at - 1);
        }
      };
      coordinates("sticks", own.sticks);
      coordinates("gates", own.gates);
    }
    out->rows = bt::resolve_node_ref(bm, "btRows[]");
    out->shape_value = bt::resolve_node_ref(bm, "btShape");
  } else if (out->shape >= 0) {
    throw std::runtime_error("Only a likelihood with latent variables has a shape");
  }
  out->beta = bt::resolve_node_ref(bm, "btBeta[]");
  out->state = bt::resolve_node_ref(bm, "btState[]");
  out->scale = bt::resolve_node_ref(bm, "btScale");
  out->loading = bt::resolve_node_ref(bm, "btLoading[]");
  return out;
}

std::shared_ptr<bt::JumpPlanData::Clusters> parse_jump_clusters(SEXP x, jags::BUGSModel& bm) {
  auto out = std::make_shared<bt::JumpPlanData::Clusters>();
  auto ref = [&](const char* key) { return bt::resolve_node_ref(bm, require_string(list_field(x, key), key)); };
  for (const auto& node : read_string_vec(list_field(x, "innovations"), "cluster.innovations"))
    out->innovations.push_back(bt::resolve_stochastic_target(bm, node));
  for (const auto& node : read_string_vec(list_field(x, "weights"), "cluster.weights"))
    out->weights.push_back(bt::resolve_node_ref(bm, node));
  out->group = read_int_vec(list_field(x, "group"), "cluster.group");
  out->labels = read_int_vec(list_field(x, "labels"), "cluster.labels");
  out->y = read_double_vec(list_field(x, "y"), "cluster.y");
  out->se = read_double_vec(list_field(x, "se"), "cluster.se");
  out->cuts = read_double_vec(list_field(x, "cuts"), "cluster.cuts");
  out->sign = require_double(list_field(x, "sign"), "cluster.sign");
  out->mean = ref("mean");
  out->precision = ref("precision");
  out->loading = ref("loading");
  out->branch = ref("branch");
  const std::size_t n = out->y.size();
  if (!n || out->group.size() != n || out->se.size() != n || out->mean.len != n || out->precision.len != n ||
      out->loading.len != 1 || out->branch.len != 1 || out->labels.size() != out->weights.size() ||
      std::abs(out->sign) != 1.0 || *std::min_element(out->se.begin(), out->se.end()) <= 0.0)
    throw std::runtime_error("Invalid clustered jump data");
  for (int& group : out->group) {
    if (group < 1 || static_cast<std::size_t>(group) > out->innovations.size())
      throw std::runtime_error("Invalid group of a clustered jump");
    --group;
  }
  for (const auto& weight : out->weights) if (weight.len != out->cuts.size() + 1)
    throw std::runtime_error("Clustered jumps need one weight per interval");
  return out;
}

std::shared_ptr<bt::AveragePlan> parse_average(SEXP x, jags::BUGSModel& bm) {
  using Plan = bt::AveragePlan;
  auto plan = std::make_shared<Plan>();
  const std::string type = require_string(list_field(x, "type"), "average.type");
  if (type == "fixed") plan->type = Plan::FixedCorrelation;
  else if (type == "correlation") plan->type = Plan::FreeCorrelation;
  else if (type == "nested") plan->type = Plan::Nested;
  else if (type == "cluster") plan->type = Plan::Cluster;
  else if (type == "split") plan->type = Plan::SplitCluster;
  else if (type == "diagonal") plan->type = Plan::Diagonal;
  else throw std::runtime_error("Unknown Gaussian average covariance");
  for (const auto& name : read_string_vec(list_field(x, "nodes"), "average.nodes")) {
    plan->nodes.push_back(bt::resolve_stochastic_target(bm, name));
  }
  plan->gates = read_int_vec(list_field(x, "gates"), "average.gates");
  plan->group = read_int_vec(list_field(x, "group"), "average.group");
  plan->second = read_int_vec(list_field(x, "second"), "average.second");
  plan->design = read_double_vec(list_field(x, "design"), "average.design");
  plan->variance = read_double_vec(list_field(x, "variance"), "average.variance");
  plan->diagonal = read_double_vec(list_field(x, "diagonal"), "average.diagonal");
  for (const auto& name : read_string_vec(list_field(x, "sticks"), "average.sticks")) {
    plan->sticks.push_back(bt::resolve_node_ref(bm, name));
  }
  SEXP component = list_field(x, "component");
  if (component != R_NilValue) {
    auto node = [&](const char* key) { return bt::resolve_node_ref(bm, require_string(list_field(component, key), key)); };
    plan->mean = node("mean");
    plan->precision = node("precision");
    plan->observed = read_double_vec(list_field(component, "observed"), "average.observed");
    for (const auto& name : read_string_vec(list_field(component, "weights"), "average.weights")) {
      plan->weight.push_back(bt::resolve_node_ref(bm, name));
    }
  }
  return plan;
}

std::shared_ptr<bt::JumpPlanData> parse_jumps(SEXP x, jags::BUGSModel& bm) {
  auto out = std::make_shared<bt::JumpPlanData>();
  SEXP cluster = list_field(x, "cluster");
  if (cluster != R_NilValue) out->clusters = parse_jump_clusters(cluster, bm);
  for (const std::string& node : read_string_vec(list_field(x, "switches"), "jumps.switches")) {
    out->switches.push_back(bt::resolve_stochastic_target(bm, node));
  }
  const std::vector<std::string> nodes = read_string_vec(list_field(x, "nodes"), "jumps.nodes");
  const std::vector<double> scales = read_double_vec(list_field(x, "scales"), "jumps.scales");
  const std::vector<int> owners = read_int_vec(list_field(x, "owners"), "jumps.owners");
  SEXP levels = list_field(x, "levels");
  if (scales.size() != nodes.size() || owners.size() != nodes.size() || TYPEOF(levels) != VECSXP ||
      static_cast<std::size_t>(Rf_xlength(levels)) != nodes.size()) throw std::runtime_error("Invalid parameters of the jumps");
  for (std::size_t j = 0; j < nodes.size(); ++j) {
    bt::JumpPlanData::Coordinate own;
    own.node = bt::resolve_stochastic_target(bm, nodes[j]);
    own.scale = scales[j];
    own.owner = owners[j];
    if (own.owner >= 0) own.levels = read_int_vec(VECTOR_ELT(levels, static_cast<R_xlen_t>(j)), "jumps.levels");
    if (own.owner >= static_cast<int>(out->switches.size()) || !(own.scale > 0.0)) throw std::runtime_error("Invalid parameters of the jumps");
    out->coordinates.push_back(std::move(own));
  }
  return out;
}

std::shared_ptr<bt::EffectPlanData> parse_effects(SEXP x, jags::BUGSModel& bm) {
  auto targets = [&](SEXP nodes, const char* what) {
    std::vector<jags::StochasticNode*> out;
    for (const std::string& node : read_string_vec(nodes, what)) out.push_back(bt::resolve_stochastic_target(bm, node));
    return out;
  };
  auto out = std::make_shared<bt::EffectPlanData>();
  out->coefficients = targets(list_field(x, "coefficients"), "effects.coefficients");
  out->gates = targets(list_field(x, "gates"), "effects.gates");
  SEXP scale = list_field(x, "scale");
  if (scale != R_NilValue) {
    bt::VarianceTree& tree = out->scale;
    tree.root = bt::resolve_stochastic_target(bm, require_string(list_field(scale, "root"), "effects.root"));
    tree.shares = targets(list_field(scale, "shares"), "effects.shares");
    tree.paths = read_int_vec(list_field(scale, "paths"), "effects.paths");
    tree.leaves = static_cast<std::size_t>(require_int(list_field(scale, "leaves"), "effects.leaves"));
    out->leaf_gates = targets(list_field(scale, "gates"), "effects.gates");
    out->leaf_free = read_int_vec(list_field(scale, "free"), "effects.free");
    if (out->leaf_free.size() != out->leaf_gates.size()) throw std::runtime_error("Invalid indicators of the joint moves");
    if (!tree.leaves || tree.paths.size() != tree.leaves*tree.shares.size() || (!out->leaf_gates.empty() && out->leaf_gates.size() != tree.leaves)) {
      throw std::runtime_error("Invalid shares of the joint moves");
    }
  }
  SEXP working = list_field(x, "working");
  if (working != R_NilValue) {
    out->y = read_double_vec(list_field(working, "y"), "effects.y");
    out->mean = bt::resolve_node_ref(bm, require_string(list_field(working, "mean"), "effects.mean"));
    out->precision = bt::resolve_node_ref(bm, require_string(list_field(working, "precision"), "effects.precision"));
    if (out->mean.len != out->y.size() || out->precision.len != out->y.size()) throw std::runtime_error("Invalid working model of the joint moves");
  }
  SEXP blocks = list_field(x, "blocks");
  for (R_xlen_t b = 0; b < Rf_xlength(blocks); ++b) {
    SEXP own = VECTOR_ELT(blocks, b);
    bt::EffectBlock block;
    block.innovations = targets(list_field(own, "innovations"), "effects.innovations");
    block.size = static_cast<std::size_t>(require_int(list_field(own, "size"), "effects.size"));
    if (!block.size || block.innovations.empty() || block.innovations.size() % block.size) {
      throw std::runtime_error("Invalid innovations of the joint moves");
    }
    block.groups = block.innovations.size()/block.size;
    block.covariance = targets(list_field(own, "covariance"), "effects.covariance");
    block.loading = bt::resolve_node_ref(bm, require_string(list_field(own, "loading"), "effects.loading"));
    SEXP factor = list_field(own, "factor");
    if (factor != R_NilValue) block.factor = bt::resolve_node_ref(bm, require_string(factor, "effects.factor"));
    if (block.loading.len != 1 || (block.factor.empty() ? block.size != 1 : block.factor.len != block.size*(block.size + 1)/2)) {
      throw std::runtime_error("Invalid covariance factor of the joint moves");
    }
    SEXP observed = list_field(own, "observed");
    if (static_cast<std::size_t>(Rf_xlength(observed)) != block.groups) throw std::runtime_error("Invalid groups of the joint moves");
    for (std::size_t g = 0; g < block.groups; ++g) {
      block.observed.push_back(read_int_vec(VECTOR_ELT(observed, static_cast<R_xlen_t>(g)), "effects.observed"));
      const std::vector<int>& seen = block.observed.back();
      for (std::size_t k = 0; k < seen.size(); ++k) {
        if (seen[k] < 0 || static_cast<std::size_t>(seen[k]) >= block.size || (k && seen[k] <= seen[k - 1])) {
          throw std::runtime_error("Invalid groups of the joint moves");
        }
      }
    }
    block.leaf = require_int(list_field(own, "leaf"), "effects.leaf");
    if (block.leaf < -1 || block.leaf >= static_cast<int>(out->scale.leaves)) throw std::runtime_error("Invalid shares of the joint moves");
    block.rows = read_int_vec(list_field(own, "rows"), "effects.rows");
    for (int g : block.rows) if (g < 0 || static_cast<std::size_t>(g) >= block.groups) throw std::runtime_error("Invalid groups of the joint moves");
    block.design = read_double_vec(list_field(own, "design"), "effects.design");
    if (block.design.size() != (block.size == 1 ? block.rows.size() : 0) || (!out->y.empty() && block.rows.size() != out->y.size())) throw std::runtime_error("Invalid groups of the joint moves");
    block.group_factor = read_double_vec(list_field(own, "group_factor"), "effects.group_factor");
    if (!block.group_factor.empty() && block.group_factor.size() != block.groups) throw std::runtime_error("Invalid groups of the joint moves");
    SEXP units = list_field(own, "units");
    for (R_xlen_t k = 0; k < Rf_xlength(units); ++k) {
      SEXP one = VECTOR_ELT(units, k);
      bt::EffectBlock::Unit unit;
      unit.gate = require_int(list_field(one, "gate"), "effects.gate");
      unit.whole = Rf_asLogical(list_field(one, "whole")) == TRUE;
      unit.columns = read_int_vec(list_field(one, "columns"), "effects.columns");
      unit.combination = read_double_vec(list_field(one, "combination"), "effects.combination");
      unit.weights = read_double_vec(list_field(one, "weights"), "effects.weights");
      const std::size_t n = unit.columns.size(), directions = unit.weights.size()/block.innovations.size();
      bool valid = n && directions && unit.weights.size() == directions*block.innovations.size() &&
          unit.combination.size() == n*directions && unit.gate >= -1 && unit.gate < static_cast<int>(out->gates.size()) &&
          (!unit.whole || (unit.gate >= 0 && directions == n));
      for (int j : unit.columns) valid = valid && j >= 0 && static_cast<std::size_t>(j) < out->coefficients.size();
      if (!valid) throw std::runtime_error("Invalid fixed effects of the joint moves");
      block.units.push_back(std::move(unit));
    }
    out->blocks.push_back(std::move(block));
  }
  SEXP pairs = list_field(x, "pairs");
  for (R_xlen_t k = 0; k < Rf_xlength(pairs); ++k) {
    SEXP own = VECTOR_ELT(pairs, k);
    const std::vector<int> at = read_int_vec(list_field(own, "blocks"), "effects.pair");
    const std::vector<std::string> gates = read_string_vec(list_field(own, "gates"), "effects.gates");
    const std::vector<int> free = read_int_vec(list_field(own, "free"), "effects.free");
    bt::EffectPair pair;
    pair.left = read_double_vec(list_field(own, "left"), "effects.left");
    pair.size = read_double_vec(list_field(own, "size"), "effects.size");
    pair.right = read_double_vec(list_field(own, "right"), "effects.right");
    pair.same = Rf_asLogical(list_field(own, "same")) == TRUE;
    const std::size_t sets = pair.size.size();
    if (at.size() != 2 || gates.size() != 2 || free.size() != 2 || !sets) throw std::runtime_error("Invalid pair of the joint moves");
    for (int side = 0; side < 2; ++side) {
      if (at[side] < 1 || static_cast<std::size_t>(at[side]) > out->blocks.size()) throw std::runtime_error("Invalid pair of the joint moves");
      pair.blocks[side] = static_cast<std::size_t>(at[side] - 1);
      const bt::EffectBlock& block = out->blocks[pair.blocks[side]];
      SEXP rests = list_field(own, "rest");
      SEXP rest = Rf_isNull(rests) ? R_NilValue : VECTOR_ELT(rests, side);
      if (rest != R_NilValue) {
        bt::EffectPair::Rest& kept = pair.rest[side];
        kept.along = read_double_vec(list_field(rest, "along"), "effects.rest");
        kept.set = read_int_vec(list_field(rest, "set"), "effects.rest");
        kept.basis = read_double_vec(list_field(rest, "basis"), "effects.rest");
        kept.effect = read_double_vec(list_field(rest, "effect"), "effects.rest");
        const bool independent = !kept.along.empty();
        if (independent ? kept.along.size() != block.groups || kept.set.size() != block.groups || block.group_factor.size() != block.groups
                        : kept.basis.size() + sets*block.groups != block.groups*block.groups || kept.effect.size() != kept.basis.size()) {
          throw std::runtime_error("Invalid pair of the joint moves");
        }
        for (int set : kept.set) if (set < 0 || static_cast<std::size_t>(set) >= sets) throw std::runtime_error("Invalid pair of the joint moves");
      }
      if (block.size != 1 || (side ? pair.right : pair.left).size() != sets*block.groups || block.leaf < 0 ||
          (pair.same && block.groups != sets)) {
        throw std::runtime_error("Invalid pair of the joint moves");
      }
      if (!gates[side].empty()) pair.gates[side] = bt::resolve_stochastic_target(bm, gates[side]);
      pair.free[side] = pair.gates[side] && free[side];
    }
    out->pairs.push_back(std::move(pair));
  }
  return out;
}

bt::ResolvedPlan parse_sampler_plan(SEXP s_plan, jags::BUGSModel& bm) {
  if (TYPEOF(s_plan) != VECSXP) throw std::runtime_error("Invalid sampler plan specification");
  const int version = require_int(list_field(s_plan, "version"), "plan.version");
  if (version != 2) throw std::runtime_error("Unsupported sampler plan schema version");
  SEXP s_groups = list_field(s_plan, "groups");
  if (TYPEOF(s_groups) != VECSXP) throw std::runtime_error("Missing sampler plan groups");

  const auto informative = bt::compute_informative_nodes(bm);
  bt::ResolvedPlan plan;
  const R_xlen_t n_groups = XLENGTH(s_groups);
  plan.groups.reserve(static_cast<std::size_t>(n_groups));
  std::unordered_set<const jags::StochasticNode*> claimed;

  for (R_xlen_t g = 0; g < n_groups; ++g) {
    SEXP sg = VECTOR_ELT(s_groups, g);
    bt::ResolvedGroup grp;
    grp.group_id = require_int(list_field(sg, "group_id"), "group.group_id");
    const int mid = require_int(list_field(sg, "method_id"), "group.method_id");
    if (mid < 1 || mid > 16) throw std::runtime_error("Invalid sampler method_id");
    grp.method = static_cast<bt::SamplerMethod>(mid);
    grp.ns_prefix = require_string(list_field(sg, "ns_prefix"), "group.ns_prefix");
    grp.coarse = require_bool(list_field(sg, "coarse"), "group.coarse");
    SEXP exchange = list_field(sg, "exchange");
    if (exchange != R_NilValue) grp.exchange = require_bool(exchange, "group.exchange");
    if (grp.exchange && !grp.coarse) throw std::runtime_error("Exchange requires a surrogate proposal");
    grp.readout = require_bool(list_field(sg, "readout"), "group.readout");
    grp.min_acceptance = require_double(list_field(sg, "min_acceptance"), "group.min_acceptance");
    const auto grid = read_double_vec(list_field(sg, "grid"), "group.grid");
    if (grid.size() != 3 || grid[0] < 0 || grid[1] < 0 || grid[2] < 0) {
      throw std::runtime_error("Invalid sampler coarse grid");
    }
    grp.grid_mean = grid[0];
    grp.grid_var = grid[1];
    grp.grid_log_weight = grid[2];
    grp.max_rules = require_int(list_field(sg, "rules"), "group.rules");
    if (grp.max_rules < 3) throw std::runtime_error("Invalid sampler max rules");
    SEXP s_ssm = list_field(sg, "scale_share_mode");
    grp.scale_share_mode = (s_ssm != R_NilValue) ? require_int(s_ssm, "group.scale_share_mode") : -1;
    if (grp.scale_share_mode < -1 || grp.scale_share_mode > 2) {
      throw std::runtime_error("Invalid sampler scale_share_mode");
    }
    grp.prior_probs = read_double_vec(list_field(sg, "prior_probs"), "group.prior_probs");

    SEXP s_entries = list_field(sg, "entries");
    if (TYPEOF(s_entries) != VECSXP || XLENGTH(s_entries) == 0) {
      throw std::runtime_error("Sampler group requires at least one entry");
    }
    const R_xlen_t n_ent = XLENGTH(s_entries);
    grp.entries.reserve(static_cast<std::size_t>(n_ent));
    int n_inf = 0;
    for (R_xlen_t k = 0; k < n_ent; ++k) {
      SEXP se = VECTOR_ELT(s_entries, k);
      bt::ResolvedEntry e;
      const std::string node_expr = require_string(list_field(se, "node"), "entry.node");
      e.node = bt::resolve_stochastic_target(bm, node_expr);
      if (!claimed.insert(e.node).second) {
        throw std::runtime_error("Duplicate stochastic target in sampler plan: " + node_expr);
      }
      if (informative.count(e.node)) ++n_inf;

      SEXP s_gate = list_field(se, "gate");
      if (s_gate != R_NilValue) {
        e.gate = bt::resolve_scalar_node(bm, require_string(s_gate, "entry.gate"));
      }
      e.active_levels = read_int_vec(list_field(se, "active"), "entry.active");
      if (!e.active_levels.empty() && !e.gate) {
        throw std::runtime_error("Active levels require a declared gate node");
      }
      e.site_id = require_int(list_field(se, "site_id"), "entry.site_id");
      const int rid = require_int(list_field(se, "role_id"), "entry.role_id");
      if (rid < 1 || rid > 9) throw std::runtime_error("Invalid sampler role_id");
      e.role = static_cast<bt::SamplerRole>(rid);
      e.levels = require_int(list_field(se, "levels"), "entry.levels");
      if (e.levels < 0 || e.levels == 1) {
        throw std::runtime_error("Sampler levels must be 0 or at least 2");
      }
      e.scale = require_double(list_field(se, "scale"), "entry.scale");
      if (!(e.scale > 0.0)) throw std::runtime_error("Sampler scale must be positive");
      e.shift = require_double(list_field(se, "shift"), "entry.shift");
      e.inactive_likelihood_invariant = require_bool(
          list_field(se, "inactive_likelihood_invariant"), "entry.inactive_likelihood_invariant");

      SEXP s_tr = list_field(se, "transport");
      if (s_tr != R_NilValue) {
        const auto tr = read_double_vec(s_tr, "entry.transport");
        if (tr.size() != 3 || !(tr[1] > 0.0) || tr[2] < 1.0 || tr[2] != std::floor(tr[2])) {
          throw std::runtime_error("Invalid transport coefficient declaration");
        }
        e.transport.active = true;
        e.transport.mean = tr[0];
        e.transport.sd = tr[1];
        e.transport.col = static_cast<int>(tr[2]);
      }

      SEXP s_orb = list_field(se, "orbit");
      if (s_orb != R_NilValue) {
        e.orbit.is_root = require_bool(list_field(s_orb, "is_root"), "entry.orbit.is_root");
        if (e.orbit.is_root) {
          e.orbit.a = require_double(list_field(s_orb, "a"), "entry.orbit.a");
          e.orbit.b = require_double(list_field(s_orb, "b"), "entry.orbit.b");
          if (!(e.orbit.a > 0.0) || !(e.orbit.b > 0.0)) throw std::runtime_error("Invalid orbit root beta");
        } else {
          e.orbit.alpha = require_double(list_field(s_orb, "alpha"), "entry.orbit.alpha");
          if (!(e.orbit.alpha > 0.0)) throw std::runtime_error("Invalid orbit amount alpha");
        }
      }

      SEXP s_wc = list_field(se, "working");
      if (s_wc != R_NilValue) {
        e.working = parse_working_chart(s_wc, bm);
      }

      grp.entries.push_back(std::move(e));
    }

    if (grp.method == bt::SamplerMethod::kReadout || grp.readout) {
      if (grp.entries.size() != 1 || grp.entries[0].levels < 2 || grp.entries[0].node->length() != 1) {
        throw std::runtime_error("FiniteReadout requires exactly one scalar finite target");
      }
    }

    SEXP s_auto = list_field(sg, "auto_split");
    const bool auto_split = (s_auto != R_NilValue) ? require_bool(s_auto, "group.auto_split") : false;

    if (n_inf == 0) {
      grp.prior_only = true;
    } else if (n_inf != static_cast<int>(n_ent)) {
      if (auto_split && grp.method == bt::SamplerMethod::kFactor) {
        bt::ResolvedGroup po_grp = grp;
        po_grp.prior_only = true;
        po_grp.entries.clear();
        std::vector<bt::ResolvedEntry> inf_entries;
        for (auto& ent : grp.entries) {
          if (informative.count(ent.node)) {
            inf_entries.push_back(std::move(ent));
          } else {
            po_grp.entries.push_back(std::move(ent));
          }
        }
        grp.entries = std::move(inf_entries);
        plan.groups.push_back(std::move(grp));
        if (!po_grp.entries.empty()) plan.groups.push_back(std::move(po_grp));
        continue;
      }
      throw std::runtime_error("A sampler group mixes informative and prior-only targets");
    }

    SEXP s_gauss = list_field(sg, "gaussian");
    if (s_gauss != R_NilValue && !grp.prior_only) {
      auto gp = std::make_shared<bt::GaussianPlanData>();
      gp->y = read_double_vec(list_field(s_gauss, "y"), "gaussian.y");
      gp->X = read_double_vec(list_field(s_gauss, "X"), "gaussian.X");
      gp->fixed_offset = read_double_vec(list_field(s_gauss, "fixed_offset"), "gaussian.fixed_offset");
      gp->mean = read_double_vec(list_field(s_gauss, "mean"), "gaussian.mean");
      gp->sd = read_double_vec(list_field(s_gauss, "sd"), "gaussian.sd");
      gp->group = read_int_vec(list_field(s_gauss, "group"), "gaussian.group");
      gp->inclusion = read_double_vec(list_field(s_gauss, "inclusion"), "gaussian.inclusion");
      gp->n = gp->y.size();
      gp->p = gp->mean.size();
      gp->m = gp->inclusion.size();
      if (gp->n == 0 || gp->p == 0 || gp->X.size() != gp->n * gp->p ||
          gp->fixed_offset.size() != gp->n || gp->sd.size() != gp->p || gp->group.size() != gp->p) {
        throw std::runtime_error("Invalid GaussianJoint plan dimensions");
      }
      gp->prec_ref = bt::resolve_node_ref(bm, require_string(list_field(s_gauss, "prec"), "gaussian.prec"));
      if (gp->prec_ref.len != gp->n) throw std::runtime_error("Mismatched GaussianJoint precision length");
      SEXP s_off = list_field(s_gauss, "offset_node");
      if (s_off != R_NilValue) {
        gp->offset_ref = bt::resolve_node_ref(bm, require_string(s_off, "gaussian.offset_node"));
        if (gp->offset_ref.len != gp->n) throw std::runtime_error("Mismatched GaussianJoint offset length");
      }
      gp->clustered = require_bool(list_field(s_gauss, "clustered"), "gaussian.clustered");
      if (gp->clustered) {
        gp->loading_ref = bt::resolve_node_ref(bm, require_string(list_field(s_gauss, "loading"), "gaussian.loading"));
        gp->membership = read_double_vec(list_field(s_gauss, "membership"), "gaussian.membership");
        if ((gp->loading_ref.len != 1 && gp->loading_ref.len != gp->n) ||
            gp->membership.size() != gp->n) {
          throw std::runtime_error("Mismatched GaussianJoint cluster loading/membership");
        }
      }
      SEXP s_var = list_field(s_gauss, "variance"), s_slope = list_field(s_gauss, "slope");
      if (s_var != R_NilValue) gp->variance = read_double_vec(s_var, "gaussian.variance");
      if (s_slope != R_NilValue) gp->slope = read_double_vec(s_slope, "gaussian.slope");
      if ((!gp->variance.empty() && gp->variance.size() != gp->n) ||
          (!gp->slope.empty() && gp->slope.size() != gp->n) ||
          (gp->clustered && !gp->variance.empty())) {
        throw std::runtime_error("Mismatched GaussianJoint variances or slope");
      }
      grp.gaussian = std::move(gp);
    }

    if (grp.method == bt::SamplerMethod::kComponents) {
      auto tree = std::make_shared<bt::VarianceTree>();
      tree->root = grp.entries.front().node;
      for (std::size_t k = 1; k < grp.entries.size(); ++k) tree->shares.push_back(grp.entries[k].node);
      tree->paths = read_int_vec(list_field(sg, "paths"), "group.paths");
      tree->leaves = tree->shares.empty() ? 0 : tree->paths.size()/tree->shares.size();
      if (tree->leaves != tree->shares.size() + 1 || tree->paths.size() != tree->leaves*tree->shares.size()) {
        throw std::runtime_error("Invalid shares of the variance components");
      }
      grp.components = std::move(tree);
    }

    if (grp.method == bt::SamplerMethod::kReduced && !grp.prior_only) {
      grp.reduced = parse_reduced(list_field(sg, "reduced"), bm, static_cast<int>(grp.entries.size()));
    }

    plan.groups.push_back(std::move(grp));
  }
  SEXP average = list_field(s_plan, "average");
  if (average != R_NilValue) plan.average = parse_average(average, bm);
  SEXP joint = list_field(s_plan, "joint_gates");
  if (joint != R_NilValue) {
    auto g = std::make_shared<bt::JointGatePlan>();
    auto names = [&](const char* key) { return read_string_vec(list_field(joint, key), key); };
    auto ref = [&](const char* key) {
      return bt::resolve_node_ref(bm, require_string(list_field(joint, key), key));
    };
    g->sizes = read_int_vec(list_field(joint, "sizes"), "joint_gates.sizes");
    g->membership = read_int_vec(list_field(joint, "membership"), "joint_gates.membership");
    g->labels = read_int_vec(list_field(joint, "labels"), "joint_gates.labels");
    g->X = read_double_vec(list_field(joint, "X"), "joint_gates.X");
    g->y = read_double_vec(list_field(joint, "y"), "joint_gates.y");
    g->se = read_double_vec(list_field(joint, "se"), "joint_gates.se");
    g->cuts = read_double_vec(list_field(joint, "cuts"), "joint_gates.cuts");
    g->sign = require_double(list_field(joint, "sign"), "joint_gates.sign");
    for (const auto& name : names("nodes")) g->nodes.push_back(bt::resolve_stochastic_target(bm, name));
    for (const auto& name : names("loadings")) g->loadings.push_back(bt::resolve_node_ref(bm, name));
    for (const auto& name : names("weights")) g->weights.push_back(bt::resolve_node_ref(bm, name));
    g->mean = ref("mean");
    g->precision = ref("precision");
    g->branch = ref("branch");
    plan.joint_gates = std::move(g);
  }
  SEXP effects = list_field(s_plan, "effects");
  if (effects != R_NilValue) plan.effects = parse_effects(effects, bm);
  SEXP jumps = list_field(s_plan, "jumps");
  if (jumps != R_NilValue) {
    plan.jumps = parse_jumps(jumps, bm);
    // The sampler that JAGS chooses for a vector keeps its own copy of the values
    for (const auto& own : plan.jumps->coordinates) if (own.node->length() > 1) {
      const bool claimed = std::any_of(plan.groups.begin(), plan.groups.end(), [&](const auto& grp) {
        return std::any_of(grp.entries.begin(), grp.entries.end(), [&](const auto& e) { return e.node == own.node; });
      });
      if (!claimed) throw std::runtime_error("Jumps need a declared sampler for every vector of parameters");
    }
  }
  return plan;
}

SEXP serialize_reports(const std::vector<bt::RecordPtr>& records, int sample_steps) {
  const R_xlen_t n = static_cast<R_xlen_t>(records.size());
  SEXP result = PROTECT(Rf_allocVector(VECSXP, n));
  for (R_xlen_t k = 0; k < n; ++k) {
    const auto& s = *records[static_cast<std::size_t>(k)];
    SEXP entry = PROTECT(Rf_allocVector(VECSXP, 3));
    constexpr int count = 13;
    SEXP meta = PROTECT(Rf_allocVector(REALSXP, count));
    double fields[] = {
        static_cast<double>(s.id), static_cast<double>(s.chain), static_cast<double>(s.dimension),
        static_cast<double>(s.warm), static_cast<double>(s.warmAccepted), static_cast<double>(s.proposed),
        static_cast<double>(s.accepted), static_cast<double>(s.fallback), static_cast<double>(s.redraws),
        static_cast<double>(s.exact), static_cast<double>(s.levels), static_cast<double>(s.simulated),
        static_cast<double>(s.simulatedAccepted)};
    std::copy_n(fields, count, REAL(meta));
    SET_VECTOR_ELT(entry, 0, meta);
    SET_VECTOR_ELT(entry, 1, Rf_mkString(bt::kMethodNames[static_cast<int>(s.method)]));
    if (s.levels > 0) {
      if (s.prior_only && !s.prior_probs.empty() && sample_steps > 0) {
        SEXP trace = PROTECT(Rf_allocMatrix(REALSXP, s.levels, sample_steps));
        double* dst = REAL(trace);
        for (int col = 0; col < sample_steps; ++col) {
          for (int row = 0; row < s.levels; ++row) {
            dst[static_cast<std::size_t>(col) * static_cast<std::size_t>(s.levels) + static_cast<std::size_t>(row)] =
                s.prior_probs[static_cast<std::size_t>(row)];
          }
        }
        SET_VECTOR_ELT(entry, 2, trace);
        UNPROTECT(1);
      } else {
        const std::size_t n_lvl = static_cast<std::size_t>(s.levels);
        if (n_lvl == 0 || (s.probability.size() % n_lvl) != 0) {
          throw std::runtime_error("Corrupted finite readout probability trace length");
        }
        const std::size_t ncols_sz = s.probability.size() / n_lvl;
        if (ncols_sz > static_cast<std::size_t>(INT_MAX)) {
          throw std::runtime_error("Finite readout trace exceeds matrix column limit");
        }
        const int ncols = static_cast<int>(ncols_sz);
        SEXP trace = PROTECT(Rf_allocMatrix(REALSXP, s.levels, ncols));
        std::copy(s.probability.begin(), s.probability.end(), REAL(trace));
        SET_VECTOR_ELT(entry, 2, trace);
        UNPROTECT(1);
      }
    }
    SET_VECTOR_ELT(result, k, entry);
    UNPROTECT(2);
  }
  UNPROTECT(1);
  return result;
}

}  // namespace

// The functions below return the message when JAGS fails, so that R can tell its
// failures from interrupts and time limits, which arrive as errors.

extern "C" SEXP bt_jags_open(SEXP file, SEXP data, SEXP inits, SEXP rng_names, SEXP sampler_plan) {
  char problem[2048] = {};
  SEXP out = R_NilValue;
  int n_prot = 0;
  try {
    const OneBlasThread blas;
    // Verify loaded JAGS runtime major.minor matches compiled SDK (allows binary-compatible patch updates).
    const char* rt_ptr = jags_version();
    const std::string runtime_ver = rt_ptr ? std::string(rt_ptr) : std::string();
    int rt_major = -1, rt_minor = -1;
    if (std::sscanf(runtime_ver.c_str(), "%d.%d", &rt_major, &rt_minor) != 2 ||
        rt_major != JAGS_MAJOR || rt_minor != JAGS_MINOR) {
      throw std::runtime_error("JAGS runtime version (" + runtime_ver +
                               ") is incompatible with compiled BayesTools SDK (" +
                               std::to_string(JAGS_MAJOR) + "." + std::to_string(JAGS_MINOR) +
                               ".x). Reinstall BayesTools against the active JAGS.");
    }
#ifdef _WIN32
    // Guard against mismatched ConsoleStream vs stock Console ABI layouts on Windows DLLs.
    {
      const std::string dll_name = "libjags-" + std::to_string(JAGS_MAJOR) + ".dll";
      HMODULE hmod = GetModuleHandleA(dll_name.c_str());
      if (hmod != nullptr) {
        const bool runtime_has_console_stream =
            GetProcAddress(hmod, "_ZN4jags13ConsoleStream5drainEv") != nullptr;
        constexpr bool compiled_has_console_stream = (sizeof(jags::Console) >= 256);
        if (runtime_has_console_stream != compiled_has_console_stream) {
          throw std::runtime_error("Loaded " + dll_name +
                                   " has an incompatible jags::Console ABI layout. "
                                   "Reinstall BayesTools against the active JAGS installation.");
        }
      }
    }
#endif

    const std::string path = require_string(file, "file");
    if (TYPEOF(inits) != VECSXP || XLENGTH(inits) < 1) {
      throw std::runtime_error("Expected non-empty per-chain initial value list");
    }
    const int nchain = static_cast<int>(XLENGTH(inits));
    if (TYPEOF(rng_names) != STRSXP || XLENGTH(rng_names) != nchain) {
      throw std::runtime_error("Expected one RNG name per chain");
    }

    auto sess = std::make_unique<JagsSession>();
    sess->nchain = nchain;
    sess->collector = std::make_shared<std::vector<bt::RecordPtr>>();
    sess->console = std::make_unique<jags::Console>(sess->out, sess->err);

    auto need = [&](bool ok, const char* step) {
      if (!ok) {
        std::string msg = sess->err.str();
        while (!msg.empty() && (msg.back() == '\n' || msg.back() == '\r')) msg.pop_back();
        if (msg.empty()) msg = std::string("JAGS failed during ") + step;
        throw std::runtime_error(msg);
      }
      sess->err.str("");
      sess->err.clear();
    };

    {
      std::unique_ptr<std::FILE, decltype(&std::fclose)> fp(std::fopen(path.c_str(), "r"), &std::fclose);
      if (!fp) throw std::runtime_error("Cannot open temporary JAGS model file");
      need(sess->console->checkModel(fp.get()), "checkModel");
    }

    // Match rjags unused-variable checks on data.
    const auto& var_vec = sess->console->variableNames();
    std::unordered_set<std::string> var_set(var_vec.begin(), var_vec.end());
    if (data != R_NilValue) {
      if (TYPEOF(data) != VECSXP) throw std::runtime_error("JAGS data must be a named list");
      if (XLENGTH(data) > 0) {
        SEXP dnames = Rf_getAttrib(data, R_NamesSymbol);
        if (TYPEOF(dnames) != STRSXP) throw std::runtime_error("JAGS data must be a named list");
        for (R_xlen_t i = 0; i < XLENGTH(data); ++i) {
          const std::string nm(CHAR(STRING_ELT(dnames, i)));
          if (!var_set.count(nm)) {
            throw std::runtime_error("Unused variable \"" + nm + "\" in data");
          }
        }
      }
    }

    Table data_table;
    write_table(data, data_table);
    need(sess->console->compile(data_table, static_cast<unsigned int>(nchain), true), "compile");
    sess->console->setNThread(1);

    for (int c = 0; c < nchain; ++c) {
      if (STRING_ELT(rng_names, c) != NA_STRING) {
        const std::string rname(CHAR(STRING_ELT(rng_names, c)));
        if (!rname.empty()) {
          need(sess->console->setRNGname(rname, static_cast<unsigned int>(c + 1)), "setRNGname");
        }
      }
      SEXP init_c = VECTOR_ELT(inits, c);
      if (init_c != R_NilValue) {
        if (TYPEOF(init_c) != VECSXP) throw std::runtime_error("Initial values must be a named list");
        if (XLENGTH(init_c) > 0) {
          SEXP inames = Rf_getAttrib(init_c, R_NamesSymbol);
          if (TYPEOF(inames) != STRSXP) throw std::runtime_error("Initial values must be a named list");
          for (R_xlen_t i = 0; i < XLENGTH(init_c); ++i) {
            const std::string nm(CHAR(STRING_ELT(inames, i)));
            if (nm != ".RNG.seed" && nm != ".RNG.state" && nm != ".RNG.name" && !var_set.count(nm)) {
              throw std::runtime_error("Unused initial value for \"" + nm + "\" in chain " +
                                       std::to_string(c + 1));
            }
          }
          Table param_table;
          write_table(init_c, param_table);
          need(sess->console->setParameters(param_table, static_cast<unsigned int>(c + 1)), "setParameters");
        }
      }
    }

    if (sampler_plan != R_NilValue) {
      const jags::BUGSModel* cm = sess->console->model();
      if (!cm) throw std::runtime_error("Compiled JAGS model is unavailable before initialization");
      bt::ResolvedPlan plan = parse_sampler_plan(sampler_plan, *const_cast<jags::BUGSModel*>(cm));
      bt::ScopedPlanFactory factory(std::move(plan), sess->collector, static_cast<unsigned int>(nchain));
      need(sess->console->initialize(10000U, 10000U), "initialize");
      factory.verify_complete();
      factory.emit_prior_only_records();
    } else {
      need(sess->console->initialize(10000U, 10000U), "initialize");
    }

    sess->adapting = sess->console->isAdapting();
    const std::string compile_out = sess->out.str();
    // The samplers of the glm module share one workspace between models
    std::vector<std::vector<std::string>> samplers;
    need(sess->console->dumpSamplers(samplers), "dumpSamplers");
    const bool shared = std::any_of(samplers.begin(), samplers.end(), [](const std::vector<std::string>& row) {
      return !row.empty() && row[0].rfind("glm::", 0) == 0;
    });
    SEXP ptr = PROTECT(R_MakeExternalPtr(sess.get(), session_tag(), R_NilValue));
    ++n_prot;
    R_RegisterCFinalizerEx(ptr, release_jags_session, TRUE);
    const bool adapting_flag = sess->adapting;
    sess.release();

    out = PROTECT(Rf_allocVector(VECSXP, 4));
    ++n_prot;
    SEXP onames = PROTECT(Rf_allocVector(STRSXP, 4));
    ++n_prot;
    SET_VECTOR_ELT(out, 0, ptr);
    SET_STRING_ELT(onames, 0, Rf_mkChar("handle"));
    SET_VECTOR_ELT(out, 1, Rf_ScalarLogical(adapting_flag));
    SET_STRING_ELT(onames, 1, Rf_mkChar("adapting"));
    SET_VECTOR_ELT(out, 2, Rf_mkString(compile_out.c_str()));
    SET_STRING_ELT(onames, 2, Rf_mkChar("output"));
    SET_VECTOR_ELT(out, 3, Rf_ScalarLogical(shared));
    SET_STRING_ELT(onames, 3, Rf_mkChar("shared"));
    Rf_setAttrib(out, R_NamesSymbol, onames);
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "Failed to open JAGS console session");
  }
  UNPROTECT(n_prot);
  if (problem[0]) return Rf_mkString(problem);
  return out;
}

namespace {

// Whether the user, a time limit or a handler interrupts the computation. The
// caller stops its threads and then continues with R_ContinueUnwind(token).
bool interrupted(SEXP token) {
  std::jmp_buf jump;
  if (setjmp(jump)) return true;
  R_UnwindProtect([](void*) -> SEXP { R_CheckUserInterrupt(); return R_NilValue; }, nullptr,
                  [](void* target, Rboolean jumping) {
                    if (jumping) std::longjmp(*static_cast<std::jmp_buf*>(target), 1);
                  }, &jump, token);
  return false;
}

// Iterate a session until n iterations are done or 'stop' is set. An empty
// string reports success. Uses no part of R, so it can run in any thread.
std::string iterate(JagsSession& sess, unsigned int n, const std::atomic<bool>* stop) {
  try {
    const OneBlasThread blas;
    sess.err.str("");
    sess.err.clear();
    // One iteration at a time lets another thread stop slow models
    const unsigned int step = stop ? 1U : n;
    for (unsigned int done = 0; done < n && !(stop && stop->load(std::memory_order_relaxed)); done += step) {
      if (sess.console->update(step)) continue;
      std::string msg = sess.err.str();
      while (!msg.empty() && (msg.back() == '\n' || msg.back() == '\r')) msg.pop_back();
      return msg.empty() ? "JAGS update failed" : msg;
    }
    return "";
  } catch (const std::exception& e) {
    return e.what();
  } catch (...) {
    return "JAGS update failed";
  }
}

}  // namespace

// Iterate the sessions, each in one of 'threads' threads.
extern "C" SEXP bt_jags_update(SEXP handles, SEXP n_iter, SEXP n_threads) {
  if (TYPEOF(handles) != VECSXP || !XLENGTH(handles)) Rf_error("Supply a list of JAGS sessions.");
  const std::size_t count = static_cast<std::size_t>(XLENGTH(handles));
  for (std::size_t i = 0; i < count; ++i) require_session(VECTOR_ELT(handles, static_cast<R_xlen_t>(i)));
  char problem[2048] = {};
  SEXP token = PROTECT(R_MakeUnwindCont());
  bool unwind = false;
  try {
    const int n = require_int(n_iter, "n_iter");
    if (n < 0) throw std::runtime_error("Negative update iterations");
    const std::size_t threads = std::min(count, static_cast<std::size_t>(std::max(1, require_int(n_threads, "threads"))));
    std::vector<JagsSession*> sessions;
    for (std::size_t i = 0; i < count; ++i) sessions.push_back(require_session(VECTOR_ELT(handles, static_cast<R_xlen_t>(i))));
    std::string failure;
    if (threads == 1) {
      for (std::size_t i = 0; i < count && failure.empty(); ++i) failure = iterate(*sessions[i], static_cast<unsigned int>(n), nullptr);
    } else if (n > 0) {
      std::atomic<bool> stop{false};
      std::atomic<std::size_t> next{0};
      std::mutex guard;
      std::condition_variable changed;
      std::size_t active = threads;
      const auto work = [&] {
        for (std::size_t i = next++; i < count; i = next++) {
          std::string found = iterate(*sessions[i], static_cast<unsigned int>(n), &stop);
          if (found.empty()) continue;
          const std::lock_guard<std::mutex> lock(guard);
          if (failure.empty()) failure = std::move(found);
          stop = true;
        }
        const std::lock_guard<std::mutex> lock(guard);
        --active;
        changed.notify_one();
      };
      std::vector<std::thread> pool;
      pool.reserve(threads);
      try {
        for (std::size_t k = 0; k < threads; ++k) pool.emplace_back(work);
      } catch (...) {
        stop = true;
        for (auto& thread : pool) thread.join();
        throw;
      }
      for (std::unique_lock<std::mutex> lock(guard); active > 0;) {
        if (changed.wait_for(lock, std::chrono::milliseconds(100), [&] { return active == 0; })) break;
        lock.unlock();
        if (!unwind && interrupted(token)) stop = unwind = true;
        lock.lock();
      }
      for (auto& thread : pool) thread.join();
    }
    if (!unwind && !failure.empty()) throw std::runtime_error(failure);
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "JAGS update failed");
  }
  if (unwind) R_ContinueUnwind(token);
  UNPROTECT(1);
  if (problem[0]) return Rf_mkString(problem);
  return R_NilValue;
}

extern "C" SEXP bt_jags_adapt_finish(SEXP handle) {
  JagsSession* sess = require_session(handle);
  char problem[2048] = {};
  bool adapted = true;
  try {
    sess->err.str("");
    sess->err.clear();
    bool status = false;
    if (!sess->console->checkAdaptation(status)) {
      std::string msg = sess->err.str();
      while (!msg.empty() && (msg.back() == '\n' || msg.back() == '\r')) msg.pop_back();
      throw std::runtime_error(msg.empty() ? "JAGS checkAdaptation failed" : msg);
    }
    adapted = status;
    sess->err.str("");
    sess->err.clear();
    if (!sess->console->adaptOff()) {
      std::string msg = sess->err.str();
      while (!msg.empty() && (msg.back() == '\n' || msg.back() == '\r')) msg.pop_back();
      throw std::runtime_error(msg.empty() ? "JAGS adaptOff failed" : msg);
    }
    sess->adapting = false;
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "JAGS adaptation finalization failed");
  }
  if (problem[0]) return Rf_mkString(problem);
  return Rf_ScalarLogical(adapted);
}

extern "C" SEXP bt_jags_set_monitors(SEXP handle, SEXP base_names, SEXP lowers, SEXP uppers, SEXP thin_sexp) {
  JagsSession* sess = require_session(handle);
  char problem[2048] = {};
  try {
    const auto names = read_string_vec(base_names, "base_names");
    if (TYPEOF(lowers) != VECSXP || TYPEOF(uppers) != VECSXP ||
        static_cast<std::size_t>(XLENGTH(lowers)) != names.size() ||
        static_cast<std::size_t>(XLENGTH(uppers)) != names.size()) {
      throw std::runtime_error("Mismatched monitor specification vectors");
    }
    const int thin = require_int(thin_sexp, "thin");
    if (thin < 1) throw std::runtime_error("Monitor thin must be at least 1");

    for (std::size_t i = 0; i < names.size(); ++i) {
      SEXP lo_s = VECTOR_ELT(lowers, static_cast<R_xlen_t>(i));
      SEXP hi_s = VECTOR_ELT(uppers, static_cast<R_xlen_t>(i));
      jags::Range range;
      if (lo_s != R_NilValue && hi_s != R_NilValue) {
        const auto lo = read_int_vec(lo_s, "monitor.lower");
        const auto hi = read_int_vec(hi_s, "monitor.upper");
        if (lo.size() != hi.size()) throw std::runtime_error("Mismatched monitor range bounds");
        std::vector<std::vector<unsigned long>> scope(lo.size());
        for (std::size_t d = 0; d < lo.size(); ++d) {
          if (lo[d] < 1 || hi[d] < lo[d]) throw std::runtime_error("Invalid monitor index range");
          for (int idx = lo[d]; idx <= hi[d]; ++idx) {
            scope[d].push_back(static_cast<unsigned long>(idx));
          }
        }
        range = jags::Range(scope);
      }
      sess->err.str("");
      sess->err.clear();
      if (!sess->console->setMonitor(names[i], range, static_cast<unsigned int>(thin), "value", "trace")) {
        std::string msg = sess->err.str();
        while (!msg.empty() && (msg.back() == '\n' || msg.back() == '\r')) msg.pop_back();
        throw std::runtime_error(msg.empty() ? ("Failed to set trace monitor for node " + names[i]) : msg);
      }
    }
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "Failed to set JAGS monitors");
  }
  if (problem[0]) return Rf_mkString(problem);
  return R_NilValue;
}

extern "C" SEXP bt_jags_collect(SEXP handle, SEXP sample_steps_sexp) {
  JagsSession* sess = require_session(handle);
  char problem[2048] = {};
  SEXP out = R_NilValue;
  int n_prot = 0;
  try {
    const int sample_steps = require_int(sample_steps_sexp, "sample_steps");
    sess->err.str("");
    sess->err.clear();
    Table monitored;
    if (!sess->console->dumpMonitors(monitored, "value", "trace", false)) {
      std::string msg = sess->err.str();
      while (!msg.empty() && (msg.back() == '\n' || msg.back() == '\r')) msg.pop_back();
      throw std::runtime_error(msg.empty() ? "JAGS dumpMonitors failed" : msg);
    }

    SEXP mon_sexp = PROTECT(read_table(monitored, true));
    ++n_prot;

    SEXP states = PROTECT(Rf_allocVector(VECSXP, sess->nchain));
    ++n_prot;
    SEXP rng_names = PROTECT(Rf_allocVector(STRSXP, sess->nchain));
    ++n_prot;
    for (int c = 0; c < sess->nchain; ++c) {
      Table state;
      std::string rname;
      sess->err.str("");
      sess->err.clear();
      if (!sess->console->dumpState(state, rname, jags::PARAMETER_VALUES, static_cast<unsigned int>(c + 1))) {
        std::string msg = sess->err.str();
        while (!msg.empty() && (msg.back() == '\n' || msg.back() == '\r')) msg.pop_back();
        throw std::runtime_error(msg.empty() ? "JAGS dumpState failed" : msg);
      }
      SET_VECTOR_ELT(states, c, read_table(state, false));
      SET_STRING_ELT(rng_names, c, Rf_mkChar(rname.c_str()));
    }

    std::vector<std::vector<std::string>> samplers;
    sess->err.str("");
    sess->err.clear();
    if (!sess->console->dumpSamplers(samplers)) {
      std::string msg = sess->err.str();
      while (!msg.empty() && (msg.back() == '\n' || msg.back() == '\r')) msg.pop_back();
      throw std::runtime_error(msg.empty() ? "JAGS dumpSamplers failed" : msg);
    }
    const R_xlen_t n_samp = static_cast<R_xlen_t>(samplers.size());
    SEXP samp_list = PROTECT(Rf_allocVector(VECSXP, n_samp));
    ++n_prot;
    SEXP samp_names = PROTECT(Rf_allocVector(STRSXP, n_samp));
    ++n_prot;
    for (R_xlen_t i = 0; i < n_samp; ++i) {
      const auto& row = samplers[static_cast<std::size_t>(i)];
      const R_xlen_t n_mem = row.size() > 1 ? static_cast<R_xlen_t>(row.size() - 1) : 0;
      SEXP mem = PROTECT(Rf_allocVector(STRSXP, n_mem));
      for (R_xlen_t j = 0; j < n_mem; ++j) {
        SET_STRING_ELT(mem, j, Rf_mkChar(row[static_cast<std::size_t>(j + 1)].c_str()));
      }
      SET_VECTOR_ELT(samp_list, i, mem);
      SET_STRING_ELT(samp_names, i, Rf_mkChar(row.empty() ? "" : row[0].c_str()));
      UNPROTECT(1);
    }
    Rf_setAttrib(samp_list, R_NamesSymbol, samp_names);

    SEXP rep_sexp = PROTECT(serialize_reports(*sess->collector, sample_steps));
    ++n_prot;

    out = PROTECT(Rf_allocVector(VECSXP, 5));
    ++n_prot;
    SEXP onames = PROTECT(Rf_allocVector(STRSXP, 5));
    ++n_prot;
    SET_VECTOR_ELT(out, 0, mon_sexp);
    SET_STRING_ELT(onames, 0, Rf_mkChar("monitors"));
    SET_VECTOR_ELT(out, 1, states);
    SET_STRING_ELT(onames, 1, Rf_mkChar("state"));
    SET_VECTOR_ELT(out, 2, rng_names);
    SET_STRING_ELT(onames, 2, Rf_mkChar("rng"));
    SET_VECTOR_ELT(out, 3, samp_list);
    SET_STRING_ELT(onames, 3, Rf_mkChar("samplers"));
    SET_VECTOR_ELT(out, 4, rep_sexp);
    SET_STRING_ELT(onames, 4, Rf_mkChar("reports"));
    Rf_setAttrib(out, R_NamesSymbol, onames);
  } catch (const std::exception& e) {
    std::snprintf(problem, sizeof(problem), "%s", e.what());
  } catch (...) {
    std::snprintf(problem, sizeof(problem), "Failed to collect JAGS console outputs");
  }
  UNPROTECT(n_prot);
  if (problem[0]) return Rf_mkString(problem);
  return out;
}

extern "C" SEXP bt_jags_close(SEXP handle) {
  if (TYPEOF(handle) == EXTPTRSXP && R_ExternalPtrTag(handle) == session_tag() &&
      R_ExternalPtrAddr(handle)) {
    release_jags_session(handle);
  }
  return R_NilValue;
}
