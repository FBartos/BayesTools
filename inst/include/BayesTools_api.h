#ifndef BAYESTOOLS_API_H
#define BAYESTOOLS_API_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define BT_API_VERSION_2 2u

typedef enum bt_status_t {
  BT_OK = 0,
  BT_ERR_INVALID_ARGUMENT = 1,
  BT_ERR_DIMENSION_MISMATCH = 2,
  BT_ERR_DOMAIN = 3,
  BT_ERR_NUMERICAL = 4,
  BT_ERR_NONCONVERGENCE = 5,
  BT_ERR_ABI_MISMATCH = 6,
  BT_ERR_INTERNAL = 7
} bt_status_t;

typedef struct bt_error_v1 {
  uint32_t struct_size;
  int32_t code;
  int64_t row;
  int64_t col;
  char message[256];
} bt_error_v1;

typedef struct bt_matrix_view_v1 {
  const double* data;
  int64_t nrow;
  int64_t ncol;
  int64_t col_stride;
} bt_matrix_view_v1;

typedef struct bt_matrix_mut_v1 {
  double* data;
  int64_t nrow;
  int64_t ncol;
  int64_t col_stride;
} bt_matrix_mut_v1;

#define BT_HAS_EXCHANGE_REQUEST_V1 1

/* An optional paired evaluation at the end of a proposal. The usual
   arguments and result still describe the current endpoint. Also return
   the log likelihood ratio less the log proposal-density ratio for this
   child. All children of one proposal use the same direction. Do not retain
   pointers or use the chain RNG outside this call. */
typedef struct bt_exchange_request_v1 {
  uint32_t struct_size;
  const double* const* previous;
  double previous_log_density;
  int32_t previous_used_surrogate;
  int32_t reverse;
  void* rng;
  double (*uniform)(void*);
  double (*normal)(void*);
  double correction;
  int32_t simulated;  /* -1 unhandled, 0 exact, 1 auxiliary draws attempted */
} bt_exchange_request_v1;

typedef struct bt_proposal_grid_v1 {
  uint32_t struct_size;
  double mean_step;
  double var_step;
  double log_weight_step;
  int32_t max_rules;
  int32_t used_surrogate;
  /* Optional tail. A domain must check struct_size before reading it. */
  int32_t exchange;
  bt_exchange_request_v1* pair;
} bt_proposal_grid_v1;

typedef struct bt_proposal_hook_v2 {
  uint32_t struct_size;
  void* user_data;
  int32_t expected_n_parents;
  bt_status_t (*evaluate_proposal)(
      void* user_data,
      const double* value,
      int64_t value_len,
      const double* const* parents,
      const int64_t* parent_lens,
      int32_t n_parents,
      bt_proposal_grid_v1* grid,
      double* out_log_density,
      bt_error_v1* err);
} bt_proposal_hook_v2;

typedef struct bt_bridge_result_v1 {
  uint32_t struct_size;
  double logml;
  double residual;
  double overlap;
  double overlap_count;
  double posterior_ess;
  double mcse_logml;
  double coverage_rate;
  int32_t niter;
  int32_t root_converged;
  int32_t overlap_adequate;
  int32_t sampling_adequate;
  int32_t usable_evidence;
} bt_bridge_result_v1;

typedef struct bt_api_v2 {
  uint32_t api_version;
  uint32_t struct_size;

  bt_status_t (*register_proposal_hook)(
      const char* owner,
      const char* dist_name,
      const bt_proposal_hook_v2* hook,
      bt_error_v1* err);

  bt_status_t (*unregister_proposal_hooks)(
      const char* owner,
      bt_error_v1* err);

  bt_status_t (*cholesky_lower)(
      const bt_matrix_view_v1* sym,
      int32_t allow_singular,
      bt_matrix_mut_v1* lower_out,
      bt_error_v1* err);

  bt_status_t (*project_gaussian_batch)(
      const bt_matrix_view_v1* cov,
      const bt_matrix_view_v1* z_batch,
      bt_matrix_mut_v1* out_batch,
      bt_error_v1* err);

  bt_status_t (*solve_bridge)(
      const double* post_scores,
      const uint8_t* post_covered,
      int64_t n_post,
      const double* prop_scores,
      int64_t n_prop,
      const int32_t* chain_ids,
      int32_t maxiter,
      double tol,
      bt_bridge_result_v1* out_result,
      bt_error_v1* err);

  bt_status_t (*reflect_kde)(
      const double* x,
      int64_t n,
      double lo,
      double hi,
      double bw,
      const double* eval_x,
      int64_t n_eval,
      double* out_y,
      bt_error_v1* err);

  bt_status_t (*log_beta_product_pdf)(
      const double* alpha,
      const double* beta,
      int32_t n_factors,
      const double* u_eval,
      int64_t n_eval,
      double rel_tol,
      double abs_tol,
      double* out_log_pdf,
      bt_error_v1* err);
} bt_api_v2;

typedef const bt_api_v2* (*bt_get_api_v2_fn)(void);

static inline void bt_error_init(bt_error_v1* err) {
  if (!err) return;
  err->struct_size = (uint32_t)sizeof(bt_error_v1);
  err->code = BT_OK;
  err->row = -1;
  err->col = -1;
  err->message[0] = '\0';
}

static inline bt_status_t bt_validate_api_v2(
    const bt_api_v2* api,
    uint32_t required_size,
    bt_error_v1* err) {
  bt_error_init(err);
  if (!api) {
    if (err) {
      err->code = BT_ERR_ABI_MISMATCH;
      const char* msg = "BayesTools C ABI pointer is null.";
      for (size_t i = 0; i < sizeof(err->message) - 1 && msg[i]; ++i) {
        err->message[i] = msg[i];
        err->message[i + 1] = '\0';
      }
    }
    return BT_ERR_ABI_MISMATCH;
  }
  if (api->api_version != BT_API_VERSION_2 || api->struct_size < required_size) {
    if (err) {
      err->code = BT_ERR_ABI_MISMATCH;
      const char* msg = "BayesTools C ABI v2 version or struct size mismatch; reinstall matched packages.";
      for (size_t i = 0; i < sizeof(err->message) - 1 && msg[i]; ++i) {
        err->message[i] = msg[i];
        err->message[i + 1] = '\0';
      }
    }
    return BT_ERR_ABI_MISMATCH;
  }
  return BT_OK;
}

#ifdef __cplusplus
}
#endif

#endif /* BAYESTOOLS_API_H */
