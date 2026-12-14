#ifndef BAYESTOOLS_SAMPLER_CODEC_HPP
#define BAYESTOOLS_SAMPLER_CODEC_HPP

#include <cmath>
#include <cstdint>
#include <string>

namespace bt {

inline constexpr int kSamplerCodecVersion = 1;
inline constexpr std::size_t kSamplerHeaderLen = 20;
inline constexpr std::size_t kSamplerMaxNamespaceLen = 32;

enum class SamplerMethod : int {
  kGated = 1,
  kFactor = 2,
  kCorrected = 3,
  kBlock = 4,
  kGatedBlock = 5,
  kScreen = 6,
  kReadout = 7,
  kGaussian = 8,
  kBias = 9,
  kLocation = 10,
  kCluster = 11,
  kScale = 12,
  kOrbit = 13
};

enum class SamplerRole : int {
  kIntercept = 1,
  kCoefficient = 2,
  kSpread = 3,
  kParameter = 4,
  kIndicator = 5,
  kBranch = 6,
  kSlope = 7,
  kWeight = 8,
  kInnovation = 9
};

enum class PayloadTag : int {
  kNone = 0,
  kGaussianCoef = 1,
  kGaussianGate = 2,
  kTransportCoef = 3,
  kWorkingScalar = 4,
  kWorkingBlock = 5,
  kWorkingCluster = 6,
  kOrbitRoot = 7,
  kOrbitAmount = 8
};

enum SamplerFlag : int {
  kFlagCoarse = 1 << 0,
  kFlagReadout = 1 << 1,
  kFlagInactiveLikelihoodInvariant = 1 << 2
};

inline constexpr const char* kMethodNames[] = {
    "",
    "GatedSlice",
    "FactorSlice",
    "CorrectedSlice",
    "CorrectedBlock",
    "GatedCorrectedBlock",
    "ScreenedFinite",
    "FiniteReadout",
    "GaussianJoint",
    "IndependentBiasJoint",
    "LocationBlock",
    "JointCluster",
    "LocationScale",
    "R2Orbit"};

struct SamplerSpecV1 {
  int version = 0;
  int group_id = 0;
  SamplerMethod method = SamplerMethod::kGated;
  int site_id = 0;
  int group_size = 0;
  SamplerRole role = SamplerRole::kIntercept;
  int levels = 0;
  int flags = 0;
  PayloadTag tag = PayloadTag::kNone;
  double min_acceptance = 0.0;
  double grid_mean = 0.0;
  double grid_var = 0.0;
  double grid_log_weight = 0.0;
  int max_rules = 3;
  double scale = 1.0;
  double shift = 0.0;
  double payload[3] = {0.0, 0.0, 0.0};
  std::string ns_prefix;

  bool coarse() const noexcept { return (flags & kFlagCoarse) != 0; }
  bool readout() const noexcept { return (flags & kFlagReadout) != 0; }
  bool inactive_likelihood_invariant() const noexcept {
    return (flags & kFlagInactiveLikelihoodInvariant) != 0;
  }
  bool has_working_chart() const noexcept {
    return tag == PayloadTag::kWorkingScalar ||
           tag == PayloadTag::kWorkingBlock ||
           tag == PayloadTag::kWorkingCluster;
  }
  std::string qualified_method_name() const {
    const int idx = static_cast<int>(method);
    const char* mname = (idx >= 1 && idx <= 13) ? kMethodNames[idx] : "Unknown";
    return (ns_prefix.empty() ? std::string("BayesTools") : ns_prefix) + "::" + mname;
  }
};

inline bool is_exact_int_in(double v, int lo, int hi) noexcept {
  return std::isfinite(v) && v == std::floor(v) && v >= static_cast<double>(lo) &&
         v <= static_cast<double>(hi);
}

inline bool is_valid_ns_char(int c) noexcept {
  return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') ||
         (c >= '0' && c <= '9') || c == '.' || c == '_';
}

inline bool decode_sampler_spec(const double* x, std::size_t len, SamplerSpecV1& out) {
  if (!x || len < kSamplerHeaderLen || len > kSamplerHeaderLen + kSamplerMaxNamespaceLen) {
    return false;
  }
  for (std::size_t i = 0; i < len; ++i) {
    if (!std::isfinite(x[i])) return false;
  }
  if (!is_exact_int_in(x[0], kSamplerCodecVersion, kSamplerCodecVersion)) return false;
  if (!is_exact_int_in(x[1], 1, 10000000)) return false;
  if (!is_exact_int_in(x[2], 1, 13)) return false;
  if (!is_exact_int_in(x[3], 1, 10000000)) return false;
  if (!is_exact_int_in(x[4], 1, 10000000)) return false;
  if (!is_exact_int_in(x[5], 1, 9)) return false;
  if (!is_exact_int_in(x[6], 0, 10000000)) return false;
  if (!is_exact_int_in(x[7], 0, 7)) return false;
  if (!is_exact_int_in(x[8], 0, 8)) return false;
  if (x[9] < 0.0 || x[9] > 1.0) return false;
  if (x[10] < 0.0 || x[11] < 0.0 || x[12] < 0.0) return false;
  if (!is_exact_int_in(x[13], 3, 10000000)) return false;
  if (!(x[14] > 0.0)) return false;
  if (!is_exact_int_in(x[19], 0, static_cast<int>(kSamplerMaxNamespaceLen))) return false;
  const std::size_t ns_len = static_cast<std::size_t>(x[19]);
  if (len != kSamplerHeaderLen + ns_len) return false;

  out.version = static_cast<int>(x[0]);
  out.group_id = static_cast<int>(x[1]);
  out.method = static_cast<SamplerMethod>(static_cast<int>(x[2]));
  out.site_id = static_cast<int>(x[3]);
  out.group_size = static_cast<int>(x[4]);
  out.role = static_cast<SamplerRole>(static_cast<int>(x[5]));
  out.levels = static_cast<int>(x[6]);
  out.flags = static_cast<int>(x[7]);
  out.tag = static_cast<PayloadTag>(static_cast<int>(x[8]));
  out.min_acceptance = x[9];
  out.grid_mean = x[10];
  out.grid_var = x[11];
  out.grid_log_weight = x[12];
  out.max_rules = static_cast<int>(x[13]);
  out.scale = x[14];
  out.shift = x[15];
  out.payload[0] = x[16];
  out.payload[1] = x[17];
  out.payload[2] = x[18];

  out.ns_prefix.clear();
  out.ns_prefix.reserve(ns_len);
  for (std::size_t i = 0; i < ns_len; ++i) {
    if (!is_exact_int_in(x[20 + i], 32, 126)) return false;
    const int ch = static_cast<int>(x[20 + i]);
    if (!is_valid_ns_char(ch)) return false;
    out.ns_prefix.push_back(static_cast<char>(ch));
  }

  switch (out.tag) {
    case PayloadTag::kNone:
      break;
    case PayloadTag::kGaussianCoef:
      if (out.method != SamplerMethod::kGaussian || !(out.payload[1] > 0.0) ||
          !is_exact_int_in(out.payload[2], 0, out.group_size)) return false;
      break;
    case PayloadTag::kGaussianGate:
      if (out.method != SamplerMethod::kGaussian || out.levels != 2 ||
          !(out.payload[0] > 0.0 && out.payload[0] < 1.0)) return false;
      break;
    case PayloadTag::kTransportCoef:
      if (out.method == SamplerMethod::kGaussian || !(out.payload[1] > 0.0) ||
          !is_exact_int_in(out.payload[2], 1, out.group_size)) return false;
      break;
    case PayloadTag::kWorkingScalar:
    case PayloadTag::kWorkingBlock:
    case PayloadTag::kWorkingCluster:
      if (out.levels != 2 ||
          (out.method != SamplerMethod::kLocation &&
           out.method != SamplerMethod::kCluster &&
           out.method != SamplerMethod::kBias)) return false;
      break;
    case PayloadTag::kOrbitRoot:
      if (out.method != SamplerMethod::kOrbit ||
          !(out.payload[0] > 0.0) || !(out.payload[1] > 0.0)) return false;
      break;
    case PayloadTag::kOrbitAmount:
      if (out.method != SamplerMethod::kOrbit || !(out.payload[0] > 0.0)) return false;
      break;
  }
  return true;
}

}  // namespace bt

#endif  // BAYESTOOLS_SAMPLER_CODEC_HPP
