#ifndef BAYESTOOLS_NESTED_INTERCEPTS_H
#define BAYESTOOLS_NESTED_INTERCEPTS_H

#include "latent_rows.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace bt {
namespace reduced {

// Eliminate independent Gaussian intercepts, from the finest groups to
// their parents. For one group with a likelihood exp(k*a - w*a*a/2), the
// integral over a ~ N(parent,v) gives the message (k,w)/(1 + v*w) and
// the log constant (v*k*k/(1 + v*w) - log(1 + v*w))/2.
class NestedIntercepts {
  std::vector<std::vector<std::size_t>> parent_;
  struct Message { double k = 0., w = 0.; };

public:
  std::vector<std::size_t> order;

  explicit NestedIntercepts(const Rows& rows) {
    for (std::size_t j = 0; j < rows.terms.size(); ++j) {
      const auto& term = rows.terms[j];
      if (term.axes != 1 || term.copies != 1 || !std::all_of(term.Z, term.Z + rows.n, [](double z) { return z == 1.; })) {
        throw std::runtime_error("A nested intercept needs one group per observation and a column of ones");
      }
      order.push_back(j);
    }
    std::stable_sort(order.begin(), order.end(), [&](auto i, auto j) { return rows.terms[i].groups > rows.terms[j].groups; });
    for (std::size_t level = 1; level < order.size(); ++level) {
      const auto& fine = rows.terms[order[level-1]];
      const auto& coarse = rows.terms[order[level]];
      parent_.emplace_back(fine.groups, coarse.groups);
      for (std::size_t i = 0; i < rows.n; ++i) {
        auto& parent = parent_.back()[idx(fine.group, i)];
        if (parent != coarse.groups && parent != idx(coarse.group, i)) throw std::runtime_error("The intercepts are not nested");
        parent = idx(coarse.group, i);
      }
    }
  }

  class Score {
    const NestedIntercepts& tree_;
    std::vector<std::vector<Message>> levels_;
    std::vector<double> variance_;

    double eliminate(std::size_t first, std::size_t end) {
      double score = 0.;
      for (std::size_t level = first; level < end; ++level) {
        const double v = variance_[tree_.order[level]];
        const bool propagate = level + 1 < levels_.size();
        if (propagate) std::fill(levels_[level+1].begin(), levels_[level+1].end(), Message());
        for (std::size_t i = 0; i < levels_[level].size(); ++i) {
          const Message& a = levels_[level][i];
          const double d = 1. + v*a.w;
          score += v*a.k*a.k/d - std::log(d);
          if (propagate) {
            Message& parent = levels_[level+1][tree_.parent_[level][i]];
            parent.k += a.k/d;
            parent.w += a.w/d;
          }
        }
      }
      return .5*score;
    }

  public:
    Score(const NestedIntercepts& tree, const Rows& rows, const double* k, const double* w,
          const std::vector<double>& beta, const std::vector<double>& loading) : tree_(tree) {
      for (std::size_t j : tree.order) levels_.emplace_back(rows.terms[j].groups);
      for (double sd : loading) variance_.push_back(sd*sd);
      const auto& fine = rows.terms[tree.order.front()];
      for (std::size_t i = 0; i < rows.n; ++i) {
        double fixed = rows.offset[i];
        for (std::size_t c = 0; c < rows.p; ++c) fixed += rows.X[i*rows.p+c]*beta[c];
        Message& own = levels_[0][idx(fine.group, i)];
        own.k += k[i] - w[i]*fixed;
        own.w += w[i];
      }
    }

    // The finer levels contribute the same constant to every candidate.
    void prepare(std::size_t level) { eliminate(0, level); }
    double operator()(std::size_t level, double variance) {
      variance_[tree_.order[level]] = variance;
      return eliminate(level, levels_.size());
    }
    void keep(std::size_t level, double variance) { variance_[tree_.order[level]] = variance; }
  };
};

} // namespace reduced
} // namespace bt
#endif
