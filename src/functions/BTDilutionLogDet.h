#ifndef BT_DILUTION_LOG_DET_H
#define BT_DILUTION_LOG_DET_H

#include <function/ArrayFunction.h>
#include <function/FuncError.h>
#include <matrix/lapack.h>

#include <cmath>
#include <limits>
#include <vector>

namespace jags {
namespace BayesTools {

// Log determinant of the active principal submatrix. The binding step
// checks that the full stack has independent columns. Keeping only open
// columns avoids a p by p JAGS graph of gate-dependent scalar nodes.
class BTDilutionLogDet final : public ArrayFunction
{
    using Dims = std::vector<std::vector<unsigned long>>;
    using Args = std::vector<double const *>;

public:
    BTDilutionLogDet() : ArrayFunction("bt_dilution_logdet", 3) {}

    bool checkParameterDim(Dims const &d) const override
    {
        return d[0].size() == 1 && d[1].size() == 1 && d[2].size() == 2 &&
            d[2][0] == d[2][1] && d[2][0] == d[1][0] &&
            d[1][0] <= static_cast<unsigned long>(std::numeric_limits<int>::max());
    }

    bool checkParameterFixed(std::vector<bool> const &fixed) const override
    {
        return fixed[1] && fixed[2];
    }

    std::vector<unsigned long> dim(Dims const &, Args const &) const override
    {
        return {1};
    }

    void evaluate(double *value, Args const &args, Dims const &dims) const override
    {
        std::size_t const p = dims[1][0];
        std::vector<std::size_t> active;
        active.reserve(p);
        for (std::size_t j = 0; j < p; ++j) {
            double const owner = args[1][j];
            if (!(owner >= 1 && owner <= dims[0][0] && owner == std::floor(owner))) {
                throw FuncError(this, "Invalid dilution gate index");
            }
            double const gate = args[0][static_cast<std::size_t>(owner) - 1];
            if (gate != 0 && gate != 1) {
                throw FuncError(this, "Dilution gates must be zero or one");
            }
            if (gate == 1) active.push_back(j);
        }
        *value = 0;
        std::size_t const n = active.size();
        if (n == 0) return;
        std::vector<double> matrix(n * n);
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = j; i < n; ++i) {
                matrix[i + n * j] = args[2][active[i] + p * active[j]];
            }
        }
        int const k = static_cast<int>(n);
        int info = 0;
        jags_dpotrf("L", &k, matrix.data(), &k, &info);
        if (info) throw FuncError(this, "Singular dilution Gram matrix");
        for (std::size_t j = 0; j < n; ++j) {
            *value += 2 * std::log(matrix[j + n * j]);
        }
        if (!std::isfinite(*value)) throw FuncError(this, "Nonfinite dilution log determinant");
    }
};

} // namespace BayesTools
} // namespace jags

#endif
