// A target borrows nodes exclusively from a disposable, single-chain
// rjags console. The external pointer's protected field keeps that console
// alive for the lifetime of the plan.
#define R_NO_REMAP
#include <Console.h>
#include <graph/DeterministicNode.h>
#include <graph/StochasticNode.h>
#include <model/BUGSModel.h>
#include <model/NodeArraySubset.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

extern "C" SEXP bt_jags_open(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_jags_update(SEXP, SEXP, SEXP);
extern "C" SEXP bt_jags_adapt_finish(SEXP);
extern "C" SEXP bt_jags_set_monitors(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_jags_collect(SEXP, SEXP);
extern "C" SEXP bt_jags_close(SEXP);
extern "C" SEXP bt_abi_info(void);
extern "C" SEXP bt_covariance_eval(SEXP, SEXP);
extern "C" SEXP bt_bridge_solve_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_weighted_summary_cpp(SEXP, SEXP, SEXP);
extern "C" SEXP bt_reflect_kde_cpp(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_beta_product_log_pdf_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_gaussian_plan(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_gaussian_values(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_gaussian_conditional(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_jump_innovations(SEXP, SEXP);
extern "C" SEXP bt_budget_chain(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_normal_chain(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_latent_rows(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_latent_plan(SEXP, SEXP);
extern "C" SEXP bt_latent_draws(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_latent_values(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_shape_values(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_polya_gamma(SEXP, SEXP, SEXP);
extern "C" SEXP bt_log_gamma_mixture(SEXP);
extern "C" SEXP bt_group_loglik(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_row_constants(SEXP, SEXP, SEXP);
extern "C" SEXP bt_gate_dilution(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_row_values(SEXP, SEXP, SEXP);
extern "C" SEXP bt_deleted_rows(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_effect_law(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_effect_basis(SEXP);
extern "C" SEXP bt_normal_effects(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_effect_rows(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP bt_row_product(SEXP, SEXP);
extern "C" SEXP bt_row_draws(SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" const struct bt_api_v2* bt_get_api_v2(void);

namespace {

class Likelihood {
    using Node = jags::Node;
    std::vector<jags::StochasticNode*> parameters;
    std::vector<const jags::StochasticNode*> observations;
    std::vector<jags::DeterministicNode*> update;

    // Select only ancestors of observations. Deterministic reporting
    // nodes can have narrower numerical domains than the likelihood.
    // See `Likelihood::evaluate()` for the model and derivation.
    void bind_updates(jags::BUGSModel& graph) {
        std::vector<const Node*> pending;
        for (auto* y : observations)
            pending.insert(pending.end(), y->parents().begin(), y->parents().end());
        std::unordered_set<const Node*> required;
        while (!pending.empty()) {
            const auto* node = pending.back();
            pending.pop_back();
            if (node->isStochastic() || node->isFixed() || !required.insert(node).second) continue;
            pending.insert(pending.end(), node->parents().begin(), node->parents().end());
        }
        // Verify the ordering as well as the concrete type. The graph is
        // never edited to accommodate an unrecognized dependency.
        for (auto* node : graph.nodes()) {
            if (!required.count(node)) continue;
            for (auto* parent : node->parents()) {
                if (required.count(parent))
                    throw std::runtime_error("Unordered deterministic dependencies in the JAGS target.");
            }
            auto* step = dynamic_cast<jags::DeterministicNode*>(node);
            if (!step) throw std::runtime_error("Unknown deterministic node in the likelihood.");
            update.push_back(step);
            required.erase(node);
        }
        if (!required.empty()) throw std::runtime_error("Incomplete JAGS likelihood graph.");
    }

public:
    // See `Likelihood::evaluate()` for the model and derivation.
    Likelihood(jags::BUGSModel& graph, SEXP names) {
        if (graph.nchain() != 1 || TYPEOF(names) != STRSXP)
            throw std::runtime_error("The likelihood target requires one private chain and scalar names.");
        std::unordered_map<const Node*, int> requested;
        for (int j = 0; j < Rf_length(names); ++j) {
            if (STRING_ELT(names,j) == NA_STRING) throw std::runtime_error("Missing JAGS coordinate name.");
            const std::string name = CHAR(STRING_ELT(names, j));
            auto* variable = graph.symtab().getVariable(name);
            if (!variable) throw std::runtime_error("Unknown JAGS coordinate: " + name);
            const jags::NodeArraySubset whole(variable, jags::Range());
            const auto nodes = whole.allnodes();
            if (nodes.size() != 1 || !nodes[0] || nodes[0]->length() != 1 ||
                !nodes[0]->isStochastic() || nodes[0]->isFixed() || nodes[0]->isDiscreteValued())
                throw std::runtime_error("Expected a direct continuous scalar coordinate: " + name);
            if (!requested.emplace(nodes[0], j).second)
                throw std::runtime_error("A stochastic node was supplied twice: " + name);
        }
        parameters.resize(requested.size(), nullptr);
        for (auto* node : graph.stochasticNodes()) {
            unsigned long observed = 0;
            for (unsigned long j = 0; j < node->length(); ++j)
                observed += node->isObserved(j) ? 1UL : 0UL;
            if (observed > 0) {
                if (observed != node->length() || !node->isFixed())
                    throw std::runtime_error("Partially observed JAGS nodes are not supported.");
                observations.push_back(node);
            } else {
                const auto it = requested.find(node);
                if (it == requested.end())
                    throw std::runtime_error("Undeclared latent JAGS node: " + graph.symtab().getName(node));
                parameters[it->second] = node;
                requested.erase(it);
            }
        }
        if (!requested.empty()) throw std::runtime_error("A free parameter is absent from the JAGS graph.");
        if (observations.empty()) throw std::runtime_error("The JAGS graph has no observed stochastic likelihood.");
        bind_updates(graph);
    }

    // MODEL AND ESTIMAND: ask the maintainer before changing them.
    // Record the decision in BayesToolsVerse (.agents/decisions/).
    //' Observed likelihood of a private JAGS graph
    //'
    //' Supplies the observed likelihood to `.bridge_log_target()` through
    //' `bt_jags_target()` for ungated models without mixtures and through
    //' `.jags_physical_target()` for gated or mixture models.
    //'
    //' @section Model and estimand of the replayed log likelihood:
    //' For fixed data and supplied free values \eqn{\theta}, let \eqn{O} contain
    //' the fully observed stochastic nodes. Each has a conditional density or
    //' mass \eqn{p_j} given its graph parents. The requested score is
    //' \deqn{\ell(\theta)=\log\prod_{j\in O}p_j(y_j\mid\mathrm{pa}_j(y,\theta)).}
    //'
    //' @section Derivation:
    //' 1. Bind each declared free continuous scalar to one input column.
    //'    Reject undeclared latent nodes and partially observed nodes.
    //'    `bind_updates()` orders the deterministic ancestors of the observed
    //'    factors. Set all parameters from row \eqn{i} first.
    //' 2. Recompute these ancestors and sum `PDF_FULL` over `observations`.
    //'    For example a normal observation of precision \eqn{\tau} contributes
    //'    \eqn{[\log\tau-\log(2\pi)-\tau(y-\mu)^2]/2}.
    //'
    //' @section What must not change:
    //' Count a multivariate observation once. Keep constants from the observation
    //' encoding. Exclude all free-node densities, including temporary input priors.
    //'
    //' @section Decisions:
    //' None recorded
    //'
    //' @section Checks:
    //' * `tests/testthat/test-jags-target.R`
    //' * `tests/testthat/test-bridge.R`
    //'
    //' @param input Numeric matrix with one proposal per row.
    //' @param output Storage in proposal order.
    //' @return Writes one log likelihood per row.
    //' @noRd
    void evaluate(SEXP input, double* output) {
        if (!Rf_isMatrix(input) || TYPEOF(input) != REALSXP ||
            static_cast<size_t>(Rf_ncols(input)) != parameters.size())
            throw std::runtime_error("Expected an aligned numeric matrix of free parameters.");
        const R_xlen_t n = Rf_nrows(input);
        const double* values = REAL(input);
        for (R_xlen_t i = 0; i < n; ++i) {
            if (i % 1024 == 0) R_CheckUserInterrupt();
            for (size_t j = 0; j < parameters.size(); ++j) {
                const double* value = &values[j*n+i];
                if (!std::isfinite(*value)) throw std::runtime_error("A JAGS proposal is nonfinite.");
                parameters[j]->setValue(value, 1, 0);
            }
            for (auto* step : update) {
                if (!step->checkParentValues(0))
                    throw std::runtime_error("Invalid deterministic inputs at row " + std::to_string(i + 1));
                step->deterministicSample(0);
            }
            double sum = 0;
            for (const auto* y : observations) {
                if (!y->checkParentValues(0))
                    throw std::runtime_error("Invalid observation parameters at row " + std::to_string(i + 1));
                sum += y->logDensity(0, jags::PDF_FULL);
                if (std::isnan(sum) || sum == R_PosInf)
                    throw std::runtime_error("Undefined JAGS likelihood at row " + std::to_string(i + 1));
            }
            output[i] = sum;
        }
    }
};

SEXP target_tag() { return Rf_install("BayesTools_jags5_likelihood"); }

void release_target(SEXP handle) {
    delete static_cast<Likelihood*>(R_ExternalPtrAddr(handle));
    R_ClearExternalPtr(handle);
}

SEXP compile_target(SEXP console, SEXP names) {
    if (TYPEOF(console) != EXTPTRSXP || R_ExternalPtrTag(console) != Rf_install("JAGS_CONSOLE_TAG") ||
        !R_ExternalPtrAddr(console)) Rf_error("Expected an initialized rjags 5 console.");
    const auto* graph = static_cast<jags::Console*>(R_ExternalPtrAddr(console))->model();
    if (!graph) Rf_error("The private JAGS console has no compiled graph.");
    SEXP result = PROTECT(R_MakeExternalPtr(nullptr, target_tag(), console));
    char message[512];
    try {
        auto* plan = new Likelihood(*const_cast<jags::BUGSModel*>(graph), names);
        R_SetExternalPtrAddr(result, plan);
        R_RegisterCFinalizerEx(result, release_target, TRUE);
        UNPROTECT(1);
        return result;
    } catch (const std::exception& e) {
        std::snprintf(message, sizeof(message), "%s", e.what());
    } catch (...) {
        std::snprintf(message, sizeof(message), "Cannot bind the JAGS likelihood graph.");
    }
    UNPROTECT(1);
    Rf_error("%s", message);
}

// See `Likelihood::evaluate()` for the model and derivation.
SEXP evaluate_target(SEXP handle, SEXP input) {
    if (TYPEOF(handle) != EXTPTRSXP || R_ExternalPtrTag(handle) != target_tag() ||
        !R_ExternalPtrAddr(handle) || !Rf_isMatrix(input)) Rf_error("Invalid JAGS target or parameter matrix.");
    SEXP result = PROTECT(Rf_allocVector(REALSXP, Rf_nrows(input)));
    char message[512];
    try {
        static_cast<Likelihood*>(R_ExternalPtrAddr(handle))->evaluate(input, REAL(result));
        UNPROTECT(1);
        return result;
    } catch (const std::exception& e) {
        std::snprintf(message, sizeof(message), "%s", e.what());
    } catch (...) {
        std::snprintf(message, sizeof(message), "JAGS likelihood calculation failed.");
    }
    UNPROTECT(1);
    Rf_error("%s", message);
}

const R_CallMethodDef methods[] = {
    {"bt_jags_open", reinterpret_cast<DL_FUNC>(&bt_jags_open), 5},
    {"bt_jags_update", reinterpret_cast<DL_FUNC>(&bt_jags_update), 3},
    {"bt_jags_adapt_finish", reinterpret_cast<DL_FUNC>(&bt_jags_adapt_finish), 1},
    {"bt_jags_set_monitors", reinterpret_cast<DL_FUNC>(&bt_jags_set_monitors), 5},
    {"bt_jags_collect", reinterpret_cast<DL_FUNC>(&bt_jags_collect), 2},
    {"bt_jags_close", reinterpret_cast<DL_FUNC>(&bt_jags_close), 1},
    {"bt_target_compile", reinterpret_cast<DL_FUNC>(&compile_target), 2},
    {"bt_target_values", reinterpret_cast<DL_FUNC>(&evaluate_target), 2},
    {"bt_abi_info", reinterpret_cast<DL_FUNC>(&bt_abi_info), 0},
    {"bt_covariance_eval", reinterpret_cast<DL_FUNC>(&bt_covariance_eval), 2},
    {"bt_bridge_solve_cpp", reinterpret_cast<DL_FUNC>(&bt_bridge_solve_cpp), 6},
    {"bt_weighted_summary_cpp", reinterpret_cast<DL_FUNC>(&bt_weighted_summary_cpp), 3},
    {"bt_reflect_kde_cpp", reinterpret_cast<DL_FUNC>(&bt_reflect_kde_cpp), 5},
    {"bt_beta_product_log_pdf_cpp", reinterpret_cast<DL_FUNC>(&bt_beta_product_log_pdf_cpp), 6},
    {"bt_gaussian_plan", reinterpret_cast<DL_FUNC>(&bt_gaussian_plan), 9},
    {"bt_gaussian_values", reinterpret_cast<DL_FUNC>(&bt_gaussian_values), 5},
    {"bt_gaussian_conditional", reinterpret_cast<DL_FUNC>(&bt_gaussian_conditional), 16},
    {"bt_jump_innovations", reinterpret_cast<DL_FUNC>(&bt_jump_innovations), 2},
    {"bt_budget_chain", reinterpret_cast<DL_FUNC>(&bt_budget_chain), 6},
    {"bt_normal_chain", reinterpret_cast<DL_FUNC>(&bt_normal_chain), 9},
    {"bt_latent_rows", reinterpret_cast<DL_FUNC>(&bt_latent_rows), 9},
    {"bt_latent_plan", reinterpret_cast<DL_FUNC>(&bt_latent_plan), 2},
    {"bt_latent_draws", reinterpret_cast<DL_FUNC>(&bt_latent_draws), 5},
    {"bt_latent_values", reinterpret_cast<DL_FUNC>(&bt_latent_values), 4},
    {"bt_shape_values", reinterpret_cast<DL_FUNC>(&bt_shape_values), 4},
    {"bt_polya_gamma", reinterpret_cast<DL_FUNC>(&bt_polya_gamma), 3},
    {"bt_log_gamma_mixture", reinterpret_cast<DL_FUNC>(&bt_log_gamma_mixture), 1},
    {"bt_group_loglik", reinterpret_cast<DL_FUNC>(&bt_group_loglik), 8},
    {"bt_row_constants", reinterpret_cast<DL_FUNC>(&bt_row_constants), 3},
    {"bt_gate_dilution", reinterpret_cast<DL_FUNC>(&bt_gate_dilution), 5},
    {"bt_row_values", reinterpret_cast<DL_FUNC>(&bt_row_values), 3},
    {"bt_deleted_rows", reinterpret_cast<DL_FUNC>(&bt_deleted_rows), 9},
    {"bt_effect_law", reinterpret_cast<DL_FUNC>(&bt_effect_law), 7},
    {"bt_effect_basis", reinterpret_cast<DL_FUNC>(&bt_effect_basis), 1},
    {"bt_normal_effects", reinterpret_cast<DL_FUNC>(&bt_normal_effects), 5},
    {"bt_effect_rows", reinterpret_cast<DL_FUNC>(&bt_effect_rows), 10},
    {"bt_row_product", reinterpret_cast<DL_FUNC>(&bt_row_product), 2},
    {"bt_row_draws", reinterpret_cast<DL_FUNC>(&bt_row_draws), 5},
    {nullptr, nullptr, 0}
};

} // namespace

extern "C" void attribute_visible R_init_BayesTools(DllInfo* dll) {
    R_registerRoutines(dll, nullptr, methods, nullptr, nullptr);
    R_RegisterCCallable("BayesTools", "bt_get_api_v2", reinterpret_cast<DL_FUNC>(&bt_get_api_v2));
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
