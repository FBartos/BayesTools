#ifndef BAYESTOOLS_LOG_GAMMA_MIXTURE_H
#define BAYESTOOLS_LOG_GAMMA_MIXTURE_H

#include <algorithm>
#include <cmath>
#include <stdexcept>

// Normal mixtures for the errors of latent arrival times, as in
// Fruehwirth-Schnatter, Fruehwirth, Held and Rue (2009). A count nu with the
// log mean x has the last of nu arrivals at t in (0, 1), and the next one after
// it. The error -log(t) - x has the log-gamma density
//   exp(-nu e - exp(-e)) / Gamma(nu)
// and that of the next arrival the same density with nu = 1. The mixtures are
// fitted to the errors at the values of x that struct Counts allows. There,
// they change the expected score of a row by less than 3e-4 of its SD, so that
// a posterior from n equal rows shifts by less than 3e-4 sqrt(n) SDs.
// Up to nu = 19 a table has the weights, means and SDs of the components in
// units of the mean and SD of e, and its first entry belongs to the next
// arrival. From nu = 20 the log weights, means and log SDs are polynomials in
// sqrt(20/nu). The generator is research/log-gamma-mixtures/fit.R in the
// BayesToolsVerse repository.
namespace bt {
namespace log_gamma {

constexpr int kFirst = 20;
constexpr int kStart[kFirst + 1] = {
  0, 42, 75, 111, 141, 171, 198, 225, 252, 279, 306, 333, 360, 381, 402, 423, 444, 465, 486, 507, 528};
constexpr double kTable[] = {
  0.001429713, 0.029557060, 0.061063454, 0.098111837, 0.363617713, 0.106998694, 0.096123254, 0.091244514,
  0.067378335, 0.032422342, 0.039458442, 0.010325028, 0.002078782, 0.000190833, -1.769271746, -1.444387932,
  -1.164054855, -0.870854550, -0.440262414, 0.049955920, 0.391232474, 0.737919672, 1.165643153, 1.680376202,
  1.983964694, 2.973235660, 4.084176820, 5.500782797, 0.217806989, 0.254143950, 0.255708117, 0.279117232,
  0.379456399, 0.307354149, 0.326776730, 0.391189216, 0.477833307, 0.579080014, 0.857441162, 1.053065545,
  1.343360822, 1.798053600,
  0.002957732, 0.023537537, 0.078741737, 0.153092531, 0.205086962, 0.210454010, 0.168997741, 0.102855510,
  0.041879205, 0.010874707, 0.001522329, -1.616325593, -1.334737834, -1.038327308, -0.720466021, -0.371499732,
  0.025715650, 0.500674120, 1.077018625, 1.752656185, 2.408103817, 2.414996375, 0.230194121, 0.279452428,
  0.331521210, 0.391783797, 0.464726154, 0.557899472, 0.685098216, 0.875188824, 1.162777264, 1.614835940,
  2.441631498,
  0.001068115, 0.011034373, 0.048021114, 0.118421350, 0.191755973, 0.222982521, 0.197229148, 0.126381934,
  0.060108322, 0.019039324, 0.003614033, 0.000343792, -1.904200740, -1.566466251, -1.224303687, -0.870407407,
  -0.498717894, -0.101207893, 0.333929643, 0.828792729, 1.367405893, 1.934765396, 2.448162236, 2.472702259,
  0.299849374, 0.349430077, 0.399572364, 0.455187537, 0.519452007, 0.596175092, 0.692040789, 0.814385659,
  0.986792881, 1.233177874, 1.595590037, 2.210636604,
  0.002661395, 0.026305963, 0.100661162, 0.205745196, 0.261082330, 0.221864185, 0.127512893, 0.044996135,
  0.008528280, 0.000642461, -1.845836938, -1.424786794, -1.001120548, -0.565337699, -0.108972720, 0.379830218,
  0.914944957, 1.504841512, 2.078817197, 2.362885681, 0.373827305, 0.430281680, 0.490285697, 0.558729688,
  0.639743863, 0.739862487, 0.871768912, 1.057448140, 1.344588825, 1.839136963,
  0.002329215, 0.024346000, 0.097792844, 0.207228693, 0.267372031, 0.225359705, 0.125321416, 0.042156587,
  0.007583490, 0.000510020, -1.891958281, -1.448549872, -1.007513375, -0.559166165, -0.096295848, 0.390007850,
  0.908894373, 1.464718297, 1.991264128, 2.269328220, 0.408376211, 0.464191253, 0.523116917, 0.589697881,
  0.667583076, 0.762216606, 0.883720460, 1.049246558, 1.299691010, 1.722299044,
  0.003673714, 0.037243841, 0.137826932, 0.257916525, 0.281399973, 0.189399080, 0.076066225, 0.015389605,
  0.001084105, -1.827280481, -1.341823869, -0.861896205, -0.377401941, 0.119337411, 0.637040070, 1.180220211,
  1.724874283, 2.065032213, 0.447011199, 0.507040818, 0.571143426, 0.644288848, 0.731030898, 0.839094190,
  0.983746409, 1.196857776, 1.565912689,
  0.001942525, 0.022314454, 0.097027041, 0.218051333, 0.288743791, 0.234786086, 0.110460133, 0.024882083,
  0.001792554, -1.941962051, -1.466065748, -0.998872513, -0.527597154, -0.042981381, 0.464063046, 0.998065366,
  1.534323770, 1.933982072, 0.453598456, 0.509581666, 0.567998401, 0.633985085, 0.712444177, 0.811216499,
  0.944336079, 1.139400991, 1.461606822,
  0.001761304, 0.020860902, 0.093526093, 0.215956602, 0.291300725, 0.238359240, 0.111552265, 0.024919016,
  0.001763853, -1.960657640, -1.478133616, -1.006655141, -0.533168619, -0.048925576, 0.453716433, 0.977326812,
  1.497371922, 1.892126250, 0.470750989, 0.525458607, 0.582406141, 0.646452261, 0.722154667, 0.816622001,
  0.942234146, 1.123290027, 1.417425907,
  0.002089763, 0.024399882, 0.106854202, 0.251652568, 0.367130252, 0.172478741, 0.053464971, 0.020106082,
  0.001823539, -1.929092914, -1.438805570, -0.957596636, -0.467751951, 0.067916865, 0.728282651, 1.348130162,
  1.645044866, 1.900158276, 0.493983348, 0.546800886, 0.602604639, 0.667426612, 0.744282819, 0.792511893,
  0.870330351, 1.070310749, 1.366770070,
  0.002376245, 0.029013029, 0.153044512, 0.292759940, 0.273847666, 0.176061416, 0.054142171, 0.016857778,
  0.001897243, -1.907019209, -1.404253303, -0.893091527, -0.360752254, 0.187051928, 0.738475114, 1.357180865,
  1.735259624, 1.892486508, 0.512507461, 0.564910102, 0.622538876, 0.669019982, 0.716771498, 0.785267267,
  0.861686931, 1.035490943, 1.328313473,
  0.002042745, 0.025041890, 0.116574540, 0.330559200, 0.309935643, 0.148226939, 0.050370421, 0.015226154,
  0.002022467, -1.929403636, -1.426449691, -0.930526481, -0.403130889, 0.195922555, 0.811039088, 1.384816902,
  1.770380766, 1.849631526, 0.520460921, 0.571922956, 0.626745691, 0.692571509, 0.734644319, 0.778697387,
  0.854495990, 1.015425545, 1.303780732,
  0.001900711, 0.023822507, 0.113280171, 0.324265502, 0.314079914, 0.153038021, 0.052248186, 0.015316842,
  0.002048147, -1.938737932, -1.433422699, -0.936875088, -0.411970752, 0.178949773, 0.785992817, 1.351759432,
  1.742500400, 1.825085083, 0.529882204, 0.580527211, 0.634280543, 0.698250029, 0.740527881, 0.784282757,
  0.857987876, 1.009725868, 1.283414898,
  0.005405466, 0.057318734, 0.204941605, 0.337001061, 0.277895984, 0.105393170, 0.012043980, -1.737657287,
  -1.178461960, -0.638082568, -0.102063761, 0.437416820, 0.977118098, 1.457910678, 0.559988688, 0.620206505,
  0.685068378, 0.760705484, 0.855331211, 0.985419904, 1.194819849,
  0.005199792, 0.056088589, 0.203540350, 0.338098513, 0.279596948, 0.105508475, 0.011967332, -1.740163689,
  -1.179412875, -0.638828063, -0.103899274, 0.432781813, 0.967459570, 1.442874450, 0.567949125, 0.627304228,
  0.691097184, 0.765259403, 0.857636356, 0.983773786, 1.184812436,
  0.005049631, 0.055208059, 0.202620491, 0.339088370, 0.280772572, 0.105394561, 0.011866316, -1.741080284,
  -1.179133152, -0.638484786, -0.104622819, 0.429505453, 0.959765401, 1.430979796, 0.575435088, 0.633898196,
  0.696629723, 0.769383883, 0.859658962, 0.982182754, 1.175714887,
  0.004915942, 0.054377938, 0.201610454, 0.339806990, 0.281971350, 0.105495144, 0.011822182, -1.741286158,
  -1.178484414, -0.638099890, -0.105610840, 0.425719019, 0.951409584, 1.417767073, 0.582328335, 0.639989736,
  0.701761618, 0.773236827, 0.861621091, 0.980933680, 1.167933855,
  0.004798145, 0.053658472, 0.200805367, 0.340542283, 0.282974734, 0.105453988, 0.011767011, -1.741101996,
  -1.177549954, -0.637422188, -0.106202223, 0.422565514, 0.944237062, 1.406249728, 0.588722599, 0.645635227,
  0.706521394, 0.776815753, 0.863453331, 0.979787383, 1.160877302,
  0.004675502, 0.052869224, 0.199726907, 0.341037689, 0.284186263, 0.105729120, 0.011775295, -1.741338532,
  -1.177197163, -0.637461131, -0.107595266, 0.418615408, 0.936380253, 1.394169237, 0.594567278, 0.650783139,
  0.710830847, 0.780020509, 0.865044729, 0.978671839, 1.154466217,
  0.004556451, 0.052090767, 0.198615927, 0.341420151, 0.285363430, 0.106144458, 0.011808816, -1.741697273,
  -1.177033210, -0.637706120, -0.109170946, 0.414564062, 0.928429116, 1.382389495, 0.599974244, 0.655537865,
  0.714803512, 0.782959463, 0.866478258, 0.977653829, 1.148613456,
  0.004439741, 0.051320963, 0.197444044, 0.341680390, 0.286599933, 0.106641256, 0.011873673, -1.742174007,
  -1.177023989, -0.638143314, -0.110957929, 0.410336615, 0.920554478, 1.370463272, 0.604988617, 0.659955717,
  0.718487199, 0.785678399, 0.867805862, 0.976697299, 1.143304580,
};
constexpr int kMany = 7, kDegree = 4;
constexpr double kLarge[3*kMany][kDegree + 1] = {
  {-5.6467954, -0.6639113, 0.6825779, 0.0311733, 0.1317011},
  {-2.8800654, 0.1433242, -0.7074774, 0.3125022, 0.0815389},
  {-1.6657068, 0.0019641, -0.3513579, 0.3632338, 0.0021186},
  {-0.9362571, -0.2086564, -0.1542072, 0.1475470, 0.0624379},
  {-1.1757678, 0.0755109, -0.2204626, -0.0355866, 0.1026162},
  {-2.4771332, 0.3370494, -0.1197445, -0.0102311, 0.0459849},
  {-5.0243288, 0.8817980, -1.3509905, 1.3096293, -0.1884873},
  {-1.4819096, -0.5397806, 0.3915303, -0.2083619, 0.0917298},
  {-1.0065137, -0.2149165, 0.0500752, -0.0731307, 0.0600875},
  {-0.5720346, -0.0015361, -0.1207316, 0.0308544, 0.0168635},
  {-0.0919314, -0.0295478, -0.0421484, 0.0522156, -0.0079050},
  {0.3979035, -0.0470255, -0.0433210, 0.1108537, -0.0199145},
  {0.8854088, -0.0392853, 0.0848558, -0.1097698, 0.0787380},
  {1.3341320, -0.1669665, 0.7552168, -0.7063013, 0.1094399},
  {-0.1177907, -0.3998366, -0.0358387, 0.0667648, -0.0094193},
  {-0.1356481, -0.2715558, 0.0286646, -0.0599523, 0.0264034},
  {-0.1499963, -0.1614396, -0.0112654, -0.0175721, 0.0147683},
  {-0.1450402, -0.0592108, -0.0207622, -0.0259318, 0.0130366},
  {-0.1376158, 0.0509598, -0.0470547, -0.0010197, -0.0054983},
  {-0.1273997, 0.1647741, -0.0964847, 0.0696373, -0.0341675},
  {-0.1056397, 0.3187567, -0.2061752, 0.1567734, -0.0307959},
};

constexpr int kMost = 14;

// Component j has the log density constant - precision (e - mean)^2/2.
struct Mixture {
  int size = 0;
  double constant[kMost], mean[kMost], precision[kMost];

  // The error of the last of 'nu' arrivals, or for nu = 0 of the next one
  // See bt::log_gamma::Mixture::draw().
  explicit Mixture(double nu) {
    if (!(nu >= 0. && nu == std::floor(nu))) throw std::domain_error("Invalid shape of a log-gamma law.");
    // Mean and variance of e: minus digamma and trigamma at the shape
    double at = std::max(nu, 1.), center = 0., variance = 0.;
    for (; at < 12.; at += 1.) {
      center += 1./at;
      variance += 1./(at*at);
    }
    const double r = 1./(at*at);
    center -= std::log(at) - .5/at - r*(1./12. - r*(1./120. - r*(1./252. - r/240.)));
    variance += 1./at + .5*r + r/at*(1./6. - r*(1./30. - r*(1./42. - r/30.)));
    const double sd = std::sqrt(variance);
    const auto add = [&](double log_weight, double mean, double own) {
      own *= sd;
      constant[size] = log_weight - std::log(own);
      this->mean[size] = center + sd*mean;
      precision[size++] = 1./(own*own);
    };
    if (nu < kFirst) {
      const int start = kStart[static_cast<int>(nu)], count = (kStart[static_cast<int>(nu) + 1] - start)/3;
      const double* x = kTable + start;
      for (int j = 0; j < count; ++j) add(std::log(x[j]), x[count + j], x[2*count + j]);
      return;
    }
    const double s = std::sqrt(kFirst/nu);
    double x[3*kMany], sum = 0.;
    for (int j = 0; j < 3*kMany; ++j) {
      x[j] = 0.;
      for (int k = kDegree; k >= 0; --k) x[j] = x[j]*s + kLarge[j][k];
    }
    for (int j = 0; j < kMany; ++j) sum += std::exp(x[j]);
    for (int j = 0; j < kMany; ++j) add(x[j] - std::log(sum), x[kMany + j], std::exp(x[2*kMany + j]));
  }

  // The component of a value e, drawn from its conditional probabilities
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Normal component of a negative log gamma error
  //'
  //' Used by `bt::reduced::RowLaw::arrivals()` for Poisson augmentation
  //' following Fruehwirth-Schnatter and colleagues (2009).
  //'
  //' @section Model and estimand of the conditional mixture label:
  //' Before conditioning on the count, the scaled waiting time
  //' \eqn{G=\lambda T} has law \eqn{\Gamma(a,1)} with shape \eqn{a}
  //' equal to the artificial count for the last arrival or one for the gap.
  //' For the error \eqn{e=-\log G}, approximate its density by
  //' \eqn{\sum_j p_j N(e;\mu_j,s_j^2)}. Draw the component given \eqn{e}.
  //'
  //' @section Derivation:
  //' 1. Substitution \eqn{G=\exp(-e)} has absolute Jacobian \eqn{\exp(-e)}:
  //'    \deqn{f(e)=\exp[-ae-\exp(-e)]/\Gamma(a).}
  //'    The first two derivatives at zero of
  //'    \eqn{\log E[e^{te}]=\log\Gamma(a-t)-\log\Gamma(a)}
  //'    give `center` \eqn{=-\psi(a)} and `variance` \eqn{=\psi_1(a)}.
  //'    `Mixture` recurs to argument at least 12 using
  //'    \eqn{\psi(a+1)=\psi(a)+1/a} and
  //'    \eqn{\psi_1(a+1)=\psi_1(a)-1/a^2}, then uses asymptotic series.
  //' 2. Table index zero denotes the gap. Indices 1 through 19 give
  //'    count-specific standardized means and SDs with their weights.
  //'    From 20, evaluate polynomials in \eqn{\sqrt{20/a}} for log
  //'    weights, means and log SDs. Normalize weights and undo the
  //'    standardization by multiplying by `sd` and adding `center` to means.
  //' 3. Bayes' rule cancels \eqn{1/\sqrt{2\pi}} but retains \eqn{1/s_j}.
  //'    With `constant` \eqn{=\log p_j-\log s_j} and `precision`
  //'    \eqn{=s_j^{-2}}, compute
  //'    \deqn{v_j=\log p_j-\log s_j-(e-\mu_j)^2/(2s_j^2),\qquad P(j\mid e)=\frac{\exp(v_j-\max v)}{\sum_k\exp(v_k-\max v)}.}
  //'    `u` selects an interval of the corresponding unnormalized lengths.
  //'
  //' @section What must not change:
  //' Keep the gap table distinct from the shape-one last arrival table.
  //' The fitted tables target small expected score error over the selected
  //' means. The grid checks do not guarantee a posterior error bound.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-latent-rows.R`
  //' * `maths/checks/row-identities.wl`
  //'
  //' @param e Observed error on the negative log scale.
  //' @param rng Random generator.
  //' @return Zero-based component index.
  //' @name bt::log_gamma::Mixture::draw
  //' @noRd
  template<class RNG>
  int draw(double e, RNG& rng) const {
    double value[kMost], top = -HUGE_VAL, sum = 0.;
    for (int j = 0; j < size; ++j) {
      const double z = e - mean[j];
      value[j] = constant[j] - .5*precision[j]*z*z;
      top = std::fmax(top, value[j]);
    }
    for (int j = 0; j < size; ++j) sum += value[j] = std::exp(value[j] - top);
    double u = sum*rng.uniform();
    for (int j = 0; j < size - 1; ++j) if ((u -= value[j]) < 0.) return j;
    return size - 1;
  }
};

} // namespace log_gamma
} // namespace bt
#endif
