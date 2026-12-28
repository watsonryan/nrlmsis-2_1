/**
 * @file dfn.cpp
 * @brief Build species profiles and integrate hydrostatic balance as in msis_dfn.F90.
 * @note Modified 2026-12-27 to reject invalid fitted scales and transition nodes.
 * @author Watson
 */

#include "msis21/detail/dfn.hpp"

#include <algorithm>
#include <cmath>
#include <span>

#include "msis21/detail/gfn.hpp"
#include "msis21/detail/utils.hpp"

namespace msis21::detail {

/** @brief Species coefficient layouts and hydrostatic spline integration. */
namespace {

/** @brief Zero-based start column for molecular nitrogen. */
inline constexpr int kN2Start = 25;
/** @brief Zero-based start column for molecular oxygen. */
inline constexpr int kO2Start = 35;
/** @brief Zero-based start column for atomic oxygen. */
inline constexpr int kO1Start = 45;
/** @brief Zero-based start column for helium. */
inline constexpr int kHeStart = 63;
/** @brief Zero-based start column for atomic hydrogen. */
inline constexpr int kH1Start = 73;
/** @brief Zero-based start column for argon. */
inline constexpr int kArStart = 83;
/** @brief Zero-based start column for atomic nitrogen. */
inline constexpr int kN1Start = 93;
/** @brief Zero-based start column for anomalous oxygen. */
inline constexpr int kOaStart = 103;
/** @brief Zero-based start column for nitric oxide. */
inline constexpr int kNoStart = 113;

/**
 * @brief Look up a basis weight by species, parameter and term.
 * @param parameters Loaded model coefficients.
 * @param subset_start First zero-based column of the species block.
 * @param row Zero-based basis index.
 * @param col_local Parameter index relative to the start of that block.
 * @return Fitted coefficient from the column-major parameter table.
 */
double subset_beta_at(const Parameters& parameters, int subset_start, int row, int col_local) {
  const int col = subset_start + col_local;
  return parameters.beta[static_cast<std::size_t>(row) +
                         static_cast<std::size_t>(col) * parameters.rows];
}

/**
 * @brief Evaluate the linear fit for one density-profile parameter.
 * @param parameters Loaded model coefficients.
 * @param subset_start First zero-based column of the species block.
 * @param col_local Parameter index relative to the start of that block.
 * @param gf Masked basis vector for the current atmospheric column.
 * @return Contribution before nonlinear forcing is added.
 */
double subset_linear_dot(const Parameters& parameters,
                         int subset_start,
                         int col_local,
                         const std::array<double, kMaxBasisFunctions>& gf) {
  double sum = 0.0;
  for (int row = 0; row <= kMbf; ++row) {
    sum += subset_beta_at(parameters, subset_start, row, col_local) * gf[static_cast<std::size_t>(row)];
  }
  return sum;
}

/**
 * @brief Locate a species parameter in the full coefficient table.
 * @param parameters Loaded model coefficients.
 * @param subset_start First zero-based column of the species block.
 * @param col_local Parameter index relative to the start of that block.
 * @return Pointer to the first row, valid while the coefficient storage is unchanged.
 */
const double* subset_column_beta_ptr(const Parameters& parameters, int subset_start, int col_local) {
  const int col = subset_start + col_local;
  return &parameters.beta[static_cast<std::size_t>(col) * parameters.rows];
}

/**
 * @brief Locate the daily and storm-time geomagnetic fit for one species parameter.
 * @param parameters Loaded model coefficients.
 * @param subset_start First zero-based column of the species block.
 * @param col_local Parameter index relative to the start of that block.
 * @return Pointer to kNmag coefficients within the selected column.
 */
const double* subset_geomag_params_ptr(const Parameters& parameters, int subset_start, int col_local) {
  return subset_column_beta_ptr(parameters, subset_start, col_local) + static_cast<std::size_t>(kCmag);
}

/**
 * @brief Locate the universal-time fit for one species parameter.
 * @param parameters Loaded model coefficients.
 * @param subset_start First zero-based column of the species block.
 * @param col_local Parameter index relative to the start of that block.
 * @return Pointer to kNut coefficients within the selected column.
 */
const double* subset_ut_params_ptr(const Parameters& parameters, int subset_start, int col_local) {
  return subset_column_beta_ptr(parameters, subset_start, col_local) + static_cast<std::size_t>(kCut);
}

/**
 * @brief Extract drivers for the daily and storm-time geomagnetic responses.
 * @param basis Full basis from GlobeCalculator::globe().
 * @return Ap departures, a reserved slot, four phases and the absolute latitude.
 */
std::array<double, 13> geomag_bf_slice(const std::array<double, kMaxBasisFunctions>& basis) {
  std::array<double, 13> out{};
  for (int i = 0; i < 13; ++i) {
    out[static_cast<std::size_t>(i)] = basis[static_cast<std::size_t>(kCmag + i)];
  }
  return out;
}

/**
 * @brief Extract the latitude dependence of the geomagnetic response.
 * @param basis Full basis from GlobeCalculator::globe().
 * @return Associated Legendre values with degrees zero through six stored together for each
 *   order.
 */
std::array<double, 14> geomag_plg_slice(const std::array<double, kMaxBasisFunctions>& basis) {
  std::array<double, 14> out{};
  for (int i = 0; i < 14; ++i) {
    out[static_cast<std::size_t>(i)] = basis[static_cast<std::size_t>(kCmag + 13 + i)];
  }
  return out;
}

/**
 * @brief Extract the arguments for universal-time forcing.
 * @param basis Full basis from GlobeCalculator::globe().
 * @return Time and longitude phases, mean flux departure and the required latitude functions in
 *   NRL order.
 */
std::array<double, 9> ut_bf_slice(const std::array<double, kMaxBasisFunctions>& basis) {
  std::array<double, 9> out{};
  for (int i = 0; i < 9; ++i) {
    out[static_cast<std::size_t>(i)] = basis[static_cast<std::size_t>(kCut + i)];
  }
  return out;
}

/**
 * @brief Sum supported spline contributions without shifting weights at the lower boundary.
 * @param coeff Spline or integral coefficients in increasing knot order.
 * @param b Active interval and local basis weights.
 * @param order Order of the basis to evaluate.
 * @param rel_min First relative index to include, ending at offset zero.
 * @return Weighted sum omitting coefficient indices outside the profile.
 */
double spline_sum_rel(const std::array<double, kNl + 1>& coeff, const BsplineResult& b, int order, int rel_min) {
  double sum = 0.0;
  for (int rel = rel_min; rel <= 0; ++rel) {
    const int idx = b.i + rel;
    if (idx >= 0 && idx <= kNl) {
      sum += coeff[static_cast<std::size_t>(idx)] * b.value(rel, order);
    }
  }
  return sum;
}

/**
 * @brief Evaluate the second reciprocal-temperature integral at a mass-transition node.
 * @param z Geopotential height in kilometres.
 * @param tpro Temperature profile and integration constants.
 * @param eta_tn Reciprocal temperature knot spans used below the Bates join.
 * @return Second integral in km²/K with a common reference on both sides of the join.
 */
double wz_at(double z, const TnParm& tpro, const EtaTable& eta_tn) {
  const double delz = z - kZetaB;
  if (z < kZetaB) {
    const auto b = bspline(z, kNodesTN, kNd + 2, 6, eta_tn);
    return spline_sum_rel(tpro.gamma, b, 6, -5) + tpro.cvs * delz + tpro.cws;
  }
  return (0.5 * delz * delz + dilog(tpro.b * std::exp(-tpro.sigma * delz)) / tpro.sigmasq) / tpro.tex +
         tpro.cvb * delz + tpro.cwb;
}

/**
 * @brief Precompute reciprocal knot spans for temperature and its two integrals.
 * @return Entries for orders two through six at every temperature coefficient index.
 */
EtaTable make_eta_tn() {
  EtaTable eta{};
  for (int k = 2; k <= 6; ++k) {
    for (int j = 0; j <= kNl; ++j) {
      eta[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)] =
          1.0 / (kNodesTN[static_cast<std::size_t>(j + k - 1)] - kNodesTN[static_cast<std::size_t>(j)]);
    }
  }
  return eta;
}

/**
 * @brief Precompute reciprocal knot spans for a species log-density spline.
 * @param nodes Increasing knot heights in geopotential kilometres.
 * @param nd Last zero-based knot index.
 * @param kmax Maximum order required by this species.
 * @return Basis recurrence denominators stored as reciprocals by knot index and order.
 */
EtaTable make_eta_generic(std::span<const double> nodes, int nd, int kmax) {
  EtaTable eta{};
  for (int k = 2; k <= kmax; ++k) {
    for (int j = 0; j <= (nd - k + 1); ++j) {
      eta[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)] =
          1.0 / (nodes[static_cast<std::size_t>(j + k - 1)] - nodes[static_cast<std::size_t>(j)]);
    }
  }
  return eta;
}

/**
 * @brief Evaluate the cubic atomic oxygen or nitric oxide spline below its hydrostatic join.
 * @param cf Fitted coefficients followed by the two determined from continuity.
 * @param b Active interval and basis weights at the requested height.
 * @return Natural logarithm of the number density in m⁻³.
 */
double spline_species_value(const std::array<double, kNsplO1 + 2>& cf, const BsplineResult& b) {
  double sum = 0.0;
  for (int rel = -3; rel <= 0; ++rel) {
    const int idx = b.i + rel;
    if (idx >= 0 && idx < static_cast<int>(cf.size())) {
      sum += cf[static_cast<std::size_t>(idx)] * b.value(rel, 4);
    }
  }
  return sum;
}

}  // namespace

double pwmp(double z,
            const std::array<double, 5>& zm,
            const std::array<double, 5>& m,
            const std::array<double, 5>& dmdz) {
  if (z >= zm[4]) {
    return m[4];
  }
  if (z <= zm[0]) {
    return m[0];
  }

  for (int inode = 0; inode <= 3; ++inode) {
    if (z < zm[static_cast<std::size_t>(inode + 1)]) {
      return m[static_cast<std::size_t>(inode)] +
             dmdz[static_cast<std::size_t>(inode)] *
                 (z - zm[static_cast<std::size_t>(inode)]);
    }
  }

  return m[4];
}

double dfnx(double z,
            double tnz,
            double lndtotz,
            double vz,
            double wz,
            double hrfact,
            const TnParm& /*tpro*/,
            const DnParm& dpro) {
  if (z < dpro.zmin) {
    return kDmissing;
  }

  if (dpro.ispec == 9) {
    const double ln_d =
        dpro.lndref - (z - dpro.zref) / kHoa - dpro.c * std::exp(-(z - dpro.zeta_c) / dpro.hc);
    return std::exp(ln_d);
  }

  if (dpro.ispec == 10 && dpro.lndref == 0.0) {
    return kDmissing;
  }

  double ccor = 0.0;
  switch (dpro.ispec) {
    case 2:
    case 3:
    case 5:
    case 7:
      ccor = dpro.r * (1.0 + std::tanh((z - dpro.zeta_r) / (hrfact * dpro.hr)));
      break;
    case 4:
    case 6:
    case 8:
    case 10:
      ccor = -dpro.c * std::exp(-(z - dpro.zeta_c) / dpro.hc) +
             dpro.r * (1.0 + std::tanh((z - dpro.zeta_r) / (hrfact * dpro.hr)));
      break;
    default:
      break;
  }

  if (z < dpro.zhyd) {
    switch (dpro.ispec) {
      case 2:
      case 3:
      case 5:
      case 7:
        return std::exp(lndtotz + dpro.lnphi_f + ccor);
      case 4: {
        static const EtaTable eta_o1 = make_eta_generic(kNodesO1, kNdO1, 4);
        const auto b = bspline(z, kNodesO1, kNdO1, 4, eta_o1);
        return std::exp(spline_species_value(dpro.cf, b));
      }
      case 10: {
        static const EtaTable eta_no = make_eta_generic(kNodesNO, kNdNo, 4);
        const auto b = bspline(z, kNodesNO, kNdNo, 4, eta_no);
        return std::exp(spline_species_value(dpro.cf, b));
      }
      default:
        return kDmissing;
    }
  }

  const double mz = pwmp(z, dpro.zeta_mi, dpro.mi, dpro.ami);
  double ihyd = mz * vz - dpro.izref;
  if (z > dpro.zeta_mi[0] && z < dpro.zeta_mi[4]) {
    int i = 0;
    for (int i1 = 1; i1 <= 3; ++i1) {
      if (z < dpro.zeta_mi[static_cast<std::size_t>(i1)]) {
        break;
      }
      i = i1;
    }
    ihyd -= (dpro.ami[static_cast<std::size_t>(i)] * wz + dpro.xmi[static_cast<std::size_t>(i)]);
  } else if (z >= dpro.zeta_mi[4]) {
    ihyd -= dpro.xmi[4];
  }

  double ln_d = dpro.lndref - ihyd * kG0DivKb + ccor;
  ln_d = std::exp(ln_d) * dpro.tref / tnz;
  return ln_d;
}

std::optional<DnParm> dfnparm(int ispec,
                              const std::array<double, kMaxBasisFunctions>& gf,
                              const std::array<bool, kMaxBasisFunctions>& swg,
                              const Parameters& parameters,
                              const TnParm& tpro) {
  DnParm dpro{};
  dpro.ispec = ispec;
  static const EtaTable eta_tn = make_eta_tn();
  const auto bf_mag = geomag_bf_slice(gf);
  const auto plg_mag = geomag_plg_slice(gf);
  const auto bf_ut = ut_bf_slice(gf);
  std::array<bool, kNmag> swg_mag{};
  std::array<bool, kNut> swg_ut{};
  for (int i = 0; i < kNmag; ++i) {
    swg_mag[static_cast<std::size_t>(i)] = swg[static_cast<std::size_t>(kCmag + i)];
  }
  for (int i = 0; i < kNut; ++i) {
    swg_ut[static_cast<std::size_t>(i)] = swg[static_cast<std::size_t>(kCut + i)];
  }

  auto dyn_terms = [&](int subset_start, int col_local, double sflux_fact) {
    double r = subset_linear_dot(parameters, subset_start, col_local, gf);
    r += sfluxmod_raw(col_local, gf, subset_column_beta_ptr(parameters, subset_start, col_local), sflux_fact, swg);
    r += geomag_raw(subset_geomag_params_ptr(parameters, subset_start, col_local), bf_mag, plg_mag, swg_mag);
    r += utdep_raw(subset_ut_params_ptr(parameters, subset_start, col_local), bf_ut, swg_ut);
    return r;
  };

  switch (ispec) {
    case 2:
      dpro.lnphi_f = kLnVmr[2 - 1];
      dpro.lndref = tpro.lndtot_f + dpro.lnphi_f;
      dpro.zref = kZetaF;
      dpro.zmin = -1.0;
      dpro.zhyd = kZetaF;
      dpro.zeta_m = subset_linear_dot(parameters, kN2Start, 1, gf);
      dpro.hml = subset_beta_at(parameters, kN2Start, 0, 2);
      dpro.hmu = subset_beta_at(parameters, kN2Start, 0, 3);
      dpro.r = 0.0;
      dpro.zeta_r = subset_beta_at(parameters, kN2Start, 0, 8);
      dpro.hr = subset_beta_at(parameters, kN2Start, 0, 9);
      break;
    case 3:
      dpro.lnphi_f = kLnVmr[3 - 1];
      dpro.lndref = tpro.lndtot_f + dpro.lnphi_f;
      dpro.zref = kZetaF;
      dpro.zmin = -1.0;
      dpro.zhyd = kZetaF;
      dpro.zeta_m = subset_beta_at(parameters, kO2Start, 0, 1);
      dpro.hml = subset_beta_at(parameters, kO2Start, 0, 2);
      dpro.hmu = subset_beta_at(parameters, kO2Start, 0, 3);
      dpro.r = subset_linear_dot(parameters, kO2Start, 7, gf);
      dpro.r += geomag_raw(subset_geomag_params_ptr(parameters, kO2Start, 7), bf_mag, plg_mag, swg_mag);
      dpro.zeta_r = subset_beta_at(parameters, kO2Start, 0, 8);
      dpro.hr = subset_beta_at(parameters, kO2Start, 0, 9);
      break;
    case 4:
      dpro.lndref = subset_linear_dot(parameters, kO1Start, 0, gf);
      dpro.zref = kZetaA;
      dpro.zmin = 50.0;
      dpro.zhyd = kZetaA;
      dpro.zeta_m = subset_beta_at(parameters, kO1Start, 0, 1);
      dpro.hml = subset_beta_at(parameters, kO1Start, 0, 2);
      dpro.hmu = subset_beta_at(parameters, kO1Start, 0, 3);
      dpro.c = subset_linear_dot(parameters, kO1Start, 4, gf);
      dpro.zeta_c = subset_beta_at(parameters, kO1Start, 0, 5);
      dpro.hc = subset_beta_at(parameters, kO1Start, 0, 6);
      dpro.r = dyn_terms(kO1Start, 7, 0.0);
      dpro.zeta_r = subset_beta_at(parameters, kO1Start, 0, 8);
      dpro.hr = subset_beta_at(parameters, kO1Start, 0, 9);
      break;
    case 5:
      dpro.lnphi_f = kLnVmr[5 - 1];
      dpro.lndref = tpro.lndtot_f + dpro.lnphi_f;
      dpro.zref = kZetaF;
      dpro.zmin = -1.0;
      dpro.zhyd = kZetaF;
      dpro.zeta_m = subset_beta_at(parameters, kHeStart, 0, 1);
      dpro.hml = subset_beta_at(parameters, kHeStart, 0, 2);
      dpro.hmu = subset_beta_at(parameters, kHeStart, 0, 3);
      dpro.r = dyn_terms(kHeStart, 7, 1.0);
      dpro.zeta_r = subset_beta_at(parameters, kHeStart, 0, 8);
      dpro.hr = subset_beta_at(parameters, kHeStart, 0, 9);
      break;
    case 6:
      dpro.lndref = subset_linear_dot(parameters, kH1Start, 0, gf);
      dpro.zref = kZetaA;
      dpro.zmin = 75.0;
      dpro.zhyd = kZetaF;
      dpro.zeta_m = subset_beta_at(parameters, kH1Start, 0, 1);
      dpro.hml = subset_beta_at(parameters, kH1Start, 0, 2);
      dpro.hmu = subset_beta_at(parameters, kH1Start, 0, 3);
      dpro.c = subset_linear_dot(parameters, kH1Start, 4, gf);
      dpro.zeta_c = subset_linear_dot(parameters, kH1Start, 5, gf);
      dpro.hc = subset_beta_at(parameters, kH1Start, 0, 6);
      dpro.r = dyn_terms(kH1Start, 7, 0.0);
      dpro.zeta_r = subset_beta_at(parameters, kH1Start, 0, 8);
      dpro.hr = subset_beta_at(parameters, kH1Start, 0, 9);
      break;
    case 7:
      dpro.lnphi_f = kLnVmr[7 - 1];
      dpro.lndref = tpro.lndtot_f + dpro.lnphi_f;
      dpro.zref = kZetaF;
      dpro.zmin = -1.0;
      dpro.zhyd = kZetaF;
      dpro.zeta_m = subset_beta_at(parameters, kArStart, 0, 1);
      dpro.hml = subset_beta_at(parameters, kArStart, 0, 2);
      dpro.hmu = subset_beta_at(parameters, kArStart, 0, 3);
      dpro.r = subset_linear_dot(parameters, kArStart, 7, gf);
      dpro.r += geomag_raw(subset_geomag_params_ptr(parameters, kArStart, 7), bf_mag, plg_mag, swg_mag);
      dpro.r += utdep_raw(subset_ut_params_ptr(parameters, kArStart, 7), bf_ut, swg_ut);
      dpro.zeta_r = subset_beta_at(parameters, kArStart, 0, 8);
      dpro.hr = subset_beta_at(parameters, kArStart, 0, 9);
      break;
    case 8:
      dpro.lndref = subset_linear_dot(parameters, kN1Start, 0, gf);
      dpro.lndref += sfluxmod_raw(0, gf, subset_column_beta_ptr(parameters, kN1Start, 0), 0.0, swg);
      dpro.lndref += geomag_raw(subset_geomag_params_ptr(parameters, kN1Start, 0), bf_mag, plg_mag, swg_mag);
      dpro.lndref += utdep_raw(subset_ut_params_ptr(parameters, kN1Start, 0), bf_ut, swg_ut);
      dpro.zref = kZetaB;
      dpro.zmin = 90.0;
      dpro.zhyd = kZetaF;
      dpro.zeta_m = subset_beta_at(parameters, kN1Start, 0, 1);
      dpro.hml = subset_beta_at(parameters, kN1Start, 0, 2);
      dpro.hmu = subset_beta_at(parameters, kN1Start, 0, 3);
      dpro.c = subset_beta_at(parameters, kN1Start, 0, 4);
      dpro.zeta_c = subset_beta_at(parameters, kN1Start, 0, 5);
      dpro.hc = subset_beta_at(parameters, kN1Start, 0, 6);
      dpro.r = subset_linear_dot(parameters, kN1Start, 7, gf);
      dpro.zeta_r = subset_beta_at(parameters, kN1Start, 0, 8);
      dpro.hr = subset_beta_at(parameters, kN1Start, 0, 9);
      break;
    case 9:
      dpro.lndref = subset_linear_dot(parameters, kOaStart, 0, gf);
      dpro.lndref += geomag_raw(subset_geomag_params_ptr(parameters, kOaStart, 0), bf_mag, plg_mag, swg_mag);
      dpro.zref = kZetaB;
      dpro.zmin = 120.0;
      dpro.zhyd = 0.0;
      dpro.c = subset_beta_at(parameters, kOaStart, 0, 4);
      dpro.zeta_c = subset_beta_at(parameters, kOaStart, 0, 5);
      dpro.hc = subset_beta_at(parameters, kOaStart, 0, 6);
      if (!std::isfinite(dpro.lndref) || dpro.hc <= 0.0) {
        return std::nullopt;
      }
      return dpro;
    case 10:
      if (subset_beta_at(parameters, kNoStart, 0, 0) == 0.0) {
        dpro.lndref = 0.0;
        return dpro;
      }
      dpro.lndref = subset_linear_dot(parameters, kNoStart, 0, gf);
      dpro.lndref += geomag_raw(subset_geomag_params_ptr(parameters, kNoStart, 0), bf_mag, plg_mag, swg_mag);
      dpro.zref = kZetaB;
      dpro.zmin = 72.5;
      dpro.zhyd = kZetaB;
      dpro.zeta_m = subset_linear_dot(parameters, kNoStart, 1, gf);
      dpro.hml = subset_linear_dot(parameters, kNoStart, 2, gf);
      dpro.hmu = subset_linear_dot(parameters, kNoStart, 3, gf);
      dpro.c = subset_linear_dot(parameters, kNoStart, 4, gf);
      dpro.c += geomag_raw(subset_geomag_params_ptr(parameters, kNoStart, 4), bf_mag, plg_mag, swg_mag);
      dpro.zeta_c = subset_linear_dot(parameters, kNoStart, 5, gf);
      dpro.hc = subset_linear_dot(parameters, kNoStart, 6, gf);
      dpro.r = subset_linear_dot(parameters, kNoStart, 7, gf);
      dpro.zeta_r = subset_linear_dot(parameters, kNoStart, 8, gf);
      dpro.hr = subset_linear_dot(parameters, kNoStart, 9, gf);
      break;
    default:
      return std::nullopt;
  }

  const bool chapman = ispec == 4 || ispec == 6 || ispec == 8 || ispec == 10;
  if (!std::isfinite(dpro.lndref) || !std::isfinite(dpro.r) ||
      !std::isfinite(dpro.zeta_r) || !std::isfinite(dpro.hr) || dpro.hr <= 0.0 ||
      (chapman && (!std::isfinite(dpro.c) || !std::isfinite(dpro.zeta_c) ||
                   !std::isfinite(dpro.hc) || dpro.hc <= 0.0))) {
    return std::nullopt;
  }

  dpro.zeta_mi[0] = dpro.zeta_m - 2.0 * dpro.hml;
  dpro.zeta_mi[1] = dpro.zeta_m - dpro.hml;
  dpro.zeta_mi[2] = dpro.zeta_m;
  dpro.zeta_mi[3] = dpro.zeta_m + dpro.hmu;
  dpro.zeta_mi[4] = dpro.zeta_m + 2.0 * dpro.hmu;
  dpro.mi[0] = kMbar;
  dpro.mi[4] = kSpecMass[static_cast<std::size_t>(ispec - 1)];
  dpro.mi[2] = (dpro.mi[0] + dpro.mi[4]) / 2.0;
  const double delm = std::tanh(1.0) * (dpro.mi[4] - dpro.mi[0]) / 2.0;
  dpro.mi[1] = dpro.mi[2] - delm;
  dpro.mi[3] = dpro.mi[2] + delm;
  for (int i = 0; i <= 3; ++i) {
    const double width = dpro.zeta_mi[i + 1] - dpro.zeta_mi[i];
    if (!std::isfinite(width) || width <= 0.0) {
      return std::nullopt;
    }
    dpro.ami[i] = (dpro.mi[i + 1] - dpro.mi[i]) / width;
  }
  for (int i = 0; i <= 4; ++i) {
    dpro.wmi[static_cast<std::size_t>(i)] = wz_at(dpro.zeta_mi[static_cast<std::size_t>(i)], tpro, eta_tn);
  }
  dpro.xmi[0] = -dpro.ami[0] * dpro.wmi[0];
  for (int i = 1; i <= 3; ++i) {
    dpro.xmi[static_cast<std::size_t>(i)] =
        dpro.xmi[static_cast<std::size_t>(i - 1)] -
        dpro.wmi[static_cast<std::size_t>(i)] * (dpro.ami[static_cast<std::size_t>(i)] - dpro.ami[static_cast<std::size_t>(i - 1)]);
  }
  dpro.xmi[4] = dpro.xmi[3] + dpro.wmi[4] * dpro.ami[3];

  if (dpro.zref == kZetaF) {
    dpro.tref = tpro.tzeta_f;
    dpro.izref = kMbar * tpro.vzeta_f;
  } else if (dpro.zref == kZetaB) {
    dpro.tref = tpro.tb0;
    dpro.izref = 0.0;
    if (kZetaB > dpro.zeta_mi[0] && kZetaB < dpro.zeta_mi[4]) {
      int i = 0;
      for (int i1 = 1; i1 <= 3; ++i1) {
        if (kZetaB < dpro.zeta_mi[static_cast<std::size_t>(i1)]) {
          break;
        }
        i = i1;
      }
      dpro.izref -= dpro.xmi[static_cast<std::size_t>(i)];
    } else {
      dpro.izref -= dpro.xmi[4];
    }
  } else if (dpro.zref == kZetaA) {
    const double mzref = pwmp(dpro.zref, dpro.zeta_mi, dpro.mi, dpro.ami);
    dpro.tref = tpro.tzeta_a;
    dpro.izref = mzref * tpro.vzeta_a;
    if (kZetaA > dpro.zeta_mi[0] && kZetaA < dpro.zeta_mi[4]) {
      int i = 0;
      for (int i1 = 1; i1 <= 3; ++i1) {
        if (kZetaA < dpro.zeta_mi[static_cast<std::size_t>(i1)]) {
          break;
        }
        i = i1;
      }
      dpro.izref -= (dpro.ami[static_cast<std::size_t>(i)] * tpro.wzeta_a + dpro.xmi[static_cast<std::size_t>(i)]);
    } else {
      dpro.izref -= dpro.xmi[4];
    }
  }

  if (ispec == 4) {
    for (int izf = 0; izf <= (kNsplO1 - 1); ++izf) {
      dpro.cf[static_cast<std::size_t>(izf)] = subset_linear_dot(parameters, kO1Start, izf + 10, gf);
    }
    const double cterm = dpro.c * std::exp(-(dpro.zref - dpro.zeta_c) / dpro.hc);
    const double rterm0 = std::tanh((dpro.zref - dpro.zeta_r) / (kHRfactO1ref * dpro.hr));
    const double rterm = dpro.r * (1.0 + rterm0);
    const double mzref = pwmp(dpro.zref, dpro.zeta_mi, dpro.mi, dpro.ami);
    const double bc1 = dpro.lndref - cterm + rterm - dpro.cf[7] * kC1o1Adj[0];
    const double bc2 = -mzref * kG0DivKb / tpro.tzeta_a - tpro.dlntdz_a + cterm / dpro.hc +
                       rterm * (1.0 - rterm0) / dpro.hr * kDHRfactO1ref - dpro.cf[7] * kC1o1Adj[1];
    dpro.cf[8] = bc1 * kC1o1[0] + bc2 * kC1o1[1];
    dpro.cf[9] = bc1 * kC1o1[2] + bc2 * kC1o1[3];
  }

  if (ispec == 10) {
    for (int izf = 0; izf <= (kNsplNo - 1); ++izf) {
      dpro.cf[static_cast<std::size_t>(izf)] = subset_linear_dot(parameters, kNoStart, izf + 10, gf);
      dpro.cf[static_cast<std::size_t>(izf)] +=
          geomag_raw(subset_geomag_params_ptr(parameters, kNoStart, izf + 10), bf_mag, plg_mag, swg_mag);
    }
    const double cterm = dpro.c * std::exp(-(dpro.zref - dpro.zeta_c) / dpro.hc);
    const double rterm0 = std::tanh((dpro.zref - dpro.zeta_r) / (kHRfactNOref * dpro.hr));
    const double rterm = dpro.r * (1.0 + rterm0);
    const double mzref = pwmp(dpro.zref, dpro.zeta_mi, dpro.mi, dpro.ami);
    const double bc1 = dpro.lndref - cterm + rterm - dpro.cf[7] * kC1noAdj[0];
    const double bc2 = -mzref * kG0DivKb / tpro.tb0 - tpro.tgb0 / tpro.tb0 + cterm / dpro.hc +
                       rterm * (1.0 - rterm0) / dpro.hr * kDHRfactNOref - dpro.cf[7] * kC1noAdj[1];
    dpro.cf[8] = bc1 * kC1no[0] + bc2 * kC1no[1];
    dpro.cf[9] = bc1 * kC1no[2] + bc2 * kC1no[3];
  }

  const auto finite = [](double value) { return std::isfinite(value); };
  if (!finite(dpro.izref) || !std::ranges::all_of(dpro.xmi, finite) ||
      !std::ranges::all_of(dpro.cf, finite)) {
    return std::nullopt;
  }
  return dpro;
}

}  // namespace msis21::detail
