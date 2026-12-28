/**
 * @file calc.cpp
 * @brief Evaluate temperature, species concentrations and mass density from MSISCALC inputs.
 * @note Modified 2026-12-25 to retain double-precision drivers, validate inputs
 *       and outputs and separate vertical profile construction from sampling.
 * @note Modified 2026-12-27 to validate reference temperatures and species before publication.
 * @author Watson
 */

#include "msis21/detail/calc.hpp"

#include <array>
#include <cmath>
#include <initializer_list>
#include <limits>

#include "msis21/detail/constants.hpp"
#include "msis21/detail/dfn.hpp"
#include "msis21/detail/gfn.hpp"
#include "msis21/detail/parm_reader.hpp"
#include "msis21/detail/tfn.hpp"
#include "msis21/detail/utils.hpp"

namespace msis21::detail {

/** @brief Input validation and profile construction helpers. */
namespace {

/**
 * @brief Test whether a driver is finite and falls within its closed interval.
 * @param value Driver to validate.
 * @param min Inclusive lower bound.
 * @param max Inclusive upper bound.
 * @return True if the value is finite and within both limits.
 */
bool in_range(double value, double min, double max) {
  return std::isfinite(value) && value >= min && value <= max;
}

/**
 * @brief Check time, location and space weather independently of the sampling altitude.
 * @param in Legacy inputs including optional Ap history.
 * @param storm Whether this mask requires the full seven-entry Ap array.
 * @return True if all supplied drivers meet the interface limits and any required history is
 *   present.
 */
bool validate_drivers(const Input& in, bool storm) {
  const int day = in.iyd % 1000;
  // Retain the documented weather limits independently of the kernel's precision.
  constexpr double max_weather = std::numeric_limits<float>::max();
  constexpr double min_flux = std::numeric_limits<float>::min();
  // Accept both signed east longitude and the 0–360 convention in the NRL fixtures.
  if (day < 1 || day > 366 || !in_range(in.sec, 0.0, 86400.0) ||
      !in_range(in.glat_deg, -90.0, 90.0) || !in_range(in.glon_deg, -180.0, 360.0) ||
      !in_range(in.stl_hr, 0.0, 24.0) || !in_range(in.f107a, min_flux, max_weather) ||
      !in_range(in.f107, min_flux, max_weather) || !in_range(in.ap, 0.0, max_weather)) {
    return false;
  }
  if (!in.has_ap_history) {
    return !storm;
  }
  for (double value : in.ap_history) {
    if (!in_range(value, 0.0, max_weather)) {
      return false;
    }
  }
  return true;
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
 * @brief Assign a common switch value to a contiguous harmonic block.
 * @param[in,out] swg Per-term mask being assembled.
 * @param begin First zero-based row to update.
 * @param end Last zero-based row to update, inclusive.
 * @param value True to enable the terms, false to suppress them.
 */
void set_range(BasisMask& swg, int begin, int end, bool value) {
  for (int i = begin; i <= end; ++i) {
    swg[static_cast<std::size_t>(i)] = value;
  }
}

/**
 * @brief Assign a common switch value to terms scattered across coefficient blocks.
 * @param[in,out] swg Per-term mask being assembled.
 * @param idx Zero-based rows affected by the same legacy switch.
 * @param value True to enable the terms, false to suppress them.
 */
void set_indices(BasisMask& swg, std::initializer_list<int> idx, bool value) {
  for (const int i : idx) {
    swg[static_cast<std::size_t>(i)] = value;
  }
}

/**
 * @brief Expand the 25 legacy switches into individual main effects and cross terms.
 * @param options Validated legacy switches, including the geomagnetic mode in switch 9.
 * @return Term mask in coefficient-row order with the constant basis enabled.
 */
BasisMask legacy_switches_to_basis(const Options& options) {
  BasisMask swg;
  swg.fill(true);

  std::array<double, 25> swleg{};
  std::array<double, 25> swc{};
  for (int i = 0; i < 25; ++i) {
    const double sv = static_cast<double>(options.switches.legacy[static_cast<std::size_t>(i)]);
    swleg[static_cast<std::size_t>(i)] = std::fmod(sv, 2.0);
    swc[static_cast<std::size_t>(i)] =
        (std::abs(sv) == 1.0 || std::abs(sv) == 2.0) ? 1.0 : 0.0;
  }

  swg[0] = true;
  set_range(swg, kCsfx, kCsfx + kNsfx - 1, swleg[0] == 1.0);
  swg[310] = (swleg[0] == 1.0);
  set_range(swg, 1, 6, swleg[1] == 1.0);
  set_range(swg, 304, 305, swleg[1] == 1.0);
  set_range(swg, 311, 312, swleg[1] == 1.0);
  set_range(swg, 313, 314, swleg[1] == 1.0);
  set_indices(swg, {7, 8, 11, 12, 15, 16, 19, 20}, swleg[2] == 1.0);
  set_range(swg, 306, 307, swleg[2] == 1.0);
  set_indices(swg, {21, 22, 25, 26, 29, 30, 33, 34}, swleg[3] == 1.0);
  set_range(swg, 308, 309, swleg[3] == 1.0);
  set_indices(swg, {9, 10, 13, 14, 17, 18}, swleg[4] == 1.0);
  set_indices(swg, {23, 24, 27, 28, 31, 32}, swleg[5] == 1.0);
  set_range(swg, 35, 94, swleg[6] == 1.0);
  set_range(swg, 300, 303, swleg[6] == 1.0);
  set_range(swg, 95, 144, swleg[7] == 1.0);
  set_range(swg, 145, 184, swleg[13] == 1.0);
  set_range(swg, kCmag, kCmag + 1, false);
  if ((swleg[8] > 0.0) || (swleg[12] == 1.0)) {
    swg[static_cast<std::size_t>(kCmag)] = true;
    swg[static_cast<std::size_t>(kCmag + 1)] = true;
  }
  if (swleg[8] < 0.0) {
    swg[static_cast<std::size_t>(kCmag)] = false;
    swg[static_cast<std::size_t>(kCmag + 1)] = true;
  }
  set_range(swg, kCmag + 2, kCmag + 12, swleg[8] == 1.0);
  set_range(swg, kCmag + 28, kCmag + 40, swleg[8] == -1.0);
  set_range(swg, kCspw, kCsfx - 1, (swleg[10] == 1.0) && (swleg[9] == 1.0));
  set_range(swg, kCut, kCut + kNut - 1, (swleg[11] == 1.0) && (swleg[9] == 1.0));
  set_range(swg, kCmag + 13, kCmag + 25, (swleg[12] == 1.0) && (swleg[9] == 1.0));
  set_range(swg, kCmag + 41, kCmag + 53, (swleg[12] == 1.0) && (swleg[9] == 1.0));

  set_range(swg, kCsfxMod, kCsfxMod + kNsfxMod - 1, swc[0] == 1.0);
  if (swc[0] == 0.0) {
    set_range(swg, 302, 303, false);
    set_range(swg, 304, 305, false);
    set_range(swg, 306, 307, false);
    set_range(swg, 308, 309, false);
    set_range(swg, 311, 314, false);
    swg[447] = false;
    swg[454] = false;
  }
  if (swc[1] == 0.0) {
    set_range(swg, 9, 20, false);
    set_range(swg, 23, 34, false);
    set_range(swg, 35, 184, false);
    set_range(swg, 185, 294, false);
    set_range(swg, 392, 414, false);
    set_range(swg, 420, 442, false);
    set_range(swg, 449, 453, false);
  }
  if (swc[2] == 0.0) {
    set_range(swg, 201, 204, false);
    set_range(swg, 209, 212, false);
    set_range(swg, 217, 220, false);
    set_range(swg, 255, 258, false);
    set_range(swg, 263, 266, false);
    set_range(swg, 271, 274, false);
    set_range(swg, 306, 307, false);
  }
  if (swc[3] == 0.0) {
    set_range(swg, 225, 228, false);
    set_range(swg, 233, 236, false);
    set_range(swg, 241, 244, false);
    set_range(swg, 275, 278, false);
    set_range(swg, 283, 286, false);
    set_range(swg, 291, 294, false);
    set_range(swg, 308, 309, false);
  }
  if (swc[4] == 0.0) {
    set_range(swg, 47, 70, false);
    set_range(swg, 105, 124, false);
    set_range(swg, 153, 168, false);
    set_range(swg, 197, 200, false);
    set_range(swg, 205, 208, false);
    set_range(swg, 213, 216, false);
    set_range(swg, 259, 262, false);
    set_range(swg, 267, 270, false);
    set_range(swg, 394, 397, false);
    set_range(swg, 407, 410, false);
    set_range(swg, 422, 425, false);
    set_range(swg, 435, 438, false);
    swg[446] = false;
  }
  if (swc[5] == 0.0) {
    set_range(swg, 221, 224, false);
    set_range(swg, 229, 232, false);
    set_range(swg, 237, 240, false);
    set_range(swg, 279, 282, false);
    set_range(swg, 287, 290, false);
  }
  if (swc[6] == 0.0) {
    set_range(swg, 398, 401, false);
    set_range(swg, 426, 429, false);
  }
  if (swc[10] == 0.0) {
    set_range(swg, 402, 410, false);
    set_range(swg, 430, 438, false);
    set_range(swg, 452, 453, false);
  }
  if (swc[11] == 0.0) {
    set_range(swg, 411, 414, false);
    set_range(swg, 439, 440, false);
  }
  return swg;
}

/**
 * @brief Check the legacy switch alphabet before computing the three Ap masks.
 * @param options Switch groups requested during loading or per-call evaluation.
 * @return True for values 0, 1 and 2, with −1 also accepted for switch 9.
 */
bool valid_switches(const Options& options) {
  const auto& values = options.switches.legacy;
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (values[i] == -1 && i == 8) {
      continue;
    }
    if (values[i] < 0 || values[i] > 2) {
      return false;
    }
  }
  return true;
}

/**
 * @brief Fit the temperature and nine species profiles with the supplied double-precision drivers.
 * @param in Column drivers. When present, the first history entry sets daily Ap.
 * @param parameters Loaded coefficient matrix.
 * @param switches Expanded mask for this request, including its selected Ap mode.
 * @param[out] out Column to sample after successful completion.
 * @return Status::Ok or an error for invalid drivers, table dimensions or an unusable
 *   temperature or species fit.
 */
Status build_profile(const Input& in, const Parameters& parameters, const BasisMask& switches,
                     ProfileData& out) noexcept {
  const bool storm = switches[kCmag] != switches[kCmag + 1];
  if (!validate_drivers(in, storm)) {
    return Status::InvalidInput;
  }
  if (parameters.rows != kMaxBasisFunctions || parameters.cols != kParmColumnCount ||
      parameters.beta.size() != kMaxBasisFunctions * kParmColumnCount) {
    return Status::ParmFileFormatError;
  }

  GlobeCalculator globe;
  GlobeInput globe_input;
  globe_input.doy = static_cast<double>(in.iyd % 1000);
  globe_input.utsec = in.sec;
  globe_input.lat = in.glat_deg;
  globe_input.lon = in.glon_deg;
  globe_input.sfluxavg = in.f107a;
  globe_input.sflux = in.f107;
  if (in.has_ap_history) {
    globe_input.ap = in.ap_history;
  } else {
    globe_input.ap.fill(in.ap);
  }

  const auto basis = globe.globe(globe_input, switches);
  out.latitude_deg = globe_input.lat;
  out.temperature = tfnparm(basis, switches, parameters);
  const auto& tpro = out.temperature;
  if (!std::isfinite(tpro.tex) || tpro.tex <= tpro.tb0 ||
      !std::isfinite(tpro.tb0) || tpro.tb0 <= 0.0 ||
      !std::isfinite(tpro.sigma) || tpro.sigma <= 0.0 ||
      !std::isfinite(tpro.sigmasq) || tpro.sigmasq <= 0.0 ||
      !std::isfinite(tpro.tzeta_f) || tpro.tzeta_f <= 0.0 ||
      !std::isfinite(tpro.tzeta_a) || tpro.tzeta_a <= 0.0 ||
      !std::isfinite(tpro.cvb) || !std::isfinite(tpro.cwb) ||
      !std::isfinite(tpro.cvs) || !std::isfinite(tpro.cws)) {
    return Status::NumericalError;
  }
  // NRL species IDs 2–10 occupy slots 0–8. Total mass (ID 1) is derived below.
  for (int id = 2; id <= 10; ++id) {
    const auto species = dfnparm(id, basis, switches, parameters, tpro);
    if (!species) {
      return Status::NumericalError;
    }
    out.species[static_cast<std::size_t>(id - 2)] = *species;
  }
  return Status::Ok;
}

}  // namespace

Status prepare_switches(const Options& options, PreparedSwitches& out) noexcept {
  if (!valid_switches(options)) {
    return Status::InvalidOptions;
  }
  out.legacy = legacy_switches_to_basis(options);
  auto typed = options;
  typed.switches.legacy[8] = 1;
  out.daily = legacy_switches_to_basis(typed);
  typed.switches.legacy[8] = -1;
  out.storm = legacy_switches_to_basis(typed);
  return Status::Ok;
}

Status prepare_profile(const Input& in, const Parameters& parameters,
                       ApMode mode, ProfileData& out) noexcept {
  const auto& masks = parameters.switches;
  switch (mode) {
    case ApMode::Legacy:
      return build_profile(in, parameters, masks.legacy, out);
    case ApMode::Daily:
      return build_profile(in, parameters, masks.daily, out);
    case ApMode::Storm:
      return build_profile(in, parameters, masks.storm, out);
  }
  return Status::InvalidOptions;
}

CalcResult evaluate_prepared(const Input& in, const Parameters& parameters, ApMode mode) noexcept {
  if (!in_range(in.alt_km, -1.0, 2000.0)) {
    return {.status = Status::InvalidInput};
  }
  ProfileData profile;
  const auto status = prepare_profile(in, parameters, mode, profile);
  if (status != Status::Ok) {
    return {.status = status};
  }
  return evaluate_profile(profile, in.alt_km);
}

CalcResult evaluate_msiscalc(const Input& in, const Options& options,
                            const Parameters& parameters) noexcept {
  if (!valid_switches(options)) {
    return {.status = Status::InvalidOptions};
  }
  ProfileData profile;
  const auto status = build_profile(in, parameters, legacy_switches_to_basis(options), profile);
  if (status != Status::Ok) {
    return {.status = status};
  }
  return evaluate_profile(profile, in.alt_km);
}

CalcResult evaluate_profile(const ProfileData& profile, double altitude_km) noexcept {
  if (!in_range(altitude_km, -1.0, 2000.0)) {
    return {.status = Status::InvalidInput};
  }
  const auto& tpro = profile.temperature;
  const double z = alt2gph(profile.latitude_deg, altitude_km);
  static const EtaTable eta_tn = make_eta_tn();
  double t = 0.0;
  BsplineResult bs{};
  bool have_bs = false;
  if (z < kZetaB) {
    const int kmax = (z < kZetaF) ? 5 : 6;
    bs = bspline(z, kNodesTN, kNd + 2, kmax, eta_tn);
    have_bs = true;
    std::array<double, 4> w{};
    w[0] = bs.value(-3, 4);
    w[1] = bs.value(-2, 4);
    w[2] = bs.value(-1, 4);
    w[3] = bs.value(0, 4);
    t = tfnx(z, bs.i, w, tpro);
  } else {
    t = tpro.tex - (tpro.tex - tpro.tb0) * std::exp(-tpro.sigma * (z - kZetaB));
  }

  if (!std::isfinite(t) || t <= 0.0) {
    return {.status = Status::NumericalError};
  }

  const double delz = z - kZetaB;
  double vz = 0.0;
  double wz = 0.0;
  double lndtotz = 0.0;
  if (z < kZetaF) {
    if (!have_bs) {
      bs = bspline(z, kNodesTN, kNd + 2, 5, eta_tn);
    }
    vz = spline_sum_rel(tpro.beta, bs, 5, -4) + tpro.cvs;
    lndtotz = kLnP0 - kMbarG0DivKb * (vz - tpro.vzeta0) - std::log(kKb * t);
  } else {
    if (z < kZetaB) {
      if (!have_bs) {
        bs = bspline(z, kNodesTN, kNd + 2, 6, eta_tn);
      }
      vz = spline_sum_rel(tpro.beta, bs, 5, -4) + tpro.cvs;
      wz = spline_sum_rel(tpro.gamma, bs, 6, -5) + tpro.cvs * delz + tpro.cws;
    } else {
      vz = (delz + std::log(t / tpro.tex) / tpro.sigma) / tpro.tex + tpro.cvb;
      wz = (0.5 * delz * delz + dilog(tpro.b * std::exp(-tpro.sigma * delz)) / tpro.sigmasq) / tpro.tex +
           tpro.cvb * delz + tpro.cwb;
    }
    const double lnpz = kLnP0 - kMbarG0DivKb * (vz - tpro.vzeta0);
    lndtotz = lnpz - std::log(kKb * t);
  }
  const double hrfact = 0.5 * (1.0 + std::tanh(kHgamma * (z - kZetagamma)));
  std::array<double, 9> density{};
  for (std::size_t i = 0; i < density.size(); ++i) {
    density[i] = dfnx(z, t, lndtotz, vz, wz, hrfact, tpro, profile.species[i]);
    if (!std::isfinite(density[i]) || density[i] < 0.0) {
      return {.status = Status::NumericalError};
    }
  }

  // Total mass excludes NO, even where a model value is available.
  double rho_kg_m3 = 0.0;
  bool available = false;
  for (std::size_t i = 0; i < density.size() - 1; ++i) {
    if (density[i] != kDmissing) {
      available = true;
      rho_kg_m3 += density[i] * kSpecMass[i + 1];
    }
  }
  if (!available) {
    return {.status = Status::OutOfDomain};
  }
  const double rho_g_cm3 = rho_kg_m3 * 1e-3;
  if (!std::isfinite(rho_g_cm3) || rho_g_cm3 <= 0.0) {
    return {.status = Status::NumericalError};
  }
  auto m3_to_cm3 = [](double x) { return x == kDmissing ? kDmissing : x * 1.0e-6; };
  const auto& [n2_m3, o2_m3, o_m3, he_m3, h_m3, ar_m3, n_m3, o_anom_m3, no_m3] = density;
  Output out{};
  out.he = m3_to_cm3(he_m3);
  out.o = m3_to_cm3(o_m3);
  out.n2 = m3_to_cm3(n2_m3);
  out.o2 = m3_to_cm3(o2_m3);
  out.ar = m3_to_cm3(ar_m3);
  out.rho = rho_g_cm3;
  out.h = m3_to_cm3(h_m3);
  out.n = m3_to_cm3(n_m3);
  out.o_anom = m3_to_cm3(o_anom_m3);
  out.no = m3_to_cm3(no_m3);
  out.t = t;
  return CalcResult{.status = Status::Ok, .out = out};
}

}  // namespace msis21::detail
