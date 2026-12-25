/**
 * @file types.hpp
 * @brief Compatibility inputs and CGS outputs for the legacy model interface.
 * @author Watson
 */
#pragma once

#include <array>

namespace msis21 {

/** @brief Unavailable legacy species marker. Test for equality before scaling. */
inline constexpr double kMissingDensity = 9.999e-38;

/**
 * @brief Legacy input accepted by Model::evaluate() and msiscalc().
 *
 * Use Query for per-point selection of geomagnetic activity. Both interfaces
 * derive local solar time from UT and longitude and enforce the flux and
 * Ap bounds in Query. The scalar ap is checked even when has_ap_history
 * selects the seven values in ap_history.
 */
struct Input {
  /** @brief YYDDD date or day of year. Only the final three digits are used. */
  int iyd{};
  /** @brief UT seconds from midnight, including the 86400 endpoint. */
  double sec{};
  /** @brief Geodetic height from −1 through 2000 km. */
  double alt_km{};
  /** @brief Geodetic latitude in degrees, from −90 to 90. */
  double glat_deg{};
  /** @brief Longitude in degrees east, from −180 to 360. */
  double glon_deg{};
  /** @brief Legacy solar hour. Checked for the range 0–24 and otherwise ignored. */
  double stl_hr{};
  /** @brief Centered 81-day mean observed F10.7 in solar flux units. */
  double f107a{};
  /** @brief Previous day’s observed F10.7 in solar flux units. */
  double f107{};
  /** @brief Nonnegative daily Ap used when no history is supplied. */
  double ap{};
  /** @brief Seven Ap entries in ApHistory order, starting with the daily value. */
  std::array<double, 7> ap_history{};
  /** @brief Use the array, including its daily entry. Required for storm mode. */
  bool has_ap_history{};
};

/**
 * @brief Legacy number densities in cm⁻³, total mass in g/cm³ and temperature in K.
 *
 * Read only after Status::Ok. Species that are unavailable at this height
 * carry kMissingDensity. Sample converts available values to SI units.
 */
struct Output {
  /** @brief Helium number density. */
  double he{};
  /** @brief Atomic oxygen number density. */
  double o{};
  /** @brief Molecular nitrogen number density. */
  double n2{};
  /** @brief Molecular oxygen number density. */
  double o2{};
  /** @brief Argon number density. */
  double ar{};
  /** @brief Total mass density, including anomalous oxygen and excluding nitric oxide. */
  double rho{};
  /** @brief Hydrogen number density. */
  double h{};
  /** @brief Atomic nitrogen number density. */
  double n{};
  /** @brief Anomalous oxygen number density. */
  double o_anom{};
  /** @brief Nitric oxide number density. */
  double no{};
  /** @brief Neutral temperature at the requested altitude. */
  double t{};
};

}  // namespace msis21
