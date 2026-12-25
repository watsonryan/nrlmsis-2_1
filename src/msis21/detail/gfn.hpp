/**
 * @file gfn.hpp
 * @brief Latitude, longitude, time and space-weather basis functions for NRLMSIS.
 * @author Watson
 */
#pragma once

#include <array>
#include <cstddef>

#include "msis21/detail/constants.hpp"

namespace msis21::detail {

/** @brief Time, location and weather drivers common to all heights in an atmospheric column. */
struct GlobeInput {
  /** @brief Day of year, with January 1 represented by 1. */
  double doy{};
  /** @brief Universal time in seconds since midnight. */
  double utsec{};
  /** @brief Geodetic latitude in degrees north. */
  double lat{};
  /** @brief Geodetic longitude in degrees east. */
  double lon{};
  /** @brief Centered 81-day mean observed F10.7 in solar flux units. */
  double sfluxavg{};
  /** @brief Previous day's observed F10.7 in solar flux units. */
  double sflux{};
  /** @brief Daily Ap, four three-hour bins and two eight-bin means in NRL order. */
  std::array<double, 7> ap{};
};

/**
 * @brief Evaluate the horizontal basis, reusing latitude and phase terms between calls on this
 *   instance.
 */
class GlobeCalculator {
 public:
  /** @brief Initialize empty harmonic tables with cache keys outside the input domain. */
  GlobeCalculator();

  /**
   * @brief Compute the masked linear terms and pack the nonlinear drivers into the remaining
   *   rows.
   * @param in Space weather, universal time and location. Solar time is derived from time and
   *   longitude.
   * @param switches Per-row selection applied to the linear terms.
   * @return Basis vector arranged in the row order of a model coefficient column.
   */
  [[nodiscard]] std::array<double, kMaxBasisFunctions> globe(
      const GlobeInput& in,
      const std::array<bool, kMaxBasisFunctions>& switches);

  /**
   * @brief Estimate the solar zenith angle using the model declination and equation of time.
   * @param ddd Day of year starting at 1.
   * @param lst Local mean solar time in hours.
   * @param lat Geodetic latitude in degrees north.
   * @param lon East longitude in degrees, already accounted for in lst.
   * @return Angle between the local vertical and the Sun in degrees.
   */
  [[nodiscard]] static double solzen(double ddd, double lst, double lat, double lon);

 private:
  /** @brief Associated Legendre functions indexed by degree and order. */
  std::array<std::array<double, kMaxLegendreDegree + 1>, kMaxLegendreDegree + 1> plg_{};
  /** @brief Cosines of the annual and semiannual phases. */
  std::array<double, 3> cdoy_{};
  /** @brief Sines of the annual and semiannual phases. */
  std::array<double, 3> sdoy_{};
  /** @brief Cosines of local solar time harmonics one through three. */
  std::array<double, 4> clst_{};
  /** @brief Sines of local solar time harmonics one through three. */
  std::array<double, 4> slst_{};
  /** @brief Cosines of longitude at zonal wavenumbers one and two. */
  std::array<double, 3> clon_{};
  /** @brief Sines of longitude at zonal wavenumbers one and two. */
  std::array<double, 3> slon_{};

  /** @brief Latitude in degrees used for the cached Legendre functions. */
  double lastlat_{-999.9};
  /** @brief Day of year used for the seasonal harmonics. */
  double lastdoy_{-999.9};
  /** @brief Local solar time in hours used for the tidal harmonics. */
  double lastlst_{-999.9};
  /** @brief Longitude in degrees used for the planetary waves. */
  double lastlon_{-999.9};
};

/**
 * @brief Modulate selected seasonal, tidal and stationary wave terms by F10.7.
 * @param iz Parameter index retained for compatibility. The column already selects the fit.
 * @param gf Masked basis vector and nonlinear drivers from GlobeCalculator::globe().
 * @param beta_col All coefficients for one temperature or species parameter.
 * @param dffact Scale applied to daily flux departures in the seasonal and tidal factors.
 * @param swg Mask selecting the active nonlinear modulation terms.
 * @return Additive solar correction in the units of the fitted parameter.
 */
[[nodiscard]] double sfluxmod(
    int iz,
    const std::array<double, kMaxBasisFunctions>& gf,
    const std::array<double, kMaxBasisFunctions>& beta_col,
    double dffact,
    const std::array<bool, kMaxBasisFunctions>& swg);

/**
 * @brief Modulate selected seasonal, tidal and stationary wave terms by F10.7.
 * @param iz Parameter index retained for compatibility. The column already selects the fit.
 * @param gf Masked basis vector and nonlinear drivers from GlobeCalculator::globe().
 * @param beta_col Pointer to kMaxBasisFunctions contiguous fit coefficients.
 * @param dffact Scale applied to daily flux departures in the seasonal and tidal factors.
 * @param swg Mask selecting the active nonlinear modulation terms.
 * @return Additive solar correction in the units of the fitted parameter.
 */
[[nodiscard]] double sfluxmod_raw(
    int iz,
    const std::array<double, kMaxBasisFunctions>& gf,
    const double* beta_col,
    double dffact,
    const std::array<bool, kMaxBasisFunctions>& swg);

/**
 * @brief Combine daily Ap or a decaying storm history with latitude and phase harmonics.
 * @param p0 Daily and storm-time geomagnetic coefficients for one parameter.
 * @param bf Ap departures from 4, seasonal and diurnal phases, longitude and absolute latitude.
 * @param plg Latitude functions stored at degree + 7 × order for orders zero and one.
 * @param swg_mag The first two bits select daily Ap if both are set, storm history if one is set
 *   and no forcing if both are clear.
 * @return Additive geomagnetic correction in the units of the fitted parameter.
 */
[[nodiscard]] double geomag(
    const std::array<double, kNmag>& p0,
    const std::array<double, 13>& bf,
    const std::array<double, 14>& plg,
    const std::array<bool, kNmag>& swg_mag);

/**
 * @brief Combine daily Ap or a decaying storm history with latitude and phase harmonics.
 * @param p0 Pointer to kNmag coefficients starting at the geomagnetic block.
 * @param bf Ap departures from 4, seasonal and diurnal phases, longitude and absolute latitude.
 * @param plg Latitude functions stored at degree + 7 × order for orders zero and one.
 * @param swg_mag The first two bits select daily Ap if both are set, storm history if one is set
 *   and no forcing if both are clear.
 * @return Additive geomagnetic correction in the units of the fitted parameter.
 */
[[nodiscard]] double geomag_raw(
    const double* p0,
    const std::array<double, 13>& bf,
    const std::array<double, 14>& plg,
    const std::array<bool, kNmag>& swg_mag);

/**
 * @brief Combine the universal-time harmonic and its longitude-dependent component.
 * @param p0 Universal-time phases and amplitudes for one model parameter.
 * @param bf Universal time, seasonal phase, flux departure, longitude and five latitude
 *   functions.
 * @param swg_ut Mask for the amplitudes and modulation terms.
 * @return Additive universal-time correction in the units of the fitted parameter.
 */
[[nodiscard]] double utdep(
    const std::array<double, kNut>& p0,
    const std::array<double, 9>& bf,
    const std::array<bool, kNut>& swg_ut);

/**
 * @brief Combine the universal-time harmonic and its longitude-dependent component.
 * @param p0 Pointer to kNut coefficients starting at the universal-time block.
 * @param bf Universal time, seasonal phase, flux departure, longitude and five latitude
 *   functions.
 * @param swg_ut Mask for the amplitudes and modulation terms.
 * @return Additive universal-time correction in the units of the fitted parameter.
 */
[[nodiscard]] double utdep_raw(
    const double* p0,
    const std::array<double, 9>& bf,
    const std::array<bool, kNut>& swg_ut);

}  // namespace msis21::detail
