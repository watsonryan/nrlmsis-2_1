/**
 * @file dfn.hpp
 * @brief Species profiles for the mixed, chemistry-dominated and diffusive regimes.
 * @author Watson
 */
#pragma once

#include <array>
#include <optional>

#include "msis21/detail/parm_reader.hpp"
#include "msis21/detail/tfn.hpp"

namespace msis21::detail {

/** @brief One species profile. Heights are geopotential kilometres and logarithms are natural. */
struct DnParm {
  /** @brief Log mixing ratio at 70 km before chemical and dynamical corrections. */
  double lnphi_f{};
  /** @brief Log number density at the reference height, with density in m⁻³. */
  double lndref{};
  /** @brief Midpoint of the transition from mixed air to the species mass. */
  double zeta_m{};
  /** @brief Scale height of the lower half of the effective mass transition. */
  double hml{};
  /** @brief Scale height of the upper half of the effective mass transition. */
  double hmu{};
  /** @brief Amplitude of the Chapman correction in log density. */
  double c{};
  /** @brief Reference height of the Chapman term. */
  double zeta_c{};
  /** @brief Scale height of the Chapman term. */
  double hc{};
  /** @brief Amplitude of the chemical and dynamical correction. */
  double r{};
  /** @brief Center height of the chemical and dynamical transition. */
  double zeta_r{};
  /** @brief Untapered scale height of the chemical and dynamical transition. */
  double hr{};
  /** @brief Lower O or NO log-density spline, including two continuity constraints. */
  std::array<double, kNsplO1 + 2> cf{};
  /** @brief Reference height for hydrostatic balance and the ideal gas law. */
  double zref{};
  /** @brief Effective mass at each of the five transition nodes, in kg per particle. */
  std::array<double, 5> mi{};
  /** @brief Heights of the five nodes in the piecewise linear mass profile. */
  std::array<double, 5> zeta_mi{};
  /** @brief Slopes of the four mass segments in kg/km, followed by a spare slot. */
  std::array<double, 5> ami{};
  /** @brief Second integral of reciprocal temperature at each mass node in km²/K. */
  std::array<double, 5> wmi{};
  /** @brief Cumulative correction to the mass-over-temperature integral at each node. */
  std::array<double, 5> xmi{};
  /** @brief Hydrostatic integral at the reference height in kg km/K. */
  double izref{};
  /** @brief Temperature at the reference height in kelvin. */
  double tref{};
  /** @brief Lower limit of the species profile. Densities below it are unavailable. */
  double zmin{};
  /** @brief Height at which the hydrostatic branch starts for ordinary species. */
  double zhyd{};
  /** @brief NRL species identifier from 2 (molecular nitrogen) to 10 (nitric oxide). */
  int ispec{};
};

/**
 * @brief Interpolate effective particle mass through the turbopause.
 * @param z Geopotential height in kilometres.
 * @param zm Increasing mass-transition node heights in kilometres.
 * @param m Particle masses at those nodes in kilograms.
 * @param dmdz Slopes for the four intervening segments in kg/km.
 * @return Effective mass in kg, held at the nearest endpoint outside the transition.
 */
[[nodiscard]] double pwmp(double z,
                          const std::array<double, 5>& zm,
                          const std::array<double, 5>& m,
                          const std::array<double, 5>& dmdz);

/**
 * @brief Evaluate the applicable density law for one species at one height.
 * @param z Geopotential height in kilometres.
 * @param tnz Neutral temperature at z in kelvin.
 * @param lndtotz Natural log of total particle concentration in m⁻³ for the mixed region.
 * @param vz First integral of reciprocal temperature at z in km/K.
 * @param wz Second integral of reciprocal temperature at z in km²/K.
 * @param hrfact Dimensionless taper applied to the chemical correction scale height.
 * @param tpro Shared temperature profile retained for compatibility with the kernel interface.
 * @param dpro Species coefficients and hydrostatic reference conditions.
 * @return Number density in m⁻³, or kDmissing outside the species domain.
 */
[[nodiscard]] double dfnx(double z,
                          double tnz,
                          double lndtotz,
                          double vz,
                          double wz,
                          double hrfact,
                          const TnParm& tpro,
                          const DnParm& dpro);

/**
 * @brief Fit one vertical density law to the local forcing and temperature profile.
 * @param ispec NRL species identifier in the range 2 through 10.
 * @param gf Horizontal and temporal basis values, including nonlinear drivers.
 * @param swg Enabled coefficient terms for the chosen model configuration.
 * @param parameters NRLMSIS coefficient table in column-major order.
 * @param tpro Temperature and integration constants for the same atmosphere.
 * @return Species profile or an empty optional for an invalid fit or species ID.
 */
[[nodiscard]] std::optional<DnParm> dfnparm(int ispec,
                                            const std::array<double, kMaxBasisFunctions>& gf,
                                            const std::array<bool, kMaxBasisFunctions>& swg,
                                            const Parameters& parameters,
                                            const TnParm& tpro);

}  // namespace msis21::detail
