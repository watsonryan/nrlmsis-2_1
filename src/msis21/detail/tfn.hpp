/**
 * @file tfn.hpp
 * @brief Neutral temperature profiles and reciprocal-temperature integrals.
 * @author Watson
 */
#pragma once

#include <array>

#include "msis21/detail/constants.hpp"
#include "msis21/detail/parm_reader.hpp"

namespace msis21::detail {

/** @brief Neutral temperature and its reciprocal integrals across the spline and Bates regions. */
struct TnParm {
  /** @brief Cubic B-spline coefficients of reciprocal temperature in K⁻¹. */
  std::array<double, kNl + 1> cf{};
  /** @brief Temperature at the 70 km mixed-region boundary in kelvin. */
  double tzeta_f{};
  /** @brief Temperature at the 85 km minor species reference in kelvin. */
  double tzeta_a{};
  /** @brief Vertical derivative of log temperature at 85 km in km⁻¹. */
  double dlntdz_a{};
  /** @brief Natural log of total number density at 70 km, with density in m⁻³. */
  double lndtot_f{};
  /** @brief Asymptotic exospheric temperature in kelvin. */
  double tex{};
  /** @brief Bates temperature gradient at 122.5 km in K/km. */
  double tgb0{};
  /** @brief Temperature at the base of the Bates profile in kelvin. */
  double tb0{};
  /** @brief Inverse scale height of the Bates exponential in km⁻¹. */
  double sigma{};
  /** @brief Squared inverse scale height in km⁻². */
  double sigmasq{};
  /** @brief Fractional temperature deficit at the Bates base, 1 − tb0/tex. */
  double b{};
  /** @brief Order-five spline coefficients for the first integral of 1/T. */
  std::array<double, kNl + 1> beta{};
  /** @brief Order-six spline coefficients for the second integral of 1/T. */
  std::array<double, kNl + 1> gamma{};
  /** @brief First integration constant in the spline region in km/K. */
  double cvs{};
  /** @brief First integration constant in the Bates region in km/K. */
  double cvb{};
  /** @brief Second integration constant in the spline region in km²/K. */
  double cws{};
  /** @brief Second integration constant in the Bates region in km²/K. */
  double cwb{};
  /** @brief First integral of 1/T at 70 km in km/K. */
  double vzeta_f{};
  /** @brief First integral of 1/T at 85 km in km/K. */
  double vzeta_a{};
  /** @brief Second integral of 1/T at 85 km in km²/K. */
  double wzeta_a{};
  /** @brief First integral of 1/T at zero geopotential height for the pressure reference. */
  double vzeta0{};
};

/**
 * @brief Match the reciprocal-temperature spline to the Bates profile at 122.5 km.
 * @param tex Exospheric temperature in kelvin.
 * @param tgb0 Gradient at the base of the Bates profile in K/km.
 * @param tb0 Temperature at that base in kelvin.
 * @return Reciprocal temperature and its first two height derivatives at the join.
 */
[[nodiscard]] std::array<double, 3> continuity_coefficients(double tex, double tgb0, double tb0);

/**
 * @brief Evaluate the reciprocal-temperature spline below the Bates region and the exponential
 *   above it.
 * @param z Geopotential height in kilometres.
 * @param iz Index of the knot interval containing z in the spline region.
 * @param wght Cubic basis weights at offsets −3 through 0, retaining their origin near sea
 *   level.
 * @param tpro Profile coefficients and Bates parameters.
 * @return Neutral temperature in kelvin.
 */
[[nodiscard]] double tfnx(double z, int iz, const std::array<double, 4>& wght, const TnParm& tpro);

/**
 * @brief Construct a twice continuously differentiable temperature profile and its integration
 *   constants.
 * @param gf Basis values for the requested epoch, weather and location.
 * @param swg Mask controlling nonlinear forcing terms.
 * @param parameters Loaded coefficients for the temperature fit.
 * @return Temperature coefficients and the reference quantities needed by every species.
 */
[[nodiscard]] TnParm tfnparm(const std::array<double, kMaxBasisFunctions>& gf,
                             const std::array<bool, kMaxBasisFunctions>& swg,
                             const Parameters& parameters);

}  // namespace msis21::detail
