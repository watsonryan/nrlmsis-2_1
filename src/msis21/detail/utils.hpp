/**
 * @file utils.hpp
 * @brief Geopotential height conversions, B-spline weights and the real dilogarithm.
 * @author Watson
 */
#pragma once

#include <array>
#include <span>

namespace msis21::detail {

/** @brief Reciprocal knot spans by starting knot and spline order for the basis recurrence. */
using EtaTable = std::array<std::array<double, 7>, 31>;
/** @brief Local basis values with offsets −5 through 0 stored in rows 0 through 5. */
using BsplineTable = std::array<std::array<double, 7>, 6>;

/** @brief Active knot interval and the basis weights needed to sample a vertical profile. */
struct BsplineResult {
  /** @brief Local weights by shifted offset and order. Unsupported entries are zero. */
  BsplineTable s{};
  /** @brief Left knot index, −1 at or below the first knot and nd at or above the last. */
  int i{-1};

  /**
   * @brief Read a weight using the relative index convention of the spline recurrence.
   * @param rel_index Offset from the active knot, in the range −5 through 0.
   * @param order Spline order from 2 through 6.
   * @return Weight for the knot at i + rel_index.
   */
  [[nodiscard]] double value(int rel_index, int order) const;

  /**
   * @brief Store a basis weight for a later recurrence step.
   * @param rel_index Offset from the active knot, in the range −5 through 0.
   * @param order Spline order from 2 through 6.
   * @param v Value of the basis function at the sampling height.
   */
  void set(int rel_index, int order, double v);
};

/**
 * @brief Convert geodetic altitude to geopotential height using the rotating Earth potential.
 * @param lat_deg Geodetic latitude in degrees north.
 * @param alt_km Height above the reference ellipsoid in kilometres.
 * @return Potential difference from the reference surface divided by standard gravity, in
 *   kilometres.
 */
[[nodiscard]] double alt2gph(double lat_deg, double alt_km);

/**
 * @brief Invert alt2gph() by up to ten iterations using a finite-difference derivative.
 * @param lat_deg Geodetic latitude in degrees north.
 * @param gph_km Target geopotential height in kilometres.
 * @return Last estimate of geodetic altitude in kilometres, with a step tolerance of 0.5 m.
 */
[[nodiscard]] double gph2alt(double lat_deg, double gph_km);

/**
 * @brief Find the active knot interval and evaluate local B-splines by recurrence.
 * @param x Sampling height in the same units as the knots.
 * @param nodes Strictly increasing knot heights.
 * @param nd Zero-based index of the last knot.
 * @param kmax Requested order in the range 2 through 6. Order 5 skips the sixth-order
 *   recurrence.
 * @param eta Reciprocal spans for the supplied knot vector and required orders.
 * @return Local weights and the interval index. Invalid dimensions give zero weights and index
 *   −1.
 */
[[nodiscard]] BsplineResult bspline(double x,
                                    std::span<const double> nodes,
                                    int nd,
                                    int kmax,
                                    const EtaTable& eta);

/**
 * @brief Approximate the real dilogarithm for the second integral of the Bates profile.
 * @param x Dimensionless Bates argument, normally in the interval [0, 1).
 * @return Approximation to Li₂(x) using reflection above one half.
 */
[[nodiscard]] double dilog(double x);

}  // namespace msis21::detail
