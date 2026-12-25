/**
 * @file input.hpp
 * @brief Geodetic position, solar flux and daily or three-hour geomagnetic forcing.
 * @author Watson
 */
#pragma once

#include <limits>
#include <variant>

namespace msis21 {

/** @brief Use the daily geomagnetic index for the requested UTC date. */
struct DailyAp {
  /** @brief Nonnegative daily Ap. Zero is a valid quiet-day value. */
  double value{std::numeric_limits<double>::quiet_NaN()};
};

/**
 * @brief Select storm mode with the seven NRL Ap entries in their original order.
 *
 * Supply all entries. Only the last six drive storm activity. The two averages
 * each cover eight consecutive three-hour bins, inclusive of both endpoints.
 */
struct ApHistory {
  /** @brief Daily Ap, retained in slot 1 for the NRL array convention. */
  double daily{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Ap for the three-hour UT bin containing the query. */
  double current{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Ap in the immediately preceding three-hour bin. */
  double three_hours_ago{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Ap two bins before the current bin. */
  double six_hours_ago{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Ap three bins before the current bin. */
  double nine_hours_ago{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Mean Ap from 12 through 33 hours before the current bin. */
  double average_12_to_33_hours{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Mean Ap from 36 through 57 hours before the current bin. */
  double average_36_to_57_hours{std::numeric_limits<double>::quiet_NaN()};
};

/** @brief The active alternative selects the geomagnetic model for one query. */
using GeomagneticActivity = std::variant<DailyAp, ApHistory>;

/**
 * @brief Atmospheric drivers at one UT epoch and geodetic location.
 *
 * Use finite values and observed solar flux at the Sun–Earth distance.
 * Both F10.7 values must lie between `std::numeric_limits<float>::min()`
 * and `std::numeric_limits<float>::max()`, inclusive. Ap entries may range
 * from zero through the same maximum. Omitted real fields default to NaN
 * and fail validation, except for height when preparing a profile.
 * Local solar time follows from UT and east longitude. Both public APIs
 * retain double precision for time, position, flux and Ap. The bounds
 * above limit the accepted weather range without rounding the drivers.
 */
struct Query {
  /** @brief Day of the year from 1 through 366, without a year prefix. */
  int day_of_year{};
  /** @brief UT seconds since midnight, from 0 through 86400 inclusive. */
  double ut_seconds{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Geodetic height from −1 to 2000 km. Ignored by Model::prepare_profile(). */
  double altitude_km{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Geodetic latitude in degrees, from −90 to 90. */
  double latitude_deg{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Longitude in degrees east, from −180 to 360. */
  double longitude_deg{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Centered 81-day mean of observed F10.7 in solar flux units. */
  double f107_average{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Observed F10.7 for the preceding day in solar flux units. */
  double f107_previous_day{std::numeric_limits<double>::quiet_NaN()};
  /** @brief Daily or storm Ap, overriding legacy switch 9 for this point. */
  GeomagneticActivity geomagnetic{DailyAp{}};
};

} // namespace msis21
