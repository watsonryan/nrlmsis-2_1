/**
 * @file constants.hpp
 * @brief Angle, time and WGS 84 constants for Earth frame conversions.
 * @author Watson
 */
#pragma once

/** @brief Constants shared by time, Earth orientation and coordinate transformations. */
namespace msis21::constants {

/** @brief Ratio of circumference to diameter. */
inline constexpr double kPi = 3.1415926535897932384626433832795;
/** @brief Radians in one full revolution. */
inline constexpr double kTwoPi = 2.0 * kPi;
/** @brief Radians per degree. */
inline constexpr double kDegToRad = kPi / 180.0;
/** @brief Radians per arcsecond. */
inline constexpr double kArcsecToRad = kDegToRad / 3600.0;
/** @brief SI seconds per uniform day. UTC days can contain leap seconds. */
inline constexpr double kSecondsPerDay = 86400.0;
/** @brief Julian date of the J2000.0 epoch at 2000-01-01 12:00 TT. */
inline constexpr double kJ2000Jd = 2451545.0;

/** @brief Nominal Earth angular velocity in radians per second. */
inline constexpr double kEarthRotationRateRadPerSec = 7.2921150e-5;

/** @brief WGS 84 semi-major axis in metres. */
inline constexpr double kWgs84A = 6378137.0;
/** @brief Dimensionless flattening of the WGS 84 ellipsoid. */
inline constexpr double kWgs84F = 1.0 / 298.257223563;
/** @brief WGS 84 semi-minor axis in metres. */
inline constexpr double kWgs84B = kWgs84A * (1.0 - kWgs84F);
/** @brief Squared first eccentricity of the WGS 84 ellipsoid. */
inline constexpr double kWgs84E2 =
    (kWgs84A * kWgs84A - kWgs84B * kWgs84B) / (kWgs84A * kWgs84A);
/** @brief Squared second eccentricity of the WGS 84 ellipsoid. */
inline constexpr double kWgs84Ep2 =
    (kWgs84A * kWgs84A - kWgs84B * kWgs84B) / (kWgs84B * kWgs84B);

}  // namespace msis21::constants
