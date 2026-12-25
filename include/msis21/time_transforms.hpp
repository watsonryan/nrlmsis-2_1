/**
 * @file time_transforms.hpp
 * @brief Gregorian UTC, Julian date, time scale and sidereal angle conversions.
 * @author Watson
 */
#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>

#include "msis21/constants.hpp"

/** @brief Calendar conversions and Earth rotation angles for the frame utilities. */
namespace msis21::time {

/** @brief Gregorian date and UTC clock reading with fractional seconds. */
struct UtcDateTime {
  int year{};       ///< Calendar year from 1 through 9999.
  int month{};      ///< Month from 1 through 12.
  int day{};        ///< Day of the month, starting at 1.
  int hour{};       ///< Hour from 0 through 23.
  int minute{};     ///< Minute from 0 through 59.
  double second{};  ///< Seconds in the minute, including [60, 61) during a positive leap second.
};

// Compatibility aliases for the values in msis21::constants.
/** @brief SI seconds per uniform day. UTC days can contain leap seconds. */
inline constexpr double kSecondsPerDay = constants::kSecondsPerDay;
/** @brief Radians in one full revolution. */
inline constexpr double kTwoPi = constants::kTwoPi;
/** @brief Radians per degree. */
inline constexpr double kDegToRad = constants::kDegToRad;
/** @brief Julian date of the J2000.0 epoch at 2000-01-01 12:00 TT. */
inline constexpr double kJ2000Jd = constants::kJ2000Jd;

/** @brief Change to the integral TAI minus UTC offset at midnight UTC. */
struct LeapSecondEntry {
  int ymd{};            ///< Effective date as YYYYMMDD.
  int tai_minus_utc{};  ///< Offset in SI seconds from this date until the next entry.
};

/**
 * @brief TAI minus UTC transitions from 1972-01-01 through 2017-01-01.
 * @details The last offset remains in force for all later dates. Update this table when new
 * leap seconds are announced.
 */
inline constexpr std::array<LeapSecondEntry, 28> kLeapSecondTable = {{
    {19720101, 10}, {19720701, 11}, {19730101, 12}, {19740101, 13}, {19750101, 14}, {19760101, 15},
    {19770101, 16}, {19780101, 17}, {19790101, 18}, {19800101, 19}, {19810701, 20}, {19820701, 21},
    {19830701, 22}, {19850701, 23}, {19880101, 24}, {19900101, 25}, {19910101, 26}, {19920701, 27},
    {19930701, 28}, {19940701, 29}, {19960101, 30}, {19970701, 31}, {19990101, 32}, {20060101, 33},
    {20090101, 34}, {20120701, 35}, {20150701, 36}, {20170101, 37},
}};

/**
 * @brief Apply the Gregorian leap-year rule.
 * @param year Year to test.
 * @return True if February contains 29 days.
 */
[[nodiscard]] inline bool is_leap_year(const int year) {
  if ((year % 400) == 0) {
    return true;
  }
  if ((year % 100) == 0) {
    return false;
  }
  return (year % 4) == 0;
}

/** @brief Internal helpers for validating dates and splitting UTC days. */
namespace detail {

/**
 * @brief Check the civil date and the supported year range.
 * @param y Gregorian year.
 * @param m One-based month.
 * @param d One-based day of the month.
 * @return True for an existing date in years 1 through 9999.
 */
[[nodiscard]] inline bool valid_date(int y, int m, int d) {
  using namespace std::chrono;
  return y >= 1 && y <= 9999 && m >= 1 && m <= 12 && d >= 1 && d <= 31 &&
         (year{y} / m / d).ok();
}

/**
 * @brief Discard the clock fields of a validated date.
 * @param utc Valid Gregorian date.
 * @return The corresponding midnight on the system-clock calendar.
 */
[[nodiscard]] inline std::chrono::sys_days day_point(const UtcDateTime& utc) {
  return std::chrono::year{utc.year} / utc.month / utc.day;
}

/** @brief Julian date at the Unix epoch, 1970-01-01 00:00 UTC. */
inline constexpr double kUnixEpochJd = 2440587.5;
/** @brief Quiet NaN returned for an invalid date or unsupported time offset. */
inline constexpr double kInvalidJd = std::numeric_limits<double>::quiet_NaN();

}  // namespace detail

/**
 * @brief Find the ordinal day in a Gregorian year.
 * @param y Gregorian year.
 * @param m One-based month.
 * @param d One-based day of the month.
 * @return Day 1 through 366, or zero for an invalid date.
 */
[[nodiscard]] inline int day_of_year(const int y, const int m, const int d) {
  if (!detail::valid_date(y, m, d)) {
    return 0;
  }
  return static_cast<int>((detail::day_point({y, m, d}) - detail::day_point({y, 1, 1})).count()) + 1;
}

/**
 * @brief Encode a date for comparison with the leap-second table.
 * @param utc UTC date. Clock fields are ignored.
 * @return The date as YYYYMMDD, or zero for an invalid date.
 */
[[nodiscard]] inline int ymd_key(const UtcDateTime& utc) {
  if (!detail::valid_date(utc.year, utc.month, utc.day)) {
    return 0;
  }
  return utc.year * 10000 + utc.month * 100 + utc.day;
}

/**
 * @brief Look up the integer TAI minus UTC offset.
 * @param utc UTC date. A positive leap second uses the offset of the day ending.
 * @return Offset in seconds. The lookup returns 10 for dates before 1972 or invalid dates
 * and holds the last known value after the final entry.
 */
[[nodiscard]] inline int tai_minus_utc_seconds(const UtcDateTime& utc) {
  int value = 10;
  const int key = ymd_key(utc);
  for (const auto& entry : kLeapSecondTable) {
    if (key >= entry.ymd) {
      value = entry.tai_minus_utc;
    } else {
      break;
    }
  }
  return value;
}

/**
 * @brief Compare the TAI minus UTC offset at consecutive midnights.
 * @param utc UTC date. Clock fields are ignored.
 * @return Signed leap seconds at the end of the day, or zero for an invalid or unlisted date.
 */
[[nodiscard]] inline int leap_seconds_on_date(const UtcDateTime& utc) {
  if (!detail::valid_date(utc.year, utc.month, utc.day) || utc.day < 28 ||
      utc.year < 1972 || utc.year > kLeapSecondTable.back().ymd / 10000) {
    return 0;
  }
  const std::chrono::year_month_day tomorrow{detail::day_point(utc) + std::chrono::days{1}};
  const UtcDateTime next{int(tomorrow.year()), int(unsigned(tomorrow.month())),
                         int(unsigned(tomorrow.day()))};
  return tai_minus_utc_seconds(next) - tai_minus_utc_seconds(utc);
}

/**
 * @brief Validate a Gregorian date, UTC clock and any leap-second label.
 * @param utc UTC timestamp to test.
 * @return True if the time exists according to the built-in leap-second table.
 */
[[nodiscard]] inline bool valid_utc(const UtcDateTime& utc) {
  if (!detail::valid_date(utc.year, utc.month, utc.day) || utc.hour < 0 || utc.hour > 23 ||
      utc.minute < 0 || utc.minute > 59 || !(utc.second >= 0.)) {
    return false;
  }
  const int extra = utc.hour == 23 && utc.minute == 59 ? leap_seconds_on_date(utc) : 0;
  return utc.second < 60. + extra;
}

namespace detail {

/**
 * @brief Convert a UTC clock reading to time since midnight.
 * @param utc Validated UTC timestamp.
 * @return Elapsed SI seconds, possibly 86,400 or more on a positive leap day.
 */
[[nodiscard]] inline double elapsed_seconds(const UtcDateTime& utc) {
  return 3600. * utc.hour + 60. * utc.minute + utc.second;
}

/**
 * @brief Convert a calendar date to the Julian date at UTC midnight.
 * @param utc Valid Gregorian date. Clock fields are ignored.
 * @return UTC Julian date at the start of the day.
 */
[[nodiscard]] inline double midnight_jd(const UtcDateTime& utc) {
  return kUnixEpochJd + static_cast<double>(day_point(utc).time_since_epoch().count());
}

}  // namespace detail

/**
 * @brief Represent a UTC timestamp as a quasi-Julian date.
 * @param utc Timestamp in years 1 through 9999, including listed leap seconds.
 * @return UTC Julian date using the actual day length for the fractional day, or NaN on error.
 */
[[nodiscard]] inline double calendar_to_jd_utc(const UtcDateTime& utc) {
  if (!valid_utc(utc)) {
    return detail::kInvalidJd;
  }
  return detail::midnight_jd(utc) + detail::elapsed_seconds(utc) /
                                      (kSecondsPerDay + leap_seconds_on_date(utc));
}

/**
 * @brief Recover a Gregorian UTC date and fractional clock reading.
 * @param jd UTC quasi-Julian date using the actual length of the UTC day.
 * @return UTC timestamp, or a zero-initialized value for nonfinite dates or years outside 1–9999.
 */
[[nodiscard]] inline UtcDateTime jd_utc_to_calendar(const double jd) {
  const double days = std::floor(jd - detail::kUnixEpochJd);
  if (!(days >= detail::day_point({1, 1, 1}).time_since_epoch().count() &&
        days <= detail::day_point({9999, 12, 31}).time_since_epoch().count())) {
    return {};
  }
  const std::chrono::year_month_day date{std::chrono::sys_days{std::chrono::days{static_cast<int>(days)}}};
  UtcDateTime utc{int(date.year()), int(unsigned(date.month())), int(unsigned(date.day()))};
  const double midnight = detail::kUnixEpochJd + days;
  const double length = kSecondsPerDay + leap_seconds_on_date(utc);
  double elapsed = (jd - midnight) * length;
  // Keep exact whole-second labels (including 23:59:60) when the same
  // single-double Julian date represents the rounded value.
  const double rounded = std::round(elapsed);
  if (midnight + rounded / length == jd) {
    elapsed = rounded;
  }
  const int minutes = std::min(static_cast<int>(elapsed / 60.), 1439);
  utc.hour = minutes / 60;
  utc.minute = minutes % 60;
  utc.second = elapsed - minutes * 60.;
  return utc;
}

/**
 * @brief Shift the origin from Julian date to modified Julian date.
 * @param jd Julian date in days.
 * @return Modified Julian date in the same time scale.
 */
[[nodiscard]] inline double jd_to_mjd(const double jd) {
  return jd - 2400000.5;
}

/**
 * @brief Shift the origin from modified Julian date to Julian date.
 * @param mjd Modified Julian date in days.
 * @return Julian date in the same time scale.
 */
[[nodiscard]] inline double mjd_to_jd(const double mjd) {
  return mjd + 2400000.5;
}

/**
 * @brief Add the 32.184-second TT minus TAI offset to TAI minus UTC.
 * @param utc UTC timestamp for the leap-second lookup.
 * @return TT minus UTC in seconds, or NaN for an invalid timestamp or a date before 1972.
 */
[[nodiscard]] inline double tt_minus_utc_seconds(const UtcDateTime& utc) {
  if (utc.year < 1972 || !valid_utc(utc)) {
    return detail::kInvalidJd;
  }
  return static_cast<double>(tai_minus_utc_seconds(utc)) + 32.184;
}

/**
 * @brief Convert UTC to terrestrial time with the built-in leap-second table.
 * @param utc UTC timestamp from 1972 onward.
 * @return TT Julian date, or NaN for an invalid timestamp or a date before 1972.
 */
[[nodiscard]] inline double jd_tt_from_utc(const UtcDateTime& utc) {
  const double offset = tt_minus_utc_seconds(utc);
  if (!std::isfinite(offset)) {
    return detail::kInvalidJd;
  }
  return detail::midnight_jd(utc) + (detail::elapsed_seconds(utc) + offset) / kSecondsPerDay;
}

/**
 * @brief Convert a UTC clock reading and measured offset to UT1.
 * @param utc UTC calendar timestamp.
 * @param dut1_seconds UT1 minus UTC at the supplied epoch, in seconds.
 * @return UT1 Julian date, or NaN for an invalid timestamp or nonfinite offset.
 */
[[nodiscard]] inline double jd_ut1_from_utc(const UtcDateTime& utc, const double dut1_seconds) {
  if (!valid_utc(utc) || !std::isfinite(dut1_seconds)) {
    return detail::kInvalidJd;
  }
  return detail::midnight_jd(utc) + (detail::elapsed_seconds(utc) + dut1_seconds) / kSecondsPerDay;
}

/**
 * @brief Convert a UTC quasi-Julian date and measured offset to UT1.
 * @param jd_utc UTC Julian date with day fractions scaled for any leap second.
 * @param dut1_seconds UT1 minus UTC at the supplied epoch, in seconds.
 * @return UT1 Julian date, or NaN for an unsupported date or nonfinite offset.
 */
[[nodiscard]] inline double jd_ut1_from_jd_utc(double jd_utc, double dut1_seconds) {
  const auto utc = jd_utc_to_calendar(jd_utc);
  return jd_ut1_from_utc(utc, dut1_seconds);
}

/**
 * @brief Reduce an angle modulo one revolution.
 * @param rad Angle in radians.
 * @return Nonnegative angle in radians for a finite input.
 */
[[nodiscard]] inline double wrap_2pi(double rad) {
  rad = std::fmod(rad, constants::kTwoPi);
  if (rad < 0.0) {
    rad += constants::kTwoPi;
  }
  return rad;
}

/**
 * @brief Compute the Earth rotation angle from UT1.
 * @param jd_ut1 UT1 Julian date.
 * @return Earth rotation angle in radians, reduced to one turn.
 */
[[nodiscard]] inline double earth_rotation_angle_rad(const double jd_ut1) {
  const double d_ut1 = jd_ut1 - constants::kJ2000Jd;
  // Drop whole rotations before multiplying by 2π to reduce cancellation.
  return wrap_2pi(kTwoPi * (0.7790572732640 + std::fmod(d_ut1, 1.) +
                           0.00273781191135448 * d_ut1));
}

/**
 * @brief Compute Greenwich mean sidereal time using the IAU 2006 polynomial.
 * @param jd_ut1 UT1 Julian date.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @return Greenwich mean sidereal angle in radians, reduced to one turn.
 */
[[nodiscard]] inline double gmst_rad(const double jd_ut1, const double jd_tt) {
  // IAU 2006: GMST = ERA + polynomial(TT).
  const double t = (jd_tt - constants::kJ2000Jd) / 36525.0;
  const double gmst_arcsec =
      0.014506 + 4612.156534 * t + 1.3915817 * t * t - 0.00000044 * t * t * t
      - 0.000029956 * t * t * t * t - 0.0000000368 * t * t * t * t * t;
  const double era = earth_rotation_angle_rad(jd_ut1);
  return wrap_2pi(era + gmst_arcsec / 3600.0 * constants::kDegToRad);
}

}  // namespace msis21::time
