/**
 * @file time_transforms.hpp
 * @brief UTC/TAI/TT and Julian date transforms for astrodynamics use.
 * @author Watosn
 */
#pragma once

#include <array>
#include <cmath>
#include <cstdint>

namespace msis21::time {

struct UtcDateTime {
  int year{};
  int month{};
  int day{};
  int hour{};
  int minute{};
  double second{};
};

inline constexpr double kSecondsPerDay = 86400.0;
inline constexpr double kTwoPi = 6.283185307179586476925286766559;
inline constexpr double kDegToRad = 0.017453292519943295769236907684886;
inline constexpr double kJ2000Jd = 2451545.0;

struct LeapSecondEntry {
  int ymd{};
  int tai_minus_utc{};
};

inline constexpr std::array<LeapSecondEntry, 28> kLeapSecondTable = {{
    {19720101, 10}, {19720701, 11}, {19730101, 12}, {19740101, 13}, {19750101, 14}, {19760101, 15},
    {19770101, 16}, {19780101, 17}, {19790101, 18}, {19800101, 19}, {19810701, 20}, {19820701, 21},
    {19830701, 22}, {19850701, 23}, {19880101, 24}, {19900101, 25}, {19910101, 26}, {19920701, 27},
    {19930701, 28}, {19940701, 29}, {19960101, 30}, {19970701, 31}, {19990101, 32}, {20060101, 33},
    {20090101, 34}, {20120701, 35}, {20150701, 36}, {20170101, 37},
}};

[[nodiscard]] inline bool is_leap_year(const int year) {
  if ((year % 400) == 0) {
    return true;
  }
  if ((year % 100) == 0) {
    return false;
  }
  return (year % 4) == 0;
}

[[nodiscard]] inline int day_of_year(const int year, const int month, const int day) {
  static constexpr std::array<int, 12> kMonthDays = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  int doy = day;
  for (int m = 1; m < month; ++m) {
    doy += kMonthDays[static_cast<std::size_t>(m - 1)];
    if (m == 2 && is_leap_year(year)) {
      doy += 1;
    }
  }
  return doy;
}

[[nodiscard]] inline int ymd_key(const UtcDateTime& utc) {
  return utc.year * 10000 + utc.month * 100 + utc.day;
}

[[nodiscard]] inline int tai_minus_utc_seconds(const UtcDateTime& utc) {
  // For modern spaceflight epochs, this constant-step table is correct.
  // Dates earlier than 1972 are clamped to 10 s.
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

[[nodiscard]] inline double calendar_to_jd_utc(const UtcDateTime& utc) {
  int y = utc.year;
  int m = utc.month;
  const double day_fraction =
      (static_cast<double>(utc.hour) + (static_cast<double>(utc.minute) + utc.second / 60.0) / 60.0) / 24.0;
  if (m <= 2) {
    y -= 1;
    m += 12;
  }
  const int a = y / 100;
  const int b = 2 - a + (a / 4);
  const double jd0 = std::floor(365.25 * static_cast<double>(y + 4716))
                     + std::floor(30.6001 * static_cast<double>(m + 1))
                     + static_cast<double>(utc.day) + static_cast<double>(b) - 1524.5;
  return jd0 + day_fraction;
}

[[nodiscard]] inline UtcDateTime jd_utc_to_calendar(const double jd) {
  const double z = std::floor(jd + 0.5);
  const double f = (jd + 0.5) - z;
  double a = z;
  if (z >= 2299161.0) {
    const double alpha = std::floor((z - 1867216.25) / 36524.25);
    a = z + 1.0 + alpha - std::floor(alpha / 4.0);
  }
  const double b = a + 1524.0;
  const double c = std::floor((b - 122.1) / 365.25);
  const double d = std::floor(365.25 * c);
  const double e = std::floor((b - d) / 30.6001);
  const double day = b - d - std::floor(30.6001 * e) + f;
  const int day_i = static_cast<int>(std::floor(day));
  const int month = (e < 14.0) ? static_cast<int>(e) - 1 : static_cast<int>(e) - 13;
  const int year = (month > 2) ? static_cast<int>(c) - 4716 : static_cast<int>(c) - 4715;

  const double day_frac = day - static_cast<double>(day_i);
  const double total_seconds = day_frac * kSecondsPerDay;
  const int hour = static_cast<int>(std::floor(total_seconds / 3600.0));
  const double rem_h = total_seconds - static_cast<double>(hour) * 3600.0;
  const int minute = static_cast<int>(std::floor(rem_h / 60.0));
  const double second = rem_h - static_cast<double>(minute) * 60.0;
  return UtcDateTime{year, month, day_i, hour, minute, second};
}

[[nodiscard]] inline double jd_to_mjd(const double jd) {
  return jd - 2400000.5;
}

[[nodiscard]] inline double mjd_to_jd(const double mjd) {
  return mjd + 2400000.5;
}

[[nodiscard]] inline double tt_minus_utc_seconds(const UtcDateTime& utc) {
  return static_cast<double>(tai_minus_utc_seconds(utc)) + 32.184;
}

[[nodiscard]] inline double jd_tt_from_utc(const UtcDateTime& utc) {
  return calendar_to_jd_utc(utc) + tt_minus_utc_seconds(utc) / kSecondsPerDay;
}

[[nodiscard]] inline double jd_ut1_from_utc(const UtcDateTime& utc, const double dut1_seconds) {
  return calendar_to_jd_utc(utc) + dut1_seconds / kSecondsPerDay;
}

[[nodiscard]] inline double wrap_2pi(double rad) {
  rad = std::fmod(rad, kTwoPi);
  if (rad < 0.0) {
    rad += kTwoPi;
  }
  return rad;
}

[[nodiscard]] inline double earth_rotation_angle_rad(const double jd_ut1) {
  const double d_ut1 = jd_ut1 - kJ2000Jd;
  return wrap_2pi(kTwoPi * (0.7790572732640 + 1.00273781191135448 * d_ut1));
}

[[nodiscard]] inline double gmst_rad(const double jd_ut1, const double jd_tt) {
  // IAU 2006: GMST = ERA + polynomial(TT).
  const double t = (jd_tt - kJ2000Jd) / 36525.0;
  const double gmst_arcsec =
      0.014506 + 4612.156534 * t + 1.3915817 * t * t - 0.00000044 * t * t * t
      - 0.000029956 * t * t * t * t - 0.0000000368 * t * t * t * t * t;
  const double era = earth_rotation_angle_rad(jd_ut1);
  return wrap_2pi(era + gmst_arcsec / 3600.0 * kDegToRad);
}

}  // namespace msis21::time

