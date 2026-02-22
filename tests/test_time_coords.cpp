/**
 * @file test_time_coords.cpp
 * @brief Time and coordinate transform regression tests.
 * @author Watosn
 */

#include <cmath>

#include <gtest/gtest.h>

#include "msis21/coordinates.hpp"
#include "msis21/time_transforms.hpp"

namespace {

constexpr double kRad2Deg = 57.295779513082320876798154814105;

double rel_err(const double a, const double b) {
  const double s = std::max(std::abs(a), std::abs(b));
  if (s == 0.0) {
    return 0.0;
  }
  return std::abs(a - b) / s;
}

}  // namespace

TEST(TimeTransforms, JulianDateKnownValue) {
  const msis21::time::UtcDateTime utc{2000, 1, 1, 12, 0, 0.0};
  const double jd = msis21::time::calendar_to_jd_utc(utc);
  EXPECT_NEAR(jd, 2451545.0, 1e-12);

  const auto back = msis21::time::jd_utc_to_calendar(jd);
  EXPECT_EQ(back.year, 2000);
  EXPECT_EQ(back.month, 1);
  EXPECT_EQ(back.day, 1);
  EXPECT_EQ(back.hour, 12);
  EXPECT_EQ(back.minute, 0);
  EXPECT_NEAR(back.second, 0.0, 1e-9);
}

TEST(TimeTransforms, LeapSecondAndTtOffset) {
  const msis21::time::UtcDateTime before{2016, 12, 31, 23, 59, 30.0};
  const msis21::time::UtcDateTime after{2017, 1, 1, 0, 0, 0.0};
  EXPECT_EQ(msis21::time::tai_minus_utc_seconds(before), 36);
  EXPECT_EQ(msis21::time::tai_minus_utc_seconds(after), 37);
  EXPECT_NEAR(msis21::time::tt_minus_utc_seconds(after), 69.184, 1e-12);
}

TEST(TimeTransforms, GmstKnownAtJ2000) {
  const msis21::time::UtcDateTime utc{2000, 1, 1, 12, 0, 0.0};
  const double jd_ut1 = msis21::time::calendar_to_jd_utc(utc);
  const double jd_tt = msis21::time::jd_tt_from_utc(utc);
  const double gmst = msis21::time::gmst_rad(jd_ut1, jd_tt);
  const double gmst_deg = gmst * kRad2Deg;
  EXPECT_NEAR(gmst_deg, 280.4606224, 1e-6);
}

TEST(Coordinates, GeodeticEcefRoundTrip) {
  const msis21::coords::Geodetic geod_in{
      45.0 * msis21::time::kDegToRad,
      -120.0 * msis21::time::kDegToRad,
      400000.0};
  const msis21::coords::Vec3 ecef = msis21::coords::ecef_from_geodetic(geod_in);
  const msis21::coords::Geodetic geod_out = msis21::coords::geodetic_from_ecef(ecef);

  EXPECT_NEAR(geod_out.lat_rad, geod_in.lat_rad, 1e-11);
  EXPECT_NEAR(geod_out.lon_rad, geod_in.lon_rad, 1e-11);
  EXPECT_NEAR(geod_out.height_m, geod_in.height_m, 5e-4);
}

TEST(Coordinates, EciEcefPositionVelocityRoundTrip) {
  const msis21::time::UtcDateTime utc{2024, 4, 10, 14, 20, 30.0};
  const double jd_ut1 = msis21::time::jd_ut1_from_utc(utc, 0.1123);
  const double jd_tt = msis21::time::jd_tt_from_utc(utc);

  const msis21::coords::Vec3 r_eci{7000e3, -1200e3, 2500e3};
  const msis21::coords::Vec3 v_eci{1200.0, 6800.0, -900.0};
  const msis21::coords::Vec3 r_ecef = msis21::coords::eci_to_ecef_position(r_eci, jd_ut1, jd_tt);
  const msis21::coords::Vec3 v_ecef = msis21::coords::eci_to_ecef_velocity(r_eci, v_eci, jd_ut1, jd_tt);

  const msis21::coords::Vec3 r_eci_back = msis21::coords::ecef_to_eci_position(r_ecef, jd_ut1, jd_tt);
  const msis21::coords::Vec3 v_eci_back = msis21::coords::ecef_to_eci_velocity(r_ecef, v_ecef, jd_ut1, jd_tt);

  EXPECT_NEAR(r_eci_back.x, r_eci.x, 1e-6);
  EXPECT_NEAR(r_eci_back.y, r_eci.y, 1e-6);
  EXPECT_NEAR(r_eci_back.z, r_eci.z, 1e-6);
  EXPECT_NEAR(v_eci_back.x, v_eci.x, 1e-9);
  EXPECT_NEAR(v_eci_back.y, v_eci.y, 1e-9);
  EXPECT_NEAR(v_eci_back.z, v_eci.z, 1e-9);

  EXPECT_LT(rel_err(msis21::coords::norm(r_eci_back), msis21::coords::norm(r_eci)), 1e-15);
}

