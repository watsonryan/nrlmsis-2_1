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

TEST(Coordinates, GcrfItrfMatrixOrthogonality) {
  const msis21::time::UtcDateTime utc{2026, 2, 22, 12, 30, 0.0};
  const double jd_utc = msis21::time::calendar_to_jd_utc(utc);
  const double jd_tt = msis21::time::jd_tt_from_utc(utc);
  const msis21::coords::CelestialIntermediatePole cip{
      0.1 * msis21::coords::kArcsecToRad,
      -0.2 * msis21::coords::kArcsecToRad,
      -0.015 * msis21::coords::kArcsecToRad};
  const msis21::coords::EarthOrientation eop{
      0.08 * msis21::coords::kArcsecToRad,
      0.21 * msis21::coords::kArcsecToRad,
      0.1543,
      0.0008,
      0.010 * msis21::coords::kArcsecToRad,
      -0.009 * msis21::coords::kArcsecToRad};

  const msis21::coords::Mat3 u = msis21::coords::gcrf_to_itrf_matrix(jd_utc, jd_tt, cip, eop);
  const msis21::coords::Mat3 ut = msis21::coords::mat_transpose(u);
  const msis21::coords::Mat3 uut = msis21::coords::mat_mul(u, ut);
  EXPECT_NEAR(uut(0, 0), 1.0, 1e-14);
  EXPECT_NEAR(uut(1, 1), 1.0, 1e-14);
  EXPECT_NEAR(uut(2, 2), 1.0, 1e-14);
  EXPECT_NEAR(uut(0, 1), 0.0, 1e-14);
  EXPECT_NEAR(uut(0, 2), 0.0, 1e-14);
  EXPECT_NEAR(uut(1, 2), 0.0, 1e-14);
}

TEST(Coordinates, GcrfItrfPositionVelocityRoundTrip) {
  const msis21::time::UtcDateTime utc{2025, 7, 1, 0, 0, 0.0};
  const double jd_utc = msis21::time::calendar_to_jd_utc(utc);
  const double jd_tt = msis21::time::jd_tt_from_utc(utc);
  const msis21::coords::CelestialIntermediatePole cip{
      0.215 * msis21::coords::kArcsecToRad,
      0.370 * msis21::coords::kArcsecToRad,
      -0.002 * msis21::coords::kArcsecToRad};
  const msis21::coords::EarthOrientation eop{
      0.12 * msis21::coords::kArcsecToRad,
      -0.18 * msis21::coords::kArcsecToRad,
      -0.087,
      0.0012,
      0.0,
      0.0};

  const msis21::coords::Vec3 r_gcrf{6878e3, 1300e3, -2100e3};
  const msis21::coords::Vec3 v_gcrf{-1200.0, 7400.0, 1700.0};
  const msis21::coords::Vec3 r_itrf =
      msis21::coords::gcrf_to_itrf_position(r_gcrf, jd_utc, jd_tt, cip, eop);
  const msis21::coords::Vec3 v_itrf =
      msis21::coords::gcrf_to_itrf_velocity(r_gcrf, v_gcrf, jd_utc, jd_tt, cip, eop);

  const msis21::coords::Vec3 r_back =
      msis21::coords::itrf_to_gcrf_position(r_itrf, jd_utc, jd_tt, cip, eop);
  const msis21::coords::Vec3 v_back =
      msis21::coords::itrf_to_gcrf_velocity(r_itrf, v_itrf, jd_utc, jd_tt, cip, eop);

  EXPECT_NEAR(r_back.x, r_gcrf.x, 1e-6);
  EXPECT_NEAR(r_back.y, r_gcrf.y, 1e-6);
  EXPECT_NEAR(r_back.z, r_gcrf.z, 1e-6);
  EXPECT_NEAR(v_back.x, v_gcrf.x, 1e-9);
  EXPECT_NEAR(v_back.y, v_gcrf.y, 1e-9);
  EXPECT_NEAR(v_back.z, v_gcrf.z, 1e-9);
}

TEST(Coordinates, GcrfItrfVelocityUsesDerivativeForm) {
  const msis21::time::UtcDateTime utc{2025, 8, 15, 3, 10, 0.0};
  const double jd_utc = msis21::time::calendar_to_jd_utc(utc);
  const double jd_tt = msis21::time::jd_tt_from_utc(utc);
  const msis21::coords::CelestialIntermediatePole cip{
      0.190 * msis21::coords::kArcsecToRad,
      -0.240 * msis21::coords::kArcsecToRad,
      -0.003 * msis21::coords::kArcsecToRad};
  const msis21::coords::EarthOrientation eop{
      0.10 * msis21::coords::kArcsecToRad,
      0.22 * msis21::coords::kArcsecToRad,
      0.095,
      0.0004,
      0.0,
      0.0};

  const msis21::coords::Vec3 r_gcrf{7100e3, -1900e3, 1300e3};
  const msis21::coords::Vec3 v_gcrf{-900.0, 7450.0, 1200.0};

  const msis21::coords::RotationWithDerivative rd =
      msis21::coords::gcrf_to_itrf_rotation_with_derivative(jd_utc, jd_tt, cip, eop);
  const msis21::coords::Vec3 v_direct =
      msis21::coords::mat_vec(rd.r, v_gcrf) + msis21::coords::mat_vec(rd.dr, r_gcrf);
  const msis21::coords::Vec3 v_api =
      msis21::coords::gcrf_to_itrf_velocity(r_gcrf, v_gcrf, jd_utc, jd_tt, cip, eop);

  EXPECT_NEAR(v_api.x, v_direct.x, 1e-12);
  EXPECT_NEAR(v_api.y, v_direct.y, 1e-12);
  EXPECT_NEAR(v_api.z, v_direct.z, 1e-12);
}
