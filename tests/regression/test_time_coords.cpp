/**
 * @file test_time_coords.cpp
 * @brief Verify reference rotations, UTC time scales and Earth orientation records.
 * @author Watson
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>

#include <gtest/gtest.h>

#include "msis21/coordinates.hpp"
#include "msis21/eop.hpp"
#include "msis21/time_transforms.hpp"

/** @brief Error metrics and sample Earth orientation data for frame tests. */
namespace {

/** @brief Degrees per radian for comparison against sidereal angle references. */
constexpr double kRad2Deg = 57.295779513082320876798154814105;

/**
 * @brief Compute relative error symmetrically about the larger magnitude.
 * @param a First component.
 * @param b Second component in the same units.
 * @return Absolute difference divided by the larger magnitude, or zero for two zeros.
 */
double rel_err(const double a, const double b) {
  const double s = std::max(std::abs(a), std::abs(b));
  if (s == 0.0) {
    return 0.0;
  }
  return std::abs(a - b) / s;
}

}  // namespace

/** @brief Map noon UTC on 1 January 2000 to Julian date 2451545 and back. */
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

/** @brief Verify the TAI and TT offsets around the 2016 leap second. */
TEST(TimeTransforms, LeapSecondAndTtOffset) {
  const msis21::time::UtcDateTime before{2016, 12, 31, 23, 59, 30.0};
  const msis21::time::UtcDateTime after{2017, 1, 1, 0, 0, 0.0};
  EXPECT_EQ(msis21::time::tai_minus_utc_seconds(before), 36);
  EXPECT_EQ(msis21::time::tai_minus_utc_seconds(after), 37);
  EXPECT_NEAR(msis21::time::tt_minus_utc_seconds(after), 69.184, 1e-12);
}

/** @brief Check the J2000 Greenwich mean sidereal angle in degrees. */
TEST(TimeTransforms, GmstKnownAtJ2000) {
  const msis21::time::UtcDateTime utc{2000, 1, 1, 12, 0, 0.0};
  const double jd_ut1 = msis21::time::calendar_to_jd_utc(utc);
  const double jd_tt = msis21::time::jd_tt_from_utc(utc);
  const double gmst = msis21::time::gmst_rad(jd_ut1, jd_tt);
  const double gmst_deg = gmst * kRad2Deg;
  EXPECT_NEAR(gmst_deg, 280.4606224, 1e-6);
}

/** @brief Preserve ellipsoidal latitude, longitude and height across an ECEF round trip. */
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

/** @brief Recover inertial position and velocity after inverse mean sidereal rotation. */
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

/** @brief Check the terrestrial rotation against its transpose. */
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

/** @brief Recover both state vectors after the forward and inverse terrestrial transforms. */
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

/** @brief Check the velocity contribution from the rotation derivative. */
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

/** @brief Check pole conventions and reject the undefined geodetic origin. */
TEST(Coordinates, Wgs84AxesAndCenter) {
  using namespace msis21::coords;
  for (const double sign : {-1., 1.}) {
    const auto pole = geodetic_from_ecef({0., 0., sign * 6356752.314245179});
    EXPECT_DOUBLE_EQ(pole.lat_rad, sign * std::numbers::pi / 2.);
    EXPECT_DOUBLE_EQ(pole.lon_rad, 0.);
    EXPECT_NEAR(pole.height_m, 0., 1e-8);
    const auto near = geodetic_from_ecef({0.001, 0., sign * 6356752.314245179});
    EXPECT_NEAR(near.height_m, 0., 1e-8);
    EXPECT_NEAR(ecef_from_geodetic(near).x, 0.001, 1e-8);
  }
  const auto equator = geodetic_from_ecef({0., 6378137., 0.});
  EXPECT_DOUBLE_EQ(equator.lat_rad, 0.);
  EXPECT_DOUBLE_EQ(equator.lon_rad, std::numbers::pi / 2.);
  EXPECT_NEAR(equator.height_m, 0., 1e-8);
  const auto center = geodetic_from_ecef({});
  EXPECT_TRUE(std::isnan(center.lat_rad));
  EXPECT_TRUE(std::isnan(center.lon_rad));
  EXPECT_TRUE(std::isnan(center.height_m));
}

/** @brief Resolve local east, north and up at the equator on the prime meridian. */
TEST(Coordinates, LocalBasisAtGreenwichEquator) {
  using namespace msis21::coords;
  const auto enu = enu_from_ecef_delta({1., 2., 3.}, 0., 0.);
  EXPECT_EQ(enu.x, 2.);
  EXPECT_EQ(enu.y, 3.);
  EXPECT_EQ(enu.z, 1.);
  const auto ecef = ecef_delta_from_enu({1., 2., 3.}, 0., 0.);
  EXPECT_EQ(ecef.x, 3.);
  EXPECT_EQ(ecef.y, 1.);
  EXPECT_EQ(ecef.z, 2.);
}

/** @brief Compare celestial and polar matrices with independent ERFA references. */
TEST(Coordinates, OneWayCelestialAndPolarRotations) {
  using namespace msis21::coords;
  // Independently evaluated with ERFA eraC2ixys and eraPom00.
  const auto celestial = c2i_from_xys({0.5791308486706011e-3, 0.4020579816732961e-4,
                                       -0.1220040848472272e-7});
  constexpr std::array expected_celestial{
      0.9999998323037157, 5.5819848304699035e-10, -0.00057913084916112832,
      -2.3842616433302699e-08, 0.99999999919174687, -4.0205791101696689e-05,
      0.00057913084867060121, 4.0205798167329612e-05, 0.99999983149546279};
  const auto polar = polar_motion_matrix({5e-6, -2e-6}, -3e-11);
  constexpr std::array expected_polar{
      0.9999999999875, -2.9999999999625003e-11, 4.9999999999791668e-06,
      1.9999999999988334e-11, 0.99999999999800004, 1.9999999999736665e-06,
      -5.0000000000291663e-06, -1.9999999998486669e-06, 0.99999999998550004};
  for (std::size_t i = 0; i < 9; ++i) {
    EXPECT_NEAR(celestial.v[i], expected_celestial[i], 2e-15) << i;
    EXPECT_NEAR(polar.v[i], expected_polar[i], 2e-15) << i;
  }
}

/** @brief Check a forward sidereal transform without cancellation by the inverse. */
TEST(Coordinates, OneWayMeanSiderealState) {
  using namespace msis21::coords;
  // Rotate an equatorial state with the angle independently obtained from eraGmst06.
  constexpr double ut1 = 2458849.5 - 0.2 / 86400.;
  constexpr double tt = 2458849.5 + 69.184 / 86400.;
  EXPECT_NEAR(msis21::time::gmst_rad(ut1, tt), 1.7474406465796337, 1e-13);
  constexpr Vec3 r{7e6, 0., 0.};
  const auto pos = eci_to_ecef_position(r, ut1, tt);
  const auto vel = eci_to_ecef_velocity(r, {0., 7500., 0.}, ut1, tt);
  EXPECT_NEAR(pos.x, -1230089.7477312768, 1e-6);
  EXPECT_NEAR(pos.y, -6891072.428332647, 1e-6);
  EXPECT_NEAR(vel.x, 6880.786961291956, 1e-9);
  EXPECT_NEAR(vel.y, -1228.253742132879, 1e-9);
}

/** @brief Check terrestrial position and velocity against independent ERFA values. */
TEST(Coordinates, OneWayTerrestrialState) {
  using namespace msis21::coords;
  // ERFA eraC2tcio at the same single-double Julian dates. Differentiate
  // the ERA term with fixed poles and the ERFA angle rate over ±1 second.
  constexpr double utc = 2458849.5;
  constexpr double tt = utc + 69.184 / 86400.;
  constexpr CelestialIntermediatePole cip{0.0019, -0.00002, -1.2e-8};
  constexpr EarthOrientation eop{5e-6, -2e-6, -0.2, 0.0012, 2e-9, -3e-9};
  constexpr Vec3 r{7012345., -123456., 76543.};
  constexpr Vec3 v{133., 7309., -290.};
  const auto position = gcrf_to_itrf_position(r, utc, tt, cip, eop);
  const auto velocity = gcrf_to_itrf_velocity(r, v, utc, tt, cip, eop);
  EXPECT_NEAR(position.x, -1322976.5164780177, 1e-4);
  EXPECT_NEAR(position.y, -6887360.5745669343, 1e-4);
  EXPECT_NEAR(position.z, 89889.190444248932, 1e-4);
  EXPECT_NEAR(velocity.x, 6675.8142409705706, 2e-7);
  EXPECT_NEAR(velocity.y, -1287.3017026325253, 2e-7);
  EXPECT_NEAR(velocity.z, -289.92378262341146, 2e-7);
}

/** @brief Preserve the inserted UTC second on uniform TT and UT1 scales. */
TEST(TimeTransforms, LeapSecondConsumesOneSecondInTtAndUt1) {
  using namespace msis21::time;
  const UtcDateTime leap{2016, 12, 31, 23, 59, 60.25};
  const UtcDateTime next{2017, 1, 1, 0, 0, 0.25};
  const auto jd = calendar_to_jd_utc(leap);
  EXPECT_LT(jd, 2457754.5);
  const auto leap_start = calendar_to_jd_utc({2016, 12, 31, 23, 59, 60.});
  EXPECT_DOUBLE_EQ(jd_utc_to_calendar(leap_start).second, 60.);
  EXPECT_NEAR(jd_ut1_from_jd_utc(jd, -0.4), jd_ut1_from_utc(leap, -0.4), 5e-10);
  const auto back = jd_utc_to_calendar(jd);
  EXPECT_EQ(back.day, 31);
  EXPECT_EQ(back.hour, 23);
  EXPECT_EQ(back.minute, 59);
  EXPECT_NEAR(back.second, 60.25, 3e-5);
  EXPECT_NEAR((jd_tt_from_utc(next) - jd_tt_from_utc(leap)) * 86400., 1., 5e-5);
  EXPECT_NEAR((jd_ut1_from_utc(next, 0.6) - jd_ut1_from_utc(leap, -0.4)) * 86400., 1., 5e-5);
  EXPECT_TRUE(std::isnan(calendar_to_jd_utc({2017, 1, 1, 23, 59, 60.})));
  EXPECT_TRUE(std::isnan(calendar_to_jd_utc({2021, 2, 29})));
  EXPECT_TRUE(std::isnan(jd_tt_from_utc({1971, 12, 31})));
  EXPECT_EQ(day_of_year(2000, 12, 31), 366);
  EXPECT_EQ(day_of_year(2000, 14, 31), 0);
  EXPECT_EQ(jd_utc_to_calendar(std::numeric_limits<double>::quiet_NaN()).year, 0);
}

namespace {

// Synthetic Bulletin A records.  Two-digit month/day and "I-" are contiguous.
/** @brief Synthetic observed record for 2016-12-31 with a negative UT1 offset. */
constexpr std::string_view kObserved =
    "161231 57753.00 I -0.101000 0.010000  0.132000 0.010000  I-0.4000000 0.0010000"
    "  0.0000 0.1000  I    -0.081    0.012     0.209    0.015";
/** @brief Predicted 2017-01-01 record with optional fields omitted. */
constexpr std::string_view kPredicted =
    "17 1 1 57754.00 P  0.101000 0.010000  0.132000 0.010000  P 0.5980000 0.0010000";

/**
 * @brief Parse fixed-width Earth orientation records from memory.
 * @param rows One or more Bulletin A lines.
 * @return Parsed series or a diagnostic locating the invalid row.
 */
auto parse_finals(std::string rows) {
  std::istringstream input{std::move(rows)};
  return msis21::eop::Series::parse(input);
}

}  // namespace

/** @brief Read adjacent signed fields and interpolate without smearing a leap step. */
TEST(EarthOrientation, FixedColumnsAndLeapBoundary) {
  const auto series = parse_finals("# Synthetic data\r\n" + std::string(kObserved) + "\r\n" +
                                   std::string(kPredicted) + "\n17 1 2 57755.00    \n");
  ASSERT_TRUE(series);
  ASSERT_EQ(series->size(), 2u);
  const auto& first = series->records().front();
  const auto& last = series->records().back();
  EXPECT_FALSE(first.predicted);
  EXPECT_TRUE(first.has_lod);
  EXPECT_TRUE(first.has_cip_offsets);
  EXPECT_EQ(first.lod_s, 0.);
  constexpr double arcsec = std::numbers::pi / 648000.;
  EXPECT_NEAR(first.xp_rad, -0.101 * arcsec, 1e-19);
  EXPECT_NEAR(first.yp_rad, 0.132 * arcsec, 1e-19);
  EXPECT_NEAR(first.dX_rad, -0.081e-3 * arcsec, 1e-20);
  EXPECT_NEAR(first.dY_rad, 0.209e-3 * arcsec, 1e-20);
  EXPECT_EQ(first.mjd_utc, 57753.);
  EXPECT_EQ(first.dut1_s, -0.4);
  EXPECT_TRUE(last.predicted);
  EXPECT_FALSE(last.has_lod);
  EXPECT_FALSE(last.has_cip_offsets);
  const auto half = series->sample_mjd_utc(57753.5);
  ASSERT_TRUE(half);
  EXPECT_TRUE(half->predicted);
  EXPECT_FALSE(half->has_cip_offsets);
  EXPECT_EQ(half->xp_rad, 0.);
  EXPECT_NEAR(half->dut1_s, -0.401, 1e-14);
  const auto leap = series->at_utc({2016, 12, 31, 23, 59, 60.});
  ASSERT_TRUE(leap);
  EXPECT_NEAR(leap->dut1_s, -0.4 - 0.002 * 86400. / 86401., 1e-11);
  const auto midnight = series->at_utc({2017, 1, 1});
  ASSERT_TRUE(midnight);
  EXPECT_EQ(midnight->dut1_s, 0.598);
  EXPECT_FALSE(series->at_mjd_utc(57752.999));
  EXPECT_FALSE(series->at_mjd_utc(57754.001));
  EXPECT_FALSE(series->at_mjd_utc(std::numeric_limits<double>::quiet_NaN()));
  EXPECT_FALSE(series->at_utc({2016, 12, 32}));
}

/** @brief Preserve separate availability flags and reject interpolation across missing dates. */
TEST(EarthOrientation, IndependentOptionalFieldsAndNoBridgingGaps) {
  auto optional = std::string(kObserved);
  optional.replace(79, 14, 14, ' ');
  optional[95] = 'P';
  auto series = parse_finals(optional);
  ASSERT_TRUE(series);
  ASSERT_EQ(series->size(), 1u);
  EXPECT_FALSE(series->records().front().has_lod);
  EXPECT_TRUE(series->records().front().has_cip_offsets);
  EXPECT_TRUE(series->records().front().predicted);
  EXPECT_FALSE(series->at_mjd_utc(57753.1));

  auto two_days_later = std::string(kPredicted);
  two_days_later.replace(0, 15, "17 1 2 57755.00");
  series = parse_finals(std::string(kObserved) + "\n" + two_days_later);
  ASSERT_TRUE(series);
  EXPECT_FALSE(series->at_mjd_utc(57754.));

  auto following = std::string(kPredicted) + " -1.5000 0.1000  I     0.000    0.012     0.000    0.015";
  series = parse_finals(std::string(kObserved) + "\n" + following);
  ASSERT_TRUE(series);
  const auto half = series->sample_mjd_utc(57753.5);
  ASSERT_TRUE(half);
  EXPECT_TRUE(half->has_cip_offsets);
  EXPECT_TRUE(half->has_lod);
  EXPECT_NEAR(half->lod_s, -0.00075, 1e-15);
  EXPECT_NEAR(half->dX_rad, series->records().front().dX_rad / 2., 1e-20);
}

/** @brief Locate invalid Earth orientation data by its original input line. */
TEST(EarthOrientation, MalformedInputProvidesLineNumbers) {
  using msis21::eop::Error;
  const auto expect_error = [](const std::string& rows, Error code, std::size_t line) {
    const auto parsed = parse_finals(rows);
    ASSERT_FALSE(parsed);
    EXPECT_EQ(parsed.error().code, code);
    EXPECT_EQ(parsed.error().line, line);
  };
  expect_error("# No measurements\n", Error::empty, 0);
  const std::string first{kObserved};
  const std::string second{kPredicted};
  expect_error(first + "\n" + first, Error::duplicate_date, 2);
  expect_error(second + "\n" + first, Error::out_of_order, 2);
  expect_error("# header\n\n161232" + first.substr(6), Error::invalid_date, 3);
  expect_error("161230" + first.substr(6), Error::invalid_date, 1);
  expect_error(first.substr(0, 60), Error::invalid_fields, 1);
  expect_error(first.substr(0, 110), Error::invalid_fields, 1);
  for (auto offset : {16, 20, 57, 65, 81, 95, 103, 121}) {
    auto malformed = first;
    malformed[offset] = '?';
    expect_error(malformed, Error::invalid_fields, 1);
  }
  std::istringstream broken(first);
  broken.setstate(std::ios::badbit);
  const auto failed = msis21::eop::Series::parse(broken);
  ASSERT_FALSE(failed);
  EXPECT_EQ(failed.error().code, Error::read_failed);
  const auto missing = msis21::eop::Series::load({});
  ASSERT_FALSE(missing);
  EXPECT_EQ(missing.error().code, Error::open_failed);
}
