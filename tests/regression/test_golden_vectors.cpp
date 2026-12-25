/**
 * @file test_golden_vectors.cpp
 * @brief Compare complete NRL fixtures and high-precision reference cases.
 * @author Watson
 */

#include "msis21/msis21.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>

#include <gtest/gtest.h>

#include "test_paths.hpp"

/** @brief Strict parsing of the NRL input and expected output tables. */
namespace {

/** @brief NRL reference column order, starting with the nine input fields. */
constexpr std::array<std::string_view, 20> columns = {
    "iyd", "sec", "alt", "glat", "glong", "stl", "f107a", "f107", "Ap", "He",
    "O", "N2", "O2", "Ar", "rho", "H", "N", "O*", "NO", "T"};
/** @brief Number of leading columns shared with the input fixture. */
constexpr std::size_t driver_count = 9;

/**
 * @brief Check a complete fixture header and reject extra tokens.
 * @param[in,out] stream Fixture positioned at the header line.
 * @param count Expected length of the column prefix.
 * @return True for an exact sequence of column names.
 */
bool valid_header(std::istream& stream, std::size_t count) {
  std::string line;
  if (!std::getline(stream, line)) {
    return false;
  }
  std::istringstream header(line);
  std::string token;
  for (std::size_t i = 0; i < count; ++i) {
    if (!(header >> token) || token != columns[i]) {
      return false;
    }
  }
  return !(header >> token);
}

/**
 * @brief Decode a fixture row and check every numeric field.
 * @tparam N Exact column count for this fixture.
 * @param line One whitespace-delimited record.
 * @param[out] values Parsed numbers, usable only on success.
 * @return True for a complete finite row with no trailing fields.
 */
template <std::size_t N>
bool parse_row(const std::string& line, std::array<double, N>& values) {
  std::istringstream row(line);
  std::string token;
  for (double& value : values) {
    if (!(row >> token)) {
      return false;
    }
    std::istringstream field(token);
    if (!(field >> value) || !field.eof() || !std::isfinite(value)) {
      return false;
    }
  }
  return !(row >> token);
}

}  // namespace

/** @brief Reject partial, nonnumeric, nonfinite and overlong fixture records. */
TEST(GoldenVectors, RejectsMalformedRows) {
  std::array<double, 2> values{};
  EXPECT_TRUE(parse_row("09029 1.14E-6", values));
  EXPECT_FALSE(parse_row("09029", values));
  EXPECT_FALSE(parse_row("09029 nan", values));
  EXPECT_FALSE(parse_row("09029 1.1junk", values));
  EXPECT_FALSE(parse_row("09029 1.1 9.9", values));
}

/** @brief Match all 200 driver rows to NRL references and check each available output. */
TEST(GoldenVectors, HarnessLoadsAndEvaluatesDataset) {
  std::ifstream inputs(msis21_data_path("msis2.1_test_in.txt"));
  std::ifstream refs(msis21_data_path("msis2.1_test_ref_dp.txt"));
  ASSERT_TRUE(valid_header(inputs, driver_count));
  ASSERT_TRUE(valid_header(refs, columns.size()));

  const auto model = msis21::Model::load_from_file(msis21_data_path("msis21.parm"), {});
  std::string line;
  for (std::size_t row = 0; row < 200; ++row) {
    SCOPED_TRACE(row + 2);  // Line number after the header.
    std::array<double, driver_count> drivers{};
    std::array<double, columns.size()> ref{};
    ASSERT_TRUE(std::getline(inputs, line));
    SCOPED_TRACE(line);
    ASSERT_TRUE(parse_row(line, drivers));
    ASSERT_TRUE(std::getline(refs, line));
    ASSERT_TRUE(parse_row(line, ref)) << line;
    // The input file zero-pads some dates. Compare numeric values in file order.
    for (std::size_t i = 0; i < driver_count; ++i) {
      ASSERT_EQ(drivers[i], ref[i]) << columns[i];
    }
    ASSERT_GE(drivers[0], 1.0);
    ASSERT_LE(drivers[0], 99999.0);
    ASSERT_EQ(drivers[0], std::trunc(drivers[0]));
    const msis21::Input input{static_cast<int>(drivers[0]), drivers[1], drivers[2],
                              drivers[3], drivers[4], drivers[5], drivers[6], drivers[7], drivers[8]};
    const auto result = model.evaluate(input);
    ASSERT_EQ(result.status, msis21::Status::Ok);
    const auto& out = result.out;
    const std::array actual{out.he, out.o, out.n2, out.o2, out.ar, out.rho,
                            out.h, out.n, out.o_anom, out.no, out.t};
    static_assert(actual.size() + driver_count == columns.size());
    for (std::size_t i = 0; i < actual.size(); ++i) {
      const auto column = i + driver_count;
      SCOPED_TRACE(std::string(columns[column]));
      const double expected = ref[column];
      ASSERT_TRUE(std::isfinite(actual[i]));
      if (expected == msis21::kMissingDensity || actual[i] == msis21::kMissingDensity) {
        EXPECT_EQ(actual[i], expected) << "Species availability mismatch";
        continue;
      }
      // The NRL text fixture rounds densities to four significant digits and T to 0.01 K.
      const double rtol = columns[column] == "T" ? 1e-4 : 2e-3;
      EXPECT_NEAR(actual[i], expected, rtol * std::max(std::abs(expected), 1e-30));
    }
  }
  EXPECT_FALSE(std::getline(inputs, line));
  EXPECT_FALSE(std::getline(refs, line));
  EXPECT_TRUE(inputs.eof() && refs.eof());
}

/** @brief Protect the atomic oxygen calculation at 52.1 km against numerical drift. */
TEST(GoldenVectors, AtomicOxygenRegressionCase) {
  msis21::Options options;
  auto model = msis21::Model::load_from_file(msis21_data_path("msis21.parm"), options);
  msis21::Input in{};
  in.iyd = 70338;
  in.sec = 71881.0;
  in.alt_km = 52.1;
  in.glat_deg = 66.3;
  in.glon_deg = 259.3;
  in.stl_hr = 13.25;
  in.f107a = 158.3;
  in.f107 = 152.4;
  in.ap = 5.0;
  const auto result = model.evaluate(in);
  ASSERT_EQ(result.status, msis21::Status::Ok);
  // Independent MSISCALC calculation with the decimal inputs read directly as REAL(8).
  constexpr double kExpectedO = 3.6130995807491412e+09;
  const double rel = std::abs(result.out.o - kExpectedO) / kExpectedO;
  EXPECT_LE(rel, 1.0e-12);
}

// Reference values from NRLMSIS 2.1 MSISCALC, gfortran -DDBLE,
// REAL(8) inputs, msis21.parm, density converted from kg/m^3 to g/cm^3.
/** @brief Verify temperature and density just above, at and below sea level. */
TEST(GoldenVectors, TemperatureSplineAcrossSeaLevel) {
  auto model = msis21::Model::load_from_file(msis21_data_path("msis21.parm"), {});
  msis21::Input input{70178, 64800, 0, 0, 0, 18, 150, 150, 4};
  struct Point {
    double altitude_km;
    double temperature_k;
    double density_g_cm3;
  };
  constexpr Point points[] = {
      {-0.001, 299.13717671790124, 1.1671311250645224e-3},
      {0.0, 299.13353451545635, 1.1670124031034077e-3},
      {0.001, 299.1298906306622, 1.1668936983540428e-3},
  };
  for (const auto& point : points) {
    SCOPED_TRACE(point.altitude_km);
    input.alt_km = point.altitude_km;
    const auto result = model.evaluate(input);
    ASSERT_EQ(result.status, msis21::Status::Ok);
    EXPECT_NEAR(result.out.t, point.temperature_k, 1e-8 * point.temperature_k);
    EXPECT_NEAR(result.out.rho, point.density_g_cm3, 1e-8 * point.density_g_cm3);
  }
}

/** @brief Resolve small spatial displacements in both Ap modes against Fortran derivatives. */
TEST(GoldenVectors, SpatialSensitivity) {
  using namespace msis21;
  const auto model = Model::load(msis21_data_path("msis21.parm"));
  ASSERT_TRUE(model);
  // Signed SI mass derivatives per km or degree. The independent REAL(8) MSISCALC
  // controls combine centered slopes at ±0.256/0.128 km or ±0.032/0.016 degrees.
  struct Axis {
    double Query::*field;
    double step;
    double daily;
    double storm;
  };
  constexpr Axis axes[] = {
      {&Query::altitude_km, 0.02, -4.51848003587e-14, -4.79646793322e-14},
      {&Query::latitude_deg, 0.0025, 1.57740947705e-14, 1.81682998825e-14},
      {&Query::longitude_deg, 0.0025, 1.07001949724e-15, -1.54770375702e-15},
  };
  for (bool storm : {false, true}) {
    SCOPED_TRACE(storm);
    Query center{178, 64800, 400, 45, 120, 150, 142, DailyAp{72}};
    if (storm)
      center.geomagnetic = ApHistory{72, 77, 75, 73, 71, 62, 46};
    const auto profile = model->prepare_profile(center);
    ASSERT_TRUE(profile);
    for (const auto& axis : axes) {
      const double expected = storm ? axis.storm : axis.daily;
      SCOPED_TRACE(expected);
      // The smallest step lies below one binary32 spacing in every coordinate.
      // Cancellation at this scale limits the accuracy of the centered slope.
      for (double step : {axis.step, axis.step / 2, 1e-6}) {
        SCOPED_TRACE(step);
        auto low = center, high = center;
        low.*axis.field -= step;
        high.*axis.field += step;
        const auto a = model->evaluate(low);
        const auto b = model->evaluate(high);
        ASSERT_TRUE(a);
        ASSERT_TRUE(b);
        const double slope = (b->mass_density_kg_m3() - a->mass_density_kg_m3()) / (2 * step);
        const double tolerance = step == 1e-6 ? 1e-3 : 1e-6;
        EXPECT_NEAR(slope, expected, std::abs(expected) * tolerance);
        if (axis.field == &Query::altitude_km) {
          const auto sample = profile->evaluate(high.altitude_km);
          ASSERT_TRUE(sample);
          EXPECT_EQ(sample->mass_density_kg_m3(), b->mass_density_kg_m3());
        }
      }
    }
  }
}

/** @brief Preserve fractional time, flux and geomagnetic forcing through the shared kernel. */
TEST(GoldenVectors, FractionalDrivers) {
  using namespace msis21;
  const auto model = Model::load(msis21_data_path("msis21.parm"));
  ASSERT_TRUE(model);
  Query q{178, 64800.0012, 400, 45, 120, 150.000004, 142.000005, DailyAp{72.000001}};
  const auto daily = model->evaluate(q);
  ASSERT_TRUE(daily);
  // Independent REAL(8) MSISCALC results in kg/m³ at the stated epoch.
  constexpr double expected_daily = 2.4497157000034515e-12;
  EXPECT_NEAR(daily->mass_density_kg_m3(), expected_daily, expected_daily * 1e-11);
  q.geomagnetic = ApHistory{72.000001, 77.000001, 75.000002, 73.000003,
                            71.000003, 62.000001, 46.000001};
  const auto storm = model->evaluate(q);
  ASSERT_TRUE(storm);
  constexpr double expected_storm = 2.6411868771433398e-12;
  EXPECT_NEAR(storm->mass_density_kg_m3(), expected_storm, expected_storm * 1e-11);
}

/** @brief Check the influence of the oldest mean and independence from daily Ap in storm mode. */
TEST(GoldenVectors, StormModeUsesCurrentThroughOldestAp) {
  msis21::Options options;
  options.switches.legacy[8] = -1;
  auto model = msis21::Model::load_from_file(msis21_data_path("msis21.parm"), options);
  msis21::Input input{70178, 64800, 400, 0, 0, 18, 150, 150, 20};
  input.has_ap_history = true;
  input.ap_history = {20, 100, 40, 20, 10, 8, 4};
  const auto check_density = [&](double expected_g_cm3) {
    const auto result = model.evaluate(input);
    ASSERT_EQ(result.status, msis21::Status::Ok);
    EXPECT_NEAR(result.out.rho, expected_g_cm3, 1e-8 * expected_g_cm3);
  };
  check_density(4.0868421408443371e-15);
  input.ap_history[6] = 80;  // Change only the 36–57 hour average.
  check_density(4.1220395153229387e-15);
  input.ap_history[0] = 80;  // Daily Ap must have no effect in storm mode.
  check_density(4.1220395153229387e-15);
}

/** @brief Perturb one history entry at a time against paired Fortran controls. */
TEST(GoldenVectors, DailyControlAndEachApHistorySlot) {
  // Independent MSISCALC runs, raising exactly one element from 4 to 100.
  constexpr double quiet = 3.3853654641104253e-15;
  constexpr std::array<double, 7> storm_density = {
      quiet, 3.7527718624208983e-15, 3.6425625008617360e-15, 3.5680279393131839e-15,
      3.5167050501029602e-15, 3.7304798347956241e-15, 3.4190669665819421e-15};
  const auto path = msis21_data_path("msis21.parm");
  const auto daily = msis21::Model::load_from_file(path, {});
  msis21::Options options;
  options.switches.legacy[8] = -1;
  const auto storm = msis21::Model::load_from_file(path, options);
  msis21::Input input{70178, 64800, 400, 0, 0, 18, 150, 150, 4};
  const auto control = daily.evaluate(input);
  ASSERT_EQ(control.status, msis21::Status::Ok);
  EXPECT_NEAR(control.out.rho, quiet, 1e-8 * quiet);
  EXPECT_NEAR(control.out.t, 1158.2837720418788, 1e-5);
  EXPECT_EQ(storm.evaluate(input).status, msis21::Status::InvalidInput);

  input.has_ap_history = true;
  for (std::size_t i = 0; i < input.ap_history.size(); ++i) {
    SCOPED_TRACE(i);
    input.ap_history.fill(4);
    input.ap_history[i] = 100;
    const auto a = daily.evaluate(input);
    const auto b = storm.evaluate(input);
    ASSERT_EQ(a.status, msis21::Status::Ok);
    ASSERT_EQ(b.status, msis21::Status::Ok);
    const double daily_density = i == 0 ? 4.6426180342695567e-15 : quiet;
    EXPECT_NEAR(a.out.rho, daily_density, 1e-8 * daily_density);
    EXPECT_NEAR(b.out.rho, storm_density[i], 1e-8 * storm_density[i]);
  }
}
