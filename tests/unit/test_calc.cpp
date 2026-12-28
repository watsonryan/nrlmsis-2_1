/**
 * @file test_calc.cpp
 * @brief Unit tests for msiscalc plumbing.
 * @author Watson
 */

#include "msis21/detail/calc.hpp"
#include "msis21/detail/constants.hpp"
#include "msis21/detail/parm_reader.hpp"

#include "msis21/detail/utils.hpp"
#include "msis21/model.hpp"
#include "test_paths.hpp"

#include <cmath>
#include <limits>
#include <set>

#include <gtest/gtest.h>

/** @brief Reject negative UT seconds before using the coefficient matrix. */
TEST(Calc, InvalidInputRejected) {
  EXPECT_EQ(msis21::detail::CalcResult{}.status, msis21::Status::NotInitialized);
  msis21::detail::Parameters params;
  params.rows = msis21::detail::kMaxBasisFunctions;
  params.cols = msis21::detail::kParmColumnCount;
  params.beta.resize(params.rows * params.cols, 0.0);

  msis21::Input in;
  in.iyd = 70178;
  in.sec = -1.0;

  msis21::Options options;
  const auto res = msis21::detail::evaluate_msiscalc(in, options, params);
  EXPECT_EQ(res.status, msis21::Status::InvalidInput);
}

/** @brief Reject nonfinite or out-of-range values in each active driver and Ap slot. */
TEST(Calc, RejectsNonfiniteOrOutOfRangeDrivers) {
  const auto model = msis21::Model::load_from_file(msis21_data_path("msis21.parm"), {});
  using msis21::Input;
  using msis21::Status;
  const Input control{70178, 64800, 400, 0, 0, 18, 150, 150, 4};
  for (double value : {std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::infinity(),
                       -std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::max()}) {
    SCOPED_TRACE(value);
    for (auto field : {&Input::sec, &Input::alt_km, &Input::glat_deg, &Input::glon_deg,
                       &Input::stl_hr, &Input::f107a, &Input::f107, &Input::ap}) {
      auto input = control;
      input.*field = value;
      EXPECT_EQ(model.evaluate(input).status, Status::InvalidInput);
    }
    auto input = control;
    input.has_ap_history = true;
    for (auto& ap : input.ap_history) {
      ap = value;
      EXPECT_EQ(model.evaluate(input).status, Status::InvalidInput);
      ap = 4.0;
    }
  }
}

/** @brief Check weather bounds on the supplied doubles before any arithmetic. */
TEST(Calc, WeatherBoundsRetainDoubleResolution) {
  using msis21::Status;
  const auto model = msis21::Model::load_from_file(msis21_data_path("msis21.parm"), {});
  msis21::Input input{70178, 64800, 400, 45, 120, 18, 150, 142, 4};
  constexpr double min_flux = std::numeric_limits<float>::min();
  constexpr double max_weather = std::numeric_limits<float>::max();
  input.f107 = min_flux;
  EXPECT_EQ(model.evaluate(input).status, Status::Ok);
  input.f107 = std::nextafter(min_flux, 0.0);
  EXPECT_EQ(model.evaluate(input).status, Status::InvalidInput);
  input.f107 = 1e-60;
  EXPECT_EQ(model.evaluate(input).status, Status::InvalidInput);
  input.f107 = 142;
  input.ap = std::nextafter(max_weather, std::numeric_limits<double>::infinity());
  EXPECT_EQ(model.evaluate(input).status, Status::InvalidInput);
}

/** @brief Distinguish a valid boundary input from the absence of all mass contributors. */
TEST(Calc, BoundsAndGeopotentialDomain) {
  using msis21::Status;
  const auto model = msis21::Model::load_from_file(msis21_data_path("msis21.parm"), {});
  msis21::Input input{70178, 86400, 400, 0, 360, 24, 150, 150, 4};
  for (int day : {-1, 0, 70000, 70367}) {
    input.iyd = day;
    EXPECT_EQ(model.evaluate(input).status, Status::InvalidInput);
  }
  input.iyd = 70366;
  EXPECT_EQ(model.evaluate(input).status, Status::Ok);
  input.sec = 86401;
  EXPECT_EQ(model.evaluate(input).status, Status::InvalidInput);
  input.sec = 64800;
  for (double lon : {-180.1, 360.1}) {
    input.glon_deg = lon;
    EXPECT_EQ(model.evaluate(input).status, Status::InvalidInput);
  }
  input.glon_deg = -180;
  input.alt_km = -1;
  input.glat_deg = 60;
  EXPECT_EQ(model.evaluate(input).status, Status::OutOfDomain);
  input.glat_deg = 0;
  auto equator = model.evaluate(input);
  ASSERT_EQ(equator.status, Status::Ok);
  EXPECT_GT(equator.out.rho, 0.0);
  EXPECT_EQ(equator.out.o, msis21::kMissingDensity);
  EXPECT_NE(equator.out.n2, msis21::kMissingDensity);
}

/** @brief Detect failed calculations even for species excluded from the mass sum. */
TEST(Calc, ReportsInvalidNumericalResults) {
  using msis21::Status;
  using namespace msis21::detail;
  Parameters parameters;
  ASSERT_EQ(load_parameters(msis21_data_path("msis21.parm"), parameters), Status::Ok);
  const msis21::Input input{70178, 64800, 400, 0, 0, 18, 150, 150, 4};
  ProfileData profile;
  ASSERT_EQ(prepare_profile(input, parameters, ApMode::Daily, profile), Status::Ok);
  auto invalid = profile;
  invalid.temperature.tex = std::numeric_limits<double>::quiet_NaN();
  EXPECT_EQ(evaluate_profile(invalid, 400).status, Status::NumericalError);
  invalid = profile;
  invalid.species.back().lndref = 1e9;  // Overflow NO, which does not contribute to mass.
  EXPECT_EQ(evaluate_profile(invalid, 400).status, Status::NumericalError);
  parameters.beta.pop_back();
  EXPECT_EQ(evaluate_prepared(input, parameters).status, Status::ParmFileFormatError);
}

/** @brief Bracket each knot and species cutoff at five latitudes including the poles. */
TEST(Calc, SamplesBothSidesOfGeopotentialBoundaries) {
  using namespace msis21::detail;
  const auto model = msis21::Model::load_from_file(msis21_data_path("msis21.parm"), {});
  std::set<double> heights{kZetaF, kZetaA, kZetaB, 50.0, 72.5, 75.0, 90.0, 120.0};
  heights.insert(kNodesTN.begin(), kNodesTN.end());
  heights.insert(kNodesO1.begin(), kNodesO1.end());
  heights.insert(kNodesNO.begin(), kNodesNO.end());
  for (double lat : {-90.0, -45.0, 0.0, 45.0, 90.0}) {
    SCOPED_TRACE(lat);
    for (double height : heights) {
      if (height < 0.0) {
        continue;  // Knots below the valid geodetic range.
      }
      SCOPED_TRACE(height);
      for (double offset : {-0.001, 0.001}) {
        const double altitude = gph2alt(lat, height + offset);
        const auto result = model.evaluate({70178, 64800, altitude, lat, 0, 18, 150, 150, 4});
        ASSERT_EQ(result.status, msis21::Status::Ok);
        const auto& out = result.out;
        EXPECT_GT(out.rho, 0.0);
        EXPECT_GT(out.t, 0.0);
        EXPECT_EQ(out.o == kDmissing, height + offset < 50.0);
        EXPECT_EQ(out.no == kDmissing, height + offset < 72.5);
        EXPECT_EQ(out.h == kDmissing, height + offset < 75.0);
        EXPECT_EQ(out.n == kDmissing, height + offset < 90.0);
        EXPECT_EQ(out.o_anom == kDmissing, height + offset < 120.0);
      }
    }
  }
}

/** @brief Reject unusable fits even at heights that would skip the damaged species. */
TEST(Calc, InvalidSpeciesFitCannotBecomeReady) {
  using namespace msis21::detail;
  using msis21::Status;
  Parameters parameters;
  ASSERT_EQ(load_parameters(msis21_data_path("msis21.parm"), parameters), Status::Ok);
  const msis21::Input input{70178, 64800, 0, 0, 0, 18, 150, 150, 4};
  ProfileData profile;
  // Constant coefficients of N2 HML, O2 HR, O HC, O* HC and NO HMU.
  for (int column : {27, 44, 51, 109, 116}) {
    SCOPED_TRACE(column);
    auto& value = parameters.beta[column * parameters.rows];
    const double saved = value;
    value = 0.0;
    EXPECT_EQ(prepare_profile(input, parameters, ApMode::Daily, profile), Status::NumericalError);
    value = saved;
    EXPECT_EQ(prepare_profile(input, parameters, ApMode::Daily, profile), Status::Ok);
  }
  parameters.beta[27 * parameters.rows] = -1.0;
  EXPECT_EQ(prepare_profile(input, parameters, ApMode::Daily, profile), Status::NumericalError);
  parameters.beta[27 * parameters.rows] = 1e-30;  // Distinct widths can round to coincident nodes.
  EXPECT_EQ(prepare_profile(input, parameters, ApMode::Daily, profile), Status::NumericalError);
}
