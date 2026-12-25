/**
 * @file weather_check.cpp
 * @brief Check the Astroforces provider and adapter against an installed model.
 * @author Watson
 */
#include <astroforces/adapters/nrlmsis21_adapter.hpp>
#include <astroforces/weather/celestrak_csv_provider.hpp>

#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>

/** @brief Equatorial test states and expected results at UT weather boundaries. */
namespace {
/** @brief Production NRLMSIS adapter under test. */
using Adapter = astroforces::adapters::Nrlmsis21AtmosphereAdapter;
/** @brief CelesTrak reader used to construct each weather snapshot. */
using Provider = astroforces::weather::CelesTrakCsvSpaceWeatherProvider;
using astroforces::core::Status;
using namespace std::chrono;

/**
 * @brief Construct the fixed Greenwich reference state.
 * @param utc UTC epoch on the Unix time scale.
 * @return ECEF state 400 km above the WGS84 equator.
 */
astroforces::core::StateVector at_equator(sys_seconds utc) {
  return {.epoch = {static_cast<double>(utc.time_since_epoch().count())},
          .position_m = {6778137.0, 0.0, 0.0},
          .frame = astroforces::core::Frame::ECEF};
}

/** @brief Independent MSISCALC values for a single geomagnetic mode. */
struct Expected {
  /** @brief Total neutral mass density in kg/m³. */
  double density_kg_m3;
  /** @brief Local neutral temperature in kelvin. */
  double temperature_k;
};
/** @brief Paired daily and storm reference for a weather boundary. */
struct Case {
  /** @brief UTC instant at which to sample the weather archive. */
  sys_seconds utc;
  /** @brief Fortran reference with legacy switch 9 set to +1. */
  Expected daily;
  /** @brief Fortran reference with legacy switch 9 set to −1. */
  Expected storm;
};

/**
 * @brief Apply the relative tolerance to a positive reference value.
 * @param actual Value returned by the adapter.
 * @param expected Independent SI reference.
 * @return True for a finite result within 1e−8 relative error.
 */
bool matches(double actual, double expected) {
  return std::isfinite(actual) && std::abs(actual - expected) <= 1e-8 * expected;
}
}  // namespace

/**
 * @brief Verify daily and storm samples and the first usable 57-hour history.
 * @param argc Number of arguments including the program name.
 * @param argv The program name, synthetic weather CSV and coefficient file.
 * @return Zero on success, 1 on disagreement or 2 on configuration failure.
 */
int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr << "usage: weather_check synthetic.csv msis21.parm\n";
    return 2;
  }
  const auto provider = Provider::Create({.csv_file = argv[1]});
  const auto daily = Adapter::Create({.parm_file = argv[2]});
  const auto storm = Adapter::Create({.parm_file = argv[2], .ap_mode = Adapter::ApMode::Storm});
  if (!provider || !daily || !storm) {
    std::cerr << "Unable to initialize provider or model\n";
    return 2;
  }

  constexpr auto day = sys_days{2026y / June / 27};
  // NRLMSIS 2.1 MSISCALC, gfortran -cpp -DDBLE -O0. See docs/ASTROFORCES.md.
  constexpr Case cases[] = {
      {day - seconds{1},
       {2.5758210929006793e-12, 966.05769536798357},
       {2.6929166016231395e-12, 958.63571462516472}},
      {day,
       {2.8362136581561971e-12, 990.17488551866370},
       {2.8242188231239564e-12, 973.35344186508007}},
      {day + hours{18} - seconds{1},
       {4.2528466723260442e-12, 1177.8330631863396},
       {4.4143718829668684e-12, 1176.7690027603173}},
      {day + hours{18},
       {4.2526963466836372e-12, 1177.8225898937906},
       {4.4337273089307669e-12, 1177.2969036768511}},
  };
  for (const auto& test : cases) {
    const auto state = at_equator(test.utc);
    const auto weather = provider->at(state.epoch);
    for (const auto* model : {daily.get(), storm.get()}) {
      const bool is_daily = model == daily.get();
      const auto expected = is_daily ? test.daily : test.storm;
      const auto actual = model->evaluate(state, weather);
      if (actual.status != Status::Ok || !matches(actual.density_kg_m3, expected.density_kg_m3) ||
          !matches(actual.temperature_k, expected.temperature_k)) {
        std::cerr << std::setprecision(17) << (is_daily ? "Daily" : "Storm")
                  << " mismatch at Unix " << state.epoch.utc_seconds
                  << ". Expected " << expected.density_kg_m3 << " kg/m^3 and "
                  << expected.temperature_k << " K, got " << actual.density_kg_m3
                  << " kg/m^3 and " << actual.temperature_k << " K\n";
        return 1;
      }
    }
  }

  const auto first_storm = day - days{4} + hours{57};
  const auto early = at_equator(first_storm - seconds{1});
  const auto ready = at_equator(first_storm);
  const auto incomplete = provider->at(early.epoch);
  if (daily->evaluate(early, incomplete).status != Status::Ok ||
      storm->evaluate(early, incomplete).status != Status::DataUnavailable ||
      storm->evaluate(ready, provider->at(ready.epoch)).status != Status::Ok) {
    std::cerr << "Unexpected availability at the 57-hour history boundary\n";
    return 1;
  }
  std::cout << "Production adapter matched eight SI references and the history boundary\n";
}
