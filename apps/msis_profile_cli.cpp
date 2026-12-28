/**
 * @file msis_profile_cli.cpp
 * @brief Print a descending profile of total and oxygen mass densities.
 * @author Watson
 */

#include "cli_common.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <string_view>

/** @brief Formatting of optional oxygen densities in the profile output. */
namespace {
/**
 * @brief Convert oxygen number density to partial mass density in g/cm³.
 * @param[out] out Output stream for the value or NA.
 * @param number_per_m3 Available oxygen atoms per m³, or an empty optional.
 */
void write_oxygen(std::ostream &out, std::optional<double> number_per_m3) {
  if (!number_per_m3) {
    out << "NA";
    return;
  }
  constexpr double avogadro = 6.02214076e23;
  constexpr double oxygen_mass_g = (31.9988 / 2.0) / avogadro;
  out << *number_per_m3 * 1e-6 * oxygen_mass_g;
}
} // namespace

/**
 * @brief Prepare a fixed-weather profile and emit only a complete sweep.
 * @param argc Number of arguments including the program name.
 * @param argv Optional --parm path and start, end and positive step in km, or --help.
 * @return Zero for success or help, 1 for usage, 2 for load, 3 for evaluation or 4 for output.
 */
int main(int argc, char **argv) {
  constexpr auto usage =
      "Usage: msis21_profile_cli [--parm path] [start_km end_km step_km]\n"
      "Defaults are data/msis21.parm and 2000 250 25. Missing oxygen is printed as NA.\n";
  cli::Args args(argv + 1, argc - 1);
  if (args.size() == 1 && std::string_view(args.front()) == "--help") {
    std::cout << usage;
    return cli::finish_output();
  }
  const auto path = cli::parm_path(args);
  double start = 2000.0;
  double end = 250.0;
  double step = 25.0;
  if (!args.empty() && (args.size() != 3 || !cli::real(args[0], start) ||
                        !cli::real(args[1], end) || !cli::real(args[2], step))) {
    std::cerr << usage;
    return 1;
  }
  if (step <= 0 || start < end || start > 2000 || end < -1) {
    std::cerr << "Require -1 <= end_km <= start_km <= 2000 and a positive step_km.\n";
    return 1;
  }
  // Compute each point by index. Allow endpoint rounding for decimal steps.
  constexpr int max_rows = 100000;
  // Only the nearest step can round to the endpoint, even for adjacent doubles.
  const double scale = std::max(std::abs(start), std::abs(end));
  const double tolerance = std::min(step / 2, 4 * std::numeric_limits<double>::epsilon() * scale);
  if (start > end && ((start - end) / step >= max_rows || start - step == start)) {
    std::cerr << "The step must advance the altitude and produce at most " << max_rows
              << " rows.\n";
    return 1;
  }

  const auto model = cli::load(path);
  if (!model) {
    return 2;
  }
  const auto profile =
      model->prepare_profile(msis21::Query{178, 43200, start, 0, 0, 150, 150, msis21::DailyAp{4}});
  if (!profile) {
    std::cerr << "Profile preparation failed (" << msis21::status_to_string(profile.error())
              << ")\n";
    return 3;
  }
  double previous = start;
  std::ostringstream rows;
  rows << "# alt_km rho_g_cm3 o_g_cm3 ao_g_cm3 status\n";
  for (int i = 0;; ++i) {
    const double z = std::fma(-step, i, start);
    const double altitude = i > 0 && std::abs(z - end) < tolerance ? end : z;
    if (altitude < end) {
      break;
    }
    if (i == max_rows || (i > 0 && altitude >= previous)) {
      std::cerr << "Reduce the row count or increase the step to produce distinct altitudes.\n";
      return 1;
    }
    previous = altitude;
    const auto result = profile->evaluate(altitude);
    if (!result) {
      std::cerr << "Evaluation failed at " << altitude << " km ("
                << msis21::status_to_string(result.error()) << ")\n";
      return 3;
    }
    // Shortest round-tripping representation keeps adjacent altitudes distinguishable.
    rows << std::format("{}", altitude) << ' ' << std::scientific
         << std::setprecision(16) << result->mass_density_kg_m3() * 1e-3 << ' ';
    write_oxygen(rows, result->number_density_m3(msis21::Species::AtomicOxygen));
    rows << ' ';
    write_oxygen(rows, result->number_density_m3(msis21::Species::AnomalousOxygen));
    rows << " 0\n";
    if (altitude == end) {
      break;
    }
  }
  std::cout << rows.view();
  return cli::finish_output();
}
