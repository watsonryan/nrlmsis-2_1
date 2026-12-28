/**
 * @file sample.cpp
 * @brief Load NRLMSIS 2.1 and print one equatorial sample in SI units.
 * @author Watson
 */
#include <msis21/msis21.hpp>

#include <iomanip>
#include <iostream>

/**
 * @brief Evaluate the day 178 reference query at a geodetic height of 400 km.
 * @param argc Number of arguments including the program name.
 * @param argv The program name and the path to msis21.parm.
 * @return Zero on success, 1 for usage, 2 for loading, 3 for evaluation or 4 for output errors.
 */
int main(int argc, char **argv) {
  if (argc != 2) {
    std::cerr << "Pass the path to msis21.parm\n";
    return 1;
  }
  auto model = msis21::Model::load(argv[1]);
  if (!model) {
    std::cerr << model.error().path << " " << msis21::status_to_string(model.error().status)
              << '\n';
    return 2;
  }
  const msis21::Query query{
      .day_of_year = 178,
      .ut_seconds = 64800,
      .altitude_km = 400,
      .latitude_deg = 0,
      .longitude_deg = 0,
      .f107_average = 150,
      .f107_previous_day = 150,
      .geomagnetic = msis21::DailyAp{4},
  };
  auto sample = model->evaluate(query);
  if (!sample) {
    std::cerr << msis21::status_to_string(sample.error()) << '\n';
    return 3;
  }
  std::cout << std::setprecision(12) << sample->mass_density_kg_m3() << " kg/m^3\n"
            << sample->temperature_k() << " K\n";

  if (!std::cout.flush()) {
    std::cerr << "Failed to write sample\n";
    return 4;
  }
}
