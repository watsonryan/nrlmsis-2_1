/**
 * @file msis_cli.cpp
 * @brief Evaluate one legacy NRLMSIS point and print CGS densities and kelvin.
 * @author Watson
 */

#include "cli_common.hpp"

#include <iomanip>
#include <iostream>
#include <string_view>

/**
 * @brief Parse a point and print all eleven outputs in legacy field order.
 * @param argc Number of arguments including the program name.
 * @param argv Optional coefficient path followed by nine numeric drivers, or --help.
 * @return Zero for success or help, 1 for usage, 2 for load, 3 for evaluation or 4 for output.
 */
int main(int argc, char **argv) {
  constexpr auto usage =
      "Usage: msis21_cli [--parm path] iyd sec alt_km glat_deg glon_deg stl_hr f107a f107 ap\n"
      "Output units are g/cm^3 for rho, cm^-3 for species and K for t.\n"
      "The default coefficient path is data/msis21.parm in the working directory.\n";
  cli::Args args(argv + 1, argc - 1);
  if (args.size() == 1 && std::string_view(args.front()) == "--help") {
    std::cout << usage;
    return cli::finish_output();
  }
  const auto path = cli::parm_path(args);
  msis21::Input in;
  if (!cli::parse_point(args, in)) {
    std::cerr << "Expected nine numeric inputs.\n" << usage;
    return 1;
  }
  const auto model = cli::load(path);
  if (!model) {
    return 2;
  }
  const auto result = model->evaluate(in);
  if (result.status != msis21::Status::Ok) {
    std::cerr << "Evaluation failed (" << msis21::status_to_string(result.status) << ")\n";
    return 3;
  }

  // Preserve the field names, order and precision used by the parity script.
  const auto &out = result.out;
  std::cout << "status=Ok(0)\n"
            << std::scientific << std::setprecision(16) << "he=" << out.he << " o=" << out.o
            << " n2=" << out.n2 << " o2=" << out.o2 << " ar=" << out.ar << " rho=" << out.rho
            << " h=" << out.h << " n=" << out.n << " oa=" << out.o_anom << " no=" << out.no
            << " t=" << out.t << '\n';
  return cli::finish_output();
}
