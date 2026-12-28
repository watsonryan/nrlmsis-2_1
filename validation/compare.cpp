/**
 * @file compare.cpp
 * @brief Emit full-precision CGS rows for comparison with NRL Fortran.
 * @author Watson
 */
#include <msis21/msis21.hpp>

#include <cctype>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>

/**
 * @brief Read one legacy request per line with all seven Ap entries.
 * @param argc Number of arguments including the program name.
 * @param argv The program name, coefficient path and daily or storm mode.
 * @return Zero for a complete stream or a nonzero usage, load, input, evaluation or I/O code.
 */
int main(int argc, char **argv) {
  if (argc != 3)
    return 1;
  const std::string_view mode = argv[2];
  if (mode != "storm" && mode != "daily")
    return 1;
  msis21::Options options;
  if (mode == "storm")
    options.switches.legacy[8] = -1;
  const auto m = msis21::Model::load(argv[1], options);
  if (!m) {
    std::cerr << msis21::status_to_string(m.error().status) << '\n';
    return 2;
  }
  std::cout << std::setprecision(17);
  std::string line;
  std::size_t row = 0;
  while (std::getline(std::cin, line)) {
    ++row;
    std::istringstream in(line);
    msis21::Input q{};
    // Stream extraction alone accepts joined fields such as "64800+400".
    const auto next = [&](double &value) {
      return std::isspace(in.peek()) && (in >> value) && std::isfinite(value);
    };
    if (!(in >> q.iyd) || !next(q.sec) || !next(q.alt_km) || !next(q.glat_deg) ||
        !next(q.glon_deg) || !next(q.stl_hr) || !next(q.f107a) || !next(q.f107))
      return 3;
    for (auto &a : q.ap_history)
      if (!next(a))
        return 3;
    if (!(in >> std::ws).eof())
      return 3;
    q.has_ap_history = true;
    q.ap = q.ap_history[0];
    const auto result = m->evaluate(q);
    if (result.status != msis21::Status::Ok) {
      std::cerr << "row " << row << " " << msis21::status_to_string(result.status) << '\n';
      return 4;
    }
    const auto &x = result.out;
    std::cout << x.he << ' ' << x.o << ' ' << x.n2 << ' ' << x.o2 << ' ' << x.ar << ' ' << x.rho
              << ' ' << x.h << ' ' << x.n << ' ' << x.o_anom << ' ' << x.no << ' ' << x.t << '\n';
  }
  return row && std::cin.eof() && !std::cin.bad() && std::cout.flush() ? 0 : 5;
}
