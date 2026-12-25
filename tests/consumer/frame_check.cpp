/**
 * @file frame_check.cpp
 * @brief Check that an installed frames library resolves the EOP parser.
 * @author Watson
 */
#include <msis21/eop.hpp>
#include <sstream>

/**
 * @brief Exercise the installed parser with an empty stream.
 * @return Zero only when the parser reports the expected empty-input error.
 */
int main() {
  std::istringstream input;
  const auto result = msis21::eop::Series::parse(input);
  return !result && result.error().code == msis21::eop::Error::empty ? 0 : 1;
}
