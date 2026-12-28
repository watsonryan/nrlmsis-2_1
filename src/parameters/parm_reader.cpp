/**
 * @file parm_reader.cpp
 * @brief Validate and load the column-major NRLMSIS 2.1 coefficient array.
 * @note Modified 2026-12-25 to validate representation, content and options
 *       before publishing the coefficient set.
 * @note Modified 2026-12-27 to reject paths truncated by native file APIs.
 * @author Watson
 */

#include "msis21/detail/parm_reader.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <fstream>
#include <limits>
#include <utility>

namespace msis21::detail {
/** @brief Checks on coefficient values before publication of a model. */
namespace {

static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 &&
                  std::endian::native == std::endian::little,
              "msis21.parm requires a little-endian IEEE-754 binary64 host");

/**
 * @brief Check coefficient finiteness and the unforced temperature profile before publication.
 * @param parameters Fully populated coefficient matrix with the expected dimensions.
 * @return True if all values are finite, the baseline temperatures and gradient are positive and
 *   the exosphere is warmer than the Bates base.
 */
bool valid_coefficients(const Parameters& parameters) {
  if (!std::ranges::all_of(parameters.beta, [](double x) { return std::isfinite(x); })) {
    return false;
  }

  // Row zero is the constant basis term. The lower spline represents inverse
  // temperature. The upper profile requires a positive gradient and Tex > Tb.
  const auto base = [&](int column) {
    return parameters.beta[static_cast<std::size_t>(column) * kMaxBasisFunctions];
  };
  for (int col = 0; col <= kItb0; ++col) {
    if (base(col) <= 0.0) {
      return false;
    }
  }
  return base(kItgb0) > 0.0 && base(kItex) > base(kItb0);
}

}  // namespace

Status load_parameters(const std::filesystem::path& parm_path, Parameters& out,
                       const Options& options) {
  Parameters candidate;
  if (const auto status = prepare_switches(options, candidate.switches); status != Status::Ok) {
    return status;
  }

  if (parm_path.native().contains(std::filesystem::path::value_type{})) {
    return Status::ParmFileReadError;
  }

  std::error_code ec;
  const auto file = std::filesystem::status(parm_path, ec);
  if (file.type() == std::filesystem::file_type::not_found) {
    return Status::ParmFileNotFound;
  }
  if (ec || !std::filesystem::is_regular_file(file)) {
    return Status::ParmFileReadError;
  }

  std::ifstream stream(parm_path, std::ios::binary | std::ios::ate);
  if (!stream) {
    return Status::ParmFileReadError;
  }
  constexpr std::size_t count = kMaxBasisFunctions * kParmColumnCount;
  constexpr std::streamsize bytes = count * sizeof(double);
  if (stream.tellg() != std::streampos(bytes)) {
    return Status::ParmFileFormatError;
  }

  candidate.rows = kMaxBasisFunctions;
  candidate.cols = kParmColumnCount;
  candidate.beta.resize(count);
  stream.seekg(0, std::ios::beg);
  if (!stream.read(reinterpret_cast<char*>(candidate.beta.data()), bytes)) {
    return Status::ParmFileReadError;
  }
  if (!valid_coefficients(candidate)) {
    return Status::ParmFileInvalidData;
  }

  out = std::move(candidate);
  return Status::Ok;
}

}  // namespace msis21::detail
