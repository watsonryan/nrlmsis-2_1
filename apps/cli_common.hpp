/**
 * @file cli_common.hpp
 * @brief Shared argument parsing and coefficient loading for command-line programs.
 * @author Watson
 */
#pragma once

#include "msis21/model.hpp"

#include <cctype>
#include <cerrno>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <optional>
#include <span>
#include <string_view>

/** @brief Command-line helpers shared by the point, profile and benchmark tools. */
namespace cli {

/** @brief Non-owning view of the remaining command-line tokens. */
using Args = std::span<const char *const>;

/**
 * @brief Read a leading path option when both tokens are present.
 * @param[in,out] args Remove the option and its value on a match.
 * @param option Exact flag spelling to recognize.
 * @param fallback Default path when the first two tokens do not match.
 * @return The selected argument or the fallback pointer.
 */
inline const char *take_path(Args &args, std::string_view option, const char *fallback) {
  if (args.size() < 2 || args.front() != option) {
    return fallback;
  }
  const char *value = args[1];
  args = args.subspan(2);
  return value;
}

/**
 * @brief Select the coefficient file for this invocation.
 * @param[in,out] args Consume a leading --parm and its path when present.
 * @return The supplied path or data/msis21.parm relative to the working directory.
 */
inline const char *parm_path(Args &args) { return take_path(args, "--parm", "data/msis21.parm"); }

/**
 * @brief Parse an entire base-ten integer token.
 * @param token Text containing the integer.
 * @param[out] value Parsed result, meaningful only on success.
 * @return True if all characters were consumed without conversion errors.
 */
inline bool integer(std::string_view token, int &value) {
  const auto end = token.data() + token.size();
  const auto result = std::from_chars(token.data(), end, value);
  return result.ec == std::errc{} && result.ptr == end;
}

// Some libc++ versions lack floating-point from_chars. Parse the point inputs
// directly into float, matching the legacy Fortran driver before promotion.
/**
 * @brief Parse a complete finite real token using the selected input precision.
 * @param token Null-terminated numeric text without leading whitespace.
 * @param[out] value Parsed number on success.
 * @param legacy_float Round to float during parsing for Fortran input parity.
 * @return True if conversion consumed the full token without a range error.
 */
inline bool real(const char *token, double &value, bool legacy_float = false) {
  if (std::isspace(static_cast<unsigned char>(*token))) {
    return false;
  }
  char *end = nullptr;
  errno = 0;
  value = legacy_float ? std::strtof(token, &end) : std::strtod(token, &end);
  return end != token && *end == '\0' && errno == 0 && std::isfinite(value);
}

/**
 * @brief Decode one legacy nine-column point request.
 * @param args Ordered tokens from YYDDD through daily Ap.
 * @param[out] in Parsed drivers, valid only when the entire row parses.
 * @return True on syntactic success. The model checks physical bounds.
 */
inline bool parse_point(Args args, msis21::Input &in) {
  return args.size() == 9 && integer(args[0], in.iyd) && real(args[1], in.sec, true) &&
         real(args[2], in.alt_km, true) && real(args[3], in.glat_deg, true) &&
         real(args[4], in.glon_deg, true) && real(args[5], in.stl_hr, true) &&
         real(args[6], in.f107a, true) && real(args[7], in.f107, true) &&
         real(args[8], in.ap, true);
}

/**
 * @brief Load one model and print any initialization failure to standard error.
 * @param path Path to the binary coefficient matrix.
 * @param options Legacy switch settings.
 * @return Initialized model or an empty optional after a diagnostic.
 */
inline std::optional<msis21::Model> load(const char *path, msis21::Options options = {}) {
  auto model = msis21::Model::load_from_file(path, options);
  if (const auto status = model.initialization_status(); status != msis21::Status::Ok) {
    std::cerr << "Failed to load " << path << " (" << msis21::status_to_string(status) << ")\n";
    return std::nullopt;
  }
  return model;
}

} // namespace cli
