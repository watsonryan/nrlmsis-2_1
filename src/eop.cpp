/**
 * @file eop.cpp
 * @brief Decode fixed-width IERS Bulletin A fields and interpolate adjacent UTC dates.
 * @author Watson
 */

#include "msis21/eop.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <string_view>

namespace msis21::eop {
/** @brief Internal field readers for the IERS finals2000A format. */
namespace {

/**
 * @brief Read one fixed-width field and trim its surrounding spaces.
 * @details The [USNO format](https://maia.usno.navy.mil/ser7/readme.finals2000A) uses
 * one-based columns.
 * Trailing blank columns may be omitted from the input line.
 * @param row Input record without the line ending.
 * @param first One-based starting column.
 * @param width Maximum number of characters in the field.
 * @return A view into the row, empty for a blank or absent field.
 */
std::string_view field(std::string_view row, std::size_t first, std::size_t width) {
  if (row.size() < first) {
    return {};
  }
  auto text = row.substr(first - 1, width);
  while (!text.empty() && text.front() == ' ') {
    text.remove_prefix(1);
  }
  while (!text.empty() && text.back() == ' ') {
    text.remove_suffix(1);
  }
  return text;
}

/**
 * @brief Parse a signed decimal field independently of the process locale.
 * @param text Trimmed numeric field.
 * @param places Required fractional digits. Zero specifies an integer field.
 * @return Numeric field value, or no value if empty or inconsistent with the requested format.
 */
std::optional<double> number(std::string_view text, std::size_t places) {
  const bool negative = text.starts_with('-');
  if (negative || text.starts_with('+')) {
    text.remove_prefix(1);
  }
  if (text.empty() || (places && (text.size() <= places || text[text.size() - places - 1] != '.'))) {
    return std::nullopt;
  }
  double value = 0.;
  double divisor = 1.;
  for (std::size_t i = 0; i < text.size(); ++i) {
    if (places && i == text.size() - places - 1) {
      continue;
    }
    if (text[i] < '0' || text[i] > '9') {
      return std::nullopt;
    }
    value = 10. * value + (text[i] - '0');
    if (i >= text.size() - places) {
      divisor *= 10.;
    }
  }
  return (negative ? -value : value) / divisor;
}

/**
 * @brief Check a Bulletin A quality flag.
 * @param flag Trimmed single-character field.
 * @return True for an IERS value (I) or a prediction (P).
 */
bool valid_flag(std::string_view flag) {
  return flag == "I" || flag == "P";
}

/**
 * @brief Resolve the two-digit year and verify the UTC date against its MJD.
 * @param row Daily record with date fields in columns 1 through 15.
 * @return Modified Julian date at UTC midnight, or no value for invalid or unsupported dates.
 */
std::optional<double> parse_date(std::string_view row) {
  const auto year = number(field(row, 1, 2), 0);
  const auto month = number(field(row, 3, 2), 0);
  const auto day = number(field(row, 5, 2), 0);
  const auto mjd = number(field(row, 8, 8), 2);
  if (!year || !month || !day || !mjd || *mjd < 41317. || row[6] != ' ') {
    return std::nullopt;
  }
  const int century = *mjd < 51544. ? 1900 : 2000;
  const time::UtcDateTime date{century + static_cast<int>(*year), static_cast<int>(*month),
                               static_cast<int>(*day)};
  if (time::jd_to_mjd(time::calendar_to_jd_utc(date)) != *mjd) {
    return std::nullopt;
  }
  return mjd;
}

/**
 * @brief Decode Bulletin A motion, time and optional pole corrections.
 * @param row Daily measurement or prediction line.
 * @param mjd Validated UTC modified Julian date for this row.
 * @return Sample in radians and seconds, or no value for invalid fields or inconsistent flags.
 */
std::optional<Record> parse_data(std::string_view row, double mjd) {
  const auto pm = field(row, 17, 1);
  const auto ut = field(row, 58, 1);
  const auto cip = field(row, 96, 1);
  const auto xp = number(field(row, 19, 9), 6);
  const auto yp = number(field(row, 38, 9), 6);
  const auto dut1 = number(field(row, 59, 10), 7);
  if (!valid_flag(pm) || !valid_flag(ut) || !xp || !yp || !dut1) {
    return std::nullopt;
  }

  Record result{};
  result.mjd_utc = mjd;
  result.xp_rad = *xp * constants::kArcsecToRad;
  result.yp_rad = *yp * constants::kArcsecToRad;
  result.dut1_s = *dut1;
  result.predicted = pm == "P" || ut == "P" || cip == "P";
  const auto lod_text = field(row, 80, 7);
  if (!lod_text.empty()) {
    const auto lod = number(lod_text, 4);
    if (!lod) {
      return std::nullopt;
    }
    result.lod_s = *lod * 1e-3;
    result.has_lod = true;
  }

  const auto dx_text = field(row, 98, 9);
  const auto dy_text = field(row, 117, 9);
  if (!cip.empty() || !dx_text.empty() || !dy_text.empty()) {
    const auto dx = number(dx_text, 3);
    const auto dy = number(dy_text, 3);
    if (!valid_flag(cip) || !dx || !dy) {
      return std::nullopt;
    }
    result.dX_rad = *dx * 1e-3 * constants::kArcsecToRad;
    result.dY_rad = *dy * 1e-3 * constants::kArcsecToRad;
    result.has_cip_offsets = true;
  }
  return result;
}

}  // namespace

std::expected<Series, LoadError> Series::load(const std::filesystem::path& path) {
  std::ifstream input(path);
  if (!input) {
    return std::unexpected(LoadError{Error::open_failed});
  }
  return parse(input);
}

std::expected<Series, LoadError> Series::parse(std::istream& input) {
  Series series;
  std::string row;
  std::size_t line = 0;
  while (std::getline(input, row)) {
    ++line;
    if (row.ends_with('\r')) {
      row.pop_back();
    }
    const auto first = row.find_first_not_of(" \t");
    if (first == std::string::npos || row[first] == '#') {
      continue;
    }
    const auto mjd = parse_date(row);
    if (!mjd) {
      return std::unexpected(LoadError{Error::invalid_date, line});
    }
    // Products often end in a run of dated rows with all measurement fields blank.
    if (row.find_first_not_of(' ', 15) == std::string::npos) {
      continue;
    }
    const auto record = parse_data(row, *mjd);
    if (!record) {
      return std::unexpected(LoadError{Error::invalid_fields, line});
    }
    if (!series.empty() && *mjd <= series.records_.back().mjd_utc) {
      const auto code = *mjd == series.records_.back().mjd_utc ? Error::duplicate_date : Error::out_of_order;
      return std::unexpected(LoadError{code, line});
    }
    series.records_.push_back(*record);
  }
  if (input.bad() || !input.eof()) {
    return std::unexpected(LoadError{Error::read_failed, line + 1});
  }
  if (series.empty()) {
    return std::unexpected(LoadError{Error::empty});
  }
  return series;
}

Series Series::load_iers_finals(const std::filesystem::path& path) {
  return load(path).value_or(Series{});
}

std::optional<Record> Series::sample_mjd_utc(double mjd) const noexcept {
  if (empty() || !std::isfinite(mjd) || mjd < records_.front().mjd_utc ||
      mjd > records_.back().mjd_utc) {
    return std::nullopt;
  }
  const auto it = std::ranges::lower_bound(records_, mjd, {}, &Record::mjd_utc);
  if (it->mjd_utc == mjd) {
    return *it;
  }
  const Record& next = *it;
  const Record& prev = *(it - 1);
  if (next.mjd_utc - prev.mjd_utc != 1.) {
    return std::nullopt;
  }
  const double fraction = mjd - prev.mjd_utc;
  // Keep DUT1 on the old UTC scale until the leap has actually occurred.
  // Midnight itself takes the exact next record above.
  const auto date = time::jd_utc_to_calendar(time::mjd_to_jd(prev.mjd_utc));
  const int leap = time::leap_seconds_on_date(date);
  Record result{};
  result.mjd_utc = mjd;
  result.xp_rad = std::lerp(prev.xp_rad, next.xp_rad, fraction);
  result.yp_rad = std::lerp(prev.yp_rad, next.yp_rad, fraction);
  result.dut1_s = std::lerp(prev.dut1_s, next.dut1_s - leap, fraction);
  result.predicted = prev.predicted || next.predicted;
  result.has_lod = prev.has_lod && next.has_lod;
  result.has_cip_offsets = prev.has_cip_offsets && next.has_cip_offsets;
  if (result.has_lod) {
    result.lod_s = std::lerp(prev.lod_s, next.lod_s, fraction);
  }
  if (result.has_cip_offsets) {
    result.dX_rad = std::lerp(prev.dX_rad, next.dX_rad, fraction);
    result.dY_rad = std::lerp(prev.dY_rad, next.dY_rad, fraction);
  }
  return result;
}

std::optional<coords::EarthOrientation> Series::at_mjd_utc(double mjd) const noexcept {
  return sample_mjd_utc(mjd).transform(&Record::orientation);
}

std::optional<coords::EarthOrientation> Series::at_jd_utc(double jd) const noexcept {
  return at_mjd_utc(time::jd_to_mjd(jd));
}

std::optional<coords::EarthOrientation> Series::at_utc(const time::UtcDateTime& utc) const noexcept {
  return at_jd_utc(time::calendar_to_jd_utc(utc));
}

}  // namespace msis21::eop
