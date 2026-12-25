/**
 * @file eop.hpp
 * @brief Read and interpolate Earth orientation parameters from IERS finals2000A.
 * @author Watson
 */
#pragma once

#include <cstddef>
#include <expected>
#include <filesystem>
#include <iosfwd>
#include <optional>
#include <vector>

#include "msis21/coordinates.hpp"
#include "msis21/time_transforms.hpp"

/** @brief Bulletin A measurements, predictions and daily interpolation. */
namespace msis21::eop {

/** @brief Reason a finals2000A series could not be loaded. */
enum class Error {
  open_failed,     ///< The input file could not be opened.
  read_failed,     ///< Reading stopped before a normal end of input.
  empty,           ///< The input contained no usable measurements or predictions.
  invalid_date,    ///< The calendar date or MJD is invalid, unsupported or inconsistent.
  invalid_fields,  ///< A required field is missing or a measurement or flag is malformed.
  duplicate_date,  ///< The date repeats that of the preceding measurement.
  out_of_order     ///< The measurement is older than the previous one.
};

/** @brief Failure category and input location for a series load. */
struct LoadError {
  Error code;          ///< Reported failure category.
  std::size_t line{};  ///< One-based line number, or zero for a file-wide error.
};

/** @brief One daily observation, prediction or interpolated Earth orientation sample. */
struct Record {
  double mjd_utc{};        ///< Modified Julian date in UTC, including the fractional day.
  double xp_rad{};         ///< Polar motion x coordinate in radians.
  double yp_rad{};         ///< Polar motion y coordinate in radians.
  double dut1_s{};         ///< UT1 minus UTC in seconds.
  double lod_s{};          ///< Excess length of day over 86,400 SI seconds, in seconds.
  double dX_rad{};         ///< Correction to the celestial intermediate pole X coordinate in radians.
  double dY_rad{};         ///< Correction to the celestial intermediate pole Y coordinate in radians.
  bool predicted{};        ///< True when any contributing Bulletin A group is predicted.
  bool has_lod{};          ///< True when the length-of-day correction is available.
  bool has_cip_offsets{};  ///< True when both celestial pole corrections are available.

  /**
   * @brief Convert the sample to the inputs for a frame transformation.
   * @return Earth orientation with zero substituted for unavailable optional corrections.
   */
  [[nodiscard]] coords::EarthOrientation orientation() const noexcept {
    return {xp_rad, yp_rad, dut1_s, has_lod ? lod_s : 0., has_cip_offsets ? dX_rad : 0.,
            has_cip_offsets ? dY_rad : 0.};
  }
};

/** @brief Time-ordered Bulletin A records with leap-aware linear interpolation. */
class Series {
 public:
  /**
   * @brief Read the Bulletin A fields of a fixed-width finals2000A file.
   * @param path Path to the daily finals2000A product.
   * @return Nonempty series or the first file or record error.
   */
  [[nodiscard]] static std::expected<Series, LoadError> load(const std::filesystem::path& path);

  /**
   * @brief Parse consecutive lines from a finals2000A stream.
   * @details Dates must match their MJD and increase across measurements. Blank lines,
   * comments beginning with # and date-only placeholders are ignored. Optional fields
   * retain their availability flags. Bulletin B and uncertainty columns are ignored.
   * @param input Readable stream positioned at the first line to process.
   * @return Nonempty series or the first error with its input location.
   */
  [[nodiscard]] static std::expected<Series, LoadError> parse(std::istream& input);

  /**
   * @brief Load a file using the compatibility interface.
   * @param path Path to a fixed-width finals2000A product.
   * @return The series, empty on any load error. Use load() for error details.
   */
  [[nodiscard]] static Series load_iers_finals(const std::filesystem::path& path);

  /**
   * @brief Check whether any records are available.
   * @return True if the series contains no records.
   */
  [[nodiscard]] bool empty() const noexcept { return records_.empty(); }

  /**
   * @brief Count the daily records.
   * @return Number of stored epochs, excluding date-only placeholders.
   */
  [[nodiscard]] std::size_t size() const noexcept { return records_.size(); }

  /**
   * @brief Inspect the original daily records.
   * @return Read-only view of the vector owned by the series.
   */
  [[nodiscard]] const std::vector<Record>& records() const noexcept { return records_; }

  /**
   * @brief Look up Earth orientation while retaining quality and availability flags.
   * @details Only adjacent daily records are interpolated. The UT1 minus UTC step takes
   * effect at midnight after a leap second. An optional field requires both endpoints.
   * @param mjd_utc UTC modified Julian date using the actual length of each day.
   * @return Exact or interpolated sample, or no value outside coverage, in a gap or at
   * a nonfinite date.
   */
  [[nodiscard]] std::optional<Record> sample_mjd_utc(double mjd_utc) const noexcept;

  /**
   * @brief Look up transform inputs with unavailable optional corrections set to zero.
   * @param mjd_utc UTC modified Julian date.
   * @return Earth orientation or no value for an invalid date, a gap or an epoch outside coverage.
   */
  [[nodiscard]] std::optional<coords::EarthOrientation> at_mjd_utc(double mjd_utc) const noexcept;

  /**
   * @brief Look up transform inputs with unavailable optional corrections set to zero.
   * @param jd_utc UTC quasi-Julian date.
   * @return Earth orientation or no value for an invalid date, a gap or an epoch outside coverage.
   */
  [[nodiscard]] std::optional<coords::EarthOrientation> at_jd_utc(double jd_utc) const noexcept;

  /**
   * @brief Look up transform inputs with unavailable optional corrections set to zero.
   * @param utc Gregorian UTC timestamp, including any leap second.
   * @return Earth orientation or no value for an invalid date, a gap or an epoch outside coverage.
   */
  [[nodiscard]] std::optional<coords::EarthOrientation> at_utc(const time::UtcDateTime& utc) const noexcept;

 private:
  std::vector<Record> records_{};  ///< Daily samples in strictly increasing UTC date order.
};

}  // namespace msis21::eop
