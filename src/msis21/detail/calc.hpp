/**
 * @file calc.hpp
 * @brief Prepare an NRLMSIS atmosphere and sample it at geodetic altitudes.
 * @note Modified 2026-12-25 to expose reusable altitude-independent profiles.
 * @author Watson
 */
#pragma once

#include <array>

#include "msis21/detail/dfn.hpp"
#include "msis21/options.hpp"
#include "msis21/status.hpp"
#include "msis21/types.hpp"

/** @brief Internal NRLMSIS kernels and coefficient storage shared by the public interfaces. */
namespace msis21::detail {

/** @brief Outcome of sampling a single height in the legacy output convention. */
struct CalcResult {
  /** @brief Success or the first input, domain or numerical error. */
  Status status{Status::NotInitialized};
  /** @brief Densities in legacy CGS units and temperature in kelvin, valid only on success. */
  Output out{};
};

/** @brief Select the geomagnetic response without changing other legacy switches. */
enum class ApMode {
  Legacy,  ///< Honor switch 9 from model initialization.
  Daily,   ///< Drive the response with the daily Ap average.
  Storm    ///< Use four three-hour indices and two eight-bin averages.
};

/**
 * @brief Self-contained atmospheric column at one location, epoch and weather state.
 * @details All profile coefficients are owned here, so sampling requires neither
 * the original model nor the input object.
 */
struct ProfileData {
  /** @brief Geodetic latitude in degrees for the altitude-to-geopotential conversion. */
  double latitude_deg{};
  /** @brief Temperature and hydrostatic integration coefficients shared by all species. */
  TnParm temperature;
  /** @brief Density profiles in NRL order, from molecular nitrogen to nitric oxide. */
  std::array<DnParm, 9> species;
};

/**
 * @brief Compute the altitude-independent part of MSISCALC once for a vertical sweep.
 * @param in Time, location and space weather. The altitude is ignored.
 * @param parameters Validated coefficients and precomputed switch masks.
 * @param mode Choice of legacy, daily or storm-time geomagnetic response.
 * @param[out] out Complete column on success. Discard any partial data on failure.
 * @return Status::Ok on success, or a driver, mask, coefficient or numerical error.
 */
[[nodiscard]] Status prepare_profile(const Input& in, const Parameters& parameters,
                                    ApMode mode, ProfileData& out) noexcept;

/**
 * @brief Sample one altitude using a previously prepared column.
 * @param profile Successful result of prepare_profile().
 * @param altitude_km Geodetic altitude in kilometres, from −1 through 2000.
 * @return Legacy output or an error. If all mass contributors are missing, the status is
 *   OutOfDomain.
 */
[[nodiscard]] CalcResult evaluate_profile(const ProfileData& profile, double altitude_km) noexcept;

/**
 * @brief Build and sample a column using the masks computed when the model was loaded.
 * @param in Complete request including geodetic altitude.
 * @param parameters Coefficients shared by all queries on this model.
 * @param mode Mask to use for geomagnetic forcing.
 * @return Computed sample or the first preparation or evaluation error.
 */
[[nodiscard]] CalcResult evaluate_prepared(const Input& in, const Parameters& parameters,
                                           ApMode mode = ApMode::Legacy) noexcept;

/**
 * @brief Expand a per-call legacy switch set and evaluate one atmospheric state.
 * @param in Legacy drivers and target altitude.
 * @param options Switches to apply for this call, overriding the stored masks.
 * @param parameters Loaded NRLMSIS coefficient table.
 * @return Legacy output or a status describing the failed calculation.
 */
[[nodiscard]] CalcResult evaluate_msiscalc(const Input& in,
                                           const Options& options,
                                           const Parameters& parameters) noexcept;

}  // namespace msis21::detail
