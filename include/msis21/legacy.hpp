/**
 * @file legacy.hpp
 * @brief Caller-owned state and legacy CGS entry points.
 * @author Watson
 */
#pragma once

#include <filesystem>
#include <optional>

#include "msis21/model.hpp"

namespace msis21 {

/** @brief Compatibility state for msisinit(), msiscalc() and gtd8d(). */
struct LegacyState {
  /** @brief Most recent initialization attempt, empty before the first msisinit(). */
  std::optional<Model> model;
};

/**
 * @brief Replace the previous model, even when the new load fails.
 * @param[out] state State that receives the result of initialization.
 * @param parm_path Path to the NRLMSIS 2.1 coefficient file.
 * @param options Legacy switches for subsequent calls.
 * @return Status::Ok or the original load error.
 */
Status msisinit(LegacyState& state, const std::filesystem::path& parm_path, Options options = {});
/**
 * @brief Evaluate one point with the switches chosen at initialization.
 * @param state State prepared by msisinit().
 * @param input Legacy drivers with a YYDDD or day-of-year date.
 * @return CGS output on success, or a status including Status::NotInitialized.
 */
Result msiscalc(const LegacyState& state, const Input& input);
/**
 * @brief Forward a legacy GTD8D request to msiscalc().
 * @param state State prepared by msisinit().
 * @param input Legacy point and space-weather drivers.
 * @return The same status and CGS result as msiscalc().
 */
Result gtd8d(const LegacyState& state, const Input& input);

}  // namespace msis21
