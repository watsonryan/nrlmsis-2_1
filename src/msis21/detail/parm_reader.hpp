/**
 * @file parm_reader.hpp
 * @brief Coefficient storage and switch masks for a loaded NRLMSIS model.
 * @note Modified 2026-12-25 to retain validated, precomputed switch masks.
 * @author Watson
 */
#pragma once

#include <array>
#include <cstddef>
#include <filesystem>
#include <vector>

#include "msis21/detail/constants.hpp"
#include "msis21/options.hpp"
#include "msis21/status.hpp"

namespace msis21::detail {

/** @brief One enable flag per linear or nonlinear term in a parameter column. */
using BasisMask = std::array<bool, kMaxBasisFunctions>;

/** @brief Precomputed masks that let a single model serve either Ap representation. */
struct PreparedSwitches {
  /** @brief Terms selected by the original 25 switches. */
  BasisMask legacy{};
  /** @brief Same options with switch 9 set to +1. */
  BasisMask daily{};
  /** @brief Same options with switch 9 set to −1. */
  BasisMask storm{};
};

/** @brief Validated model data shared read-only across scalar and batch evaluations. */
struct Parameters {
  /** @brief Basis coefficients per parameter column. */
  std::size_t rows{};
  /** @brief Total columns across the temperature and density blocks. */
  std::size_t cols{};
  /** @brief Column-major fit coefficients indexed by row + column × rows. */
  std::vector<double> beta;
  /** @brief Expanded masks prepared before publication of this parameter set. */
  PreparedSwitches switches;
};

/**
 * @brief Validate legacy switch values and expand the daily and storm alternatives.
 * @param options Group switches, with −1 permitted only for the geomagnetic mode.
 * @param[out] out Three expanded masks, unchanged if validation fails.
 * @return Status::Ok or Status::InvalidOptions.
 */
[[nodiscard]] Status prepare_switches(const Options& options, PreparedSwitches& out) noexcept;

/**
 * @brief Load a raw 512 by 131 table of little-endian IEEE binary64 values.
 * @param parm_path Path to msis21.parm.
 * @param[out] out Destination replaced only after every validation step succeeds.
 * @param options Switch groups used to construct the model masks.
 * @return Status::Ok or a specific options, file access, dimension or coefficient error.
 */
[[nodiscard]] Status load_parameters(const std::filesystem::path& parm_path, Parameters& out,
                                     const Options& options = {});

}  // namespace msis21::detail
