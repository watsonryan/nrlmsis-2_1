/**
 * @file error.hpp
 * @brief Error context for coefficient loading and batch evaluation.
 * @author Watson
 */
#pragma once

#include "msis21/status.hpp"
#include <cstddef>
#include <filesystem>
#include <optional>

namespace msis21 {

/** @brief Identify the failed load and the file requested by the caller. */
struct LoadError {
  Status status{Status::NotInitialized};  ///< Failure reported by the coefficient loader.
  /** @brief Path passed to Model::load(), preserved even for a missing file. */
  std::filesystem::path path;
};

/** @brief Identify the first failed row or a failure before batch processing. */
struct BatchError {
  Status status{Status::NotInitialized};  ///< Model, size or per-row error.
  /** @brief Zero-based failed row. No index means no output was written. */
  std::optional<std::size_t> index;
};

} // namespace msis21
