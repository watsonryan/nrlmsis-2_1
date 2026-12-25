/**
 * @file test_paths.hpp
 * @brief Resolve paths to the input and reference fixtures in the source tree.
 * @author Watson
 */
#pragma once

#include <filesystem>
#include <string>

#ifndef MSIS21_SOURCE_DIR
/** @brief Use the working directory when no test root was supplied by CMake. */
#define MSIS21_SOURCE_DIR "."
#endif

/**
 * @brief Locate the source tree from the test executable.
 * @return Root used to resolve the checked-in fixtures.
 */
inline std::filesystem::path msis21_source_dir() {
  return std::filesystem::path{MSIS21_SOURCE_DIR};
}

/**
 * @brief Resolve a test fixture relative to the data directory.
 * @param name Filename within the data directory.
 * @return Path to pass to the model or reference reader.
 */
inline std::filesystem::path msis21_data_path(const std::string& name) {
  return msis21_source_dir() / "data" / name;
}
