/**
 * @file test_parm_reader.cpp
 * @brief Tests for parameter file loading.
 * @author Watson
 */

#include "msis21/detail/constants.hpp"
#include "msis21/detail/parm_reader.hpp"
#include "test_paths.hpp"

#include <filesystem>
#include <fstream>
#include <limits>
#include <random>
#include <string>

#include <gtest/gtest.h>

/** @brief Check the reference matrix dimensions and stored coefficient count. */
TEST(ParmReader, LoadsReferenceParmFile) {
  msis21::detail::Parameters params;
  const auto status = msis21::detail::load_parameters(msis21_data_path("msis21.parm"), params);
  ASSERT_EQ(status, msis21::Status::Ok);
  EXPECT_EQ(params.rows, msis21::detail::kMaxBasisFunctions);
  EXPECT_EQ(params.cols, msis21::detail::kParmColumnCount);
  EXPECT_EQ(params.beta.size(), params.rows * params.cols);
}

/** @brief Reject unsupported values and a storm selector outside switch 9. */
TEST(ParmReader, RejectsInvalidSwitchSettings) {
  msis21::detail::Parameters params;
  msis21::Options options;
  const auto path = msis21_data_path("msis21.parm");
  options.switches.legacy[8] = 3;
  EXPECT_EQ(msis21::detail::load_parameters(path, params, options), msis21::Status::InvalidOptions);
  options.switches.legacy[8] = -1;
  options.switches.legacy[0] = -1;
  EXPECT_EQ(msis21::detail::load_parameters(path, params, options), msis21::Status::InvalidOptions);
}

/** @brief Do not publish a different file when the OS would truncate the requested name. */
TEST(ParmReader, RejectsEmbeddedNullAndAllowsRetry) {
  using msis21::Status;
  using msis21::detail::load_parameters;
  msis21::detail::Parameters params;
  const auto path = msis21_data_path("msis21.parm");
  auto invalid = path.native();
  invalid.push_back(0);
  invalid += std::filesystem::path(".other").native();
  EXPECT_EQ(load_parameters(invalid, params), Status::ParmFileReadError);
  EXPECT_TRUE(params.beta.empty());
  EXPECT_EQ(load_parameters(path, params), Status::Ok);
}

/** @brief Keep a valid coefficient set intact when a replacement fails validation. */
TEST(ParmReader, RejectsBadFilesWithoutPublishingPartialData) {
  namespace fs = std::filesystem;
  using msis21::Status;
  using msis21::detail::load_parameters;

  // Give concurrent test processes distinct scratch directories.
  const auto dir = fs::temp_directory_path() / ("msis21-parm-" + std::to_string(std::random_device{}()));
  ASSERT_TRUE(fs::create_directory(dir));
  const auto path = dir / "test.parm";
  struct Cleanup {
    fs::path path;
    ~Cleanup() {
      std::error_code ignored;
      fs::remove(path, ignored);
      fs::remove(path.parent_path(), ignored);
    }
  } cleanup{path};

  msis21::detail::Parameters params;
  ASSERT_EQ(load_parameters(msis21_data_path("msis21.parm"), params), Status::Ok);
  const auto original = params.beta;
  EXPECT_EQ(load_parameters(path, params), Status::ParmFileNotFound);
  EXPECT_EQ(load_parameters(dir, params), Status::ParmFileReadError);
  ASSERT_TRUE(std::ofstream(path, std::ios::binary));
  const auto bytes = original.size() * sizeof(double);
  for (auto size : {std::size_t{0}, bytes - 1, bytes - sizeof(double), bytes + sizeof(double)}) {
    fs::resize_file(path, size);
    EXPECT_EQ(load_parameters(path, params), Status::ParmFileFormatError);
  }
  fs::resize_file(path, bytes);  // Correct dimensions but all zero.
  EXPECT_EQ(load_parameters(path, params), Status::ParmFileInvalidData);

  auto invalid = original;
  for (double value : {std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::infinity()}) {
    invalid.back() = value;
    {
      std::ofstream file(path, std::ios::binary);
      ASSERT_TRUE(file.write(reinterpret_cast<const char*>(invalid.data()),
                             static_cast<std::streamsize>(bytes)));
    }
    EXPECT_EQ(load_parameters(path, params), Status::ParmFileInvalidData);
  }
  EXPECT_EQ(params.beta, original);
}
