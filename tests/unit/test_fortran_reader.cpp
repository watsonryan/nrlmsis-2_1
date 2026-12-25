/**
 * @file test_fortran_reader.cpp
 * @brief Exercise binary Fortran record markers and typed array reads.
 * @author Watson
 */

#include "msis21/detail/fortran_unformatted_reader.hpp"

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

/** @brief Binary record fixtures with explicit Fortran length markers. */
namespace {

/**
 * @brief Write a native 32-bit record marker.
 * @param[in,out] stream Open binary fixture stream.
 * @param value Payload size in bytes.
 */
void write_u32(std::ofstream& stream, std::uint32_t value) {
  stream.write(reinterpret_cast<const char*>(&value), sizeof(value));
}

/**
 * @brief Write a test payload bracketed by matching length markers.
 * @param[in,out] stream Binary fixture stream.
 * @param payload Bytes of a single unformatted record.
 */
void write_record(std::ofstream& stream, const std::vector<std::uint8_t>& payload) {
  const auto n = static_cast<std::uint32_t>(payload.size());
  write_u32(stream, n);
  stream.write(reinterpret_cast<const char*>(payload.data()), static_cast<std::streamsize>(payload.size()));
  write_u32(stream, n);
}

/** @brief Keep each record test in a separate temporary directory. */
class FortranUnformattedReader : public ::testing::Test {
 protected:
  /** @brief Allocate the fixture path before opening any streams. */
  void SetUp() override {
    const auto dir = std::filesystem::temp_directory_path() /
                     ("msis21-fortran-" + std::to_string(std::random_device{}()));
    ASSERT_TRUE(std::filesystem::create_directory(dir));
    path = dir / "record.bin";
  }
  /** @brief Remove the record and its private directory after streams close. */
  void TearDown() override {
    if (path.empty()) return;
    std::error_code ignored;
    std::filesystem::remove(path, ignored);
    std::filesystem::remove(path.parent_path(), ignored);
  }
  /** @brief Binary fixture path for this test instance. */
  std::filesystem::path path;
};

}  // namespace

/** @brief Recover the exact first and last bytes between matching markers. */
TEST_F(FortranUnformattedReader, ReadsBackSingleRecord) {
  {
    std::ofstream out(path, std::ios::binary);
    ASSERT_TRUE(static_cast<bool>(out));
    write_record(out, {1, 2, 3, 4, 5});
  }

  msis21::detail::FortranUnformattedReader reader(path);
  const auto rec = reader.read_record();

  ASSERT_EQ(rec.size(), 5U);
  EXPECT_EQ(std::to_integer<unsigned>(rec[0]), 1U);
  EXPECT_EQ(std::to_integer<unsigned>(rec[4]), 5U);
}

/** @brief Decode a record holding four native 32-bit integers. */
TEST_F(FortranUnformattedReader, ReadsArrayRecord) {
  {
    std::ofstream out(path, std::ios::binary);
    ASSERT_TRUE(static_cast<bool>(out));
    std::vector<std::uint8_t> payload(4 * sizeof(std::uint32_t));
    const std::uint32_t values[4] = {10U, 20U, 30U, 40U};
    std::memcpy(payload.data(), values, payload.size());
    write_record(out, payload);
  }

  msis21::detail::FortranUnformattedReader reader(path);
  const auto values = reader.read_array<std::uint32_t>(4);
  ASSERT_EQ(values.size(), 4U);
  EXPECT_EQ(values[0], 10U);
  EXPECT_EQ(values[3], 40U);
}
