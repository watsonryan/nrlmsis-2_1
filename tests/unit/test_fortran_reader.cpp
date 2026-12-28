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
#include <limits>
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
    std::vector<std::uint8_t> payload(5000);
    payload.front() = 1;
    payload.back() = 5;
    write_record(out, payload);
  }

  msis21::detail::FortranUnformattedReader reader(path);
  const auto rec = reader.read_record();

  ASSERT_EQ(rec.size(), 5000U);
  EXPECT_EQ(std::to_integer<unsigned>(rec.front()), 1U);
  EXPECT_EQ(std::to_integer<unsigned>(rec.back()), 5U);
}

/** @brief Opening a path with an embedded null must not select the prefix file. */
TEST_F(FortranUnformattedReader, RejectsEmbeddedNull) {
  ASSERT_TRUE(std::ofstream(path, std::ios::binary));
  auto invalid = path.native();
  invalid.push_back(0);
  invalid += std::filesystem::path(".other").native();
  EXPECT_THROW((void)msis21::detail::FortranUnformattedReader(invalid), std::runtime_error);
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

/** @brief Mismatched markers must not let a retry interpret payload bytes as a record. */
TEST_F(FortranUnformattedReader, StopsAfterBrokenFrame) {
  {
    std::ofstream out(path, std::ios::binary);
    ASSERT_TRUE(out);
    write_u32(out, 0);  // Corrupted leading length, should be 13.
    write_u32(out, 1);
    write_record(out, {42});  // The last nine payload bytes resemble another frame.
    write_u32(out, 13);
  }
  msis21::detail::FortranUnformattedReader reader(path);
  EXPECT_THROW((void)reader.read_record(), std::runtime_error);
  EXPECT_THROW((void)reader.read_record(), std::runtime_error);
}

/** @brief A short file with an impossible 64-bit marker is a framing error at every read. */
TEST_F(FortranUnformattedReader, RejectsImpossibleMarkerBeforeAllocating) {
  {
    std::ofstream out(path, std::ios::binary);
    ASSERT_TRUE(out);
    const auto length = std::numeric_limits<std::uint64_t>::max();
    out.write(reinterpret_cast<const char*>(&length), sizeof(length));
  }
  using Reader = msis21::detail::FortranUnformattedReader;
  Reader reader(path, Reader::MarkerSize::Bits64);
  EXPECT_THROW((void)reader.read_record(), std::runtime_error);
  EXPECT_THROW((void)reader.read_record(), std::runtime_error);
}

/** @brief An overflowing expected byte count must not match a one-element record. */
TEST_F(FortranUnformattedReader, RejectsOverflowingArraySize) {
  {
    std::ofstream out(path, std::ios::binary);
    ASSERT_TRUE(out);
    write_record(out, {1, 2, 3, 4});
    write_record(out, {42});
  }
  msis21::detail::FortranUnformattedReader reader(path);
  constexpr auto count = std::numeric_limits<std::size_t>::max() / sizeof(std::uint32_t) + 2;
  EXPECT_THROW((void)reader.read_array<std::uint32_t>(count), std::runtime_error);
  EXPECT_EQ(reader.read_scalar<std::uint8_t>(), 42U);
}

/** @brief An empty array has two length markers and leaves the next record readable. */
TEST_F(FortranUnformattedReader, ReadsEmptyArray) {
  {
    std::ofstream out(path, std::ios::binary);
    ASSERT_TRUE(out);
    write_u32(out, 0);
    write_u32(out, 0);
    write_record(out, {42});
  }
  msis21::detail::FortranUnformattedReader reader(path);
  EXPECT_TRUE(reader.read_array<std::uint32_t>(0).empty());
  EXPECT_EQ(reader.read_scalar<std::uint8_t>(), 42U);
  EXPECT_TRUE(reader.eof());
}

/** @brief Unknown wire-format selectors cannot silently choose 64-bit or big-endian decoding. */
TEST_F(FortranUnformattedReader, RejectsUnknownFormat) {
  using Reader = msis21::detail::FortranUnformattedReader;
  ASSERT_TRUE(std::ofstream(path, std::ios::binary));
  EXPECT_THROW((void)Reader(path, static_cast<Reader::MarkerSize>(2)), std::invalid_argument);
  EXPECT_THROW((void)Reader(path, Reader::MarkerSize::Bits32, static_cast<Reader::ByteOrder>(2)),
               std::invalid_argument);
}
