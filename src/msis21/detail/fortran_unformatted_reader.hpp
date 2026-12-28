/**
 * @file fortran_unformatted_reader.hpp
 * @brief Read scalar and array payloads from Fortran sequential records.
 * @author Watson
 */
#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <cstring>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace msis21::detail {

/**
 * @brief Read length-delimited sequential records. The raw msis21.parm table uses
 *   load_parameters() instead.
 *
 * Framing failures leave the stream failed. Reopen the file to start over.
 * A typed size mismatch consumes a complete frame and permits the next read.
 */
class FortranUnformattedReader {
 public:
  /** @brief Width of each length marker framing a record. */
  enum class MarkerSize : std::uint8_t {
    Bits32,  ///< Four bytes per marker.
    Bits64   ///< Eight bytes per marker.
  };
  /** @brief File byte order for both markers and scalar payload elements. */
  enum class ByteOrder : std::uint8_t {
    LittleEndian,  ///< Least significant byte first.
    BigEndian      ///< Most significant byte first.
  };

  /**
   * @brief Open a binary stream and determine whether numeric values require byte reversal.
   * @param path File containing Fortran sequential records.
   * @param marker_size Width of both length markers around each payload.
   * @param byte_order Byte order used when writing the file.
   * @throws std::invalid_argument For an unknown marker width or byte order.
   * @throws std::runtime_error If the path contains an embedded null or cannot be opened.
   */
  explicit FortranUnformattedReader(std::filesystem::path path,
                                    MarkerSize marker_size = MarkerSize::Bits32,
                                    ByteOrder byte_order = ByteOrder::LittleEndian);

  /**
   * @brief Read one payload and verify that both byte counts agree.
   * @return Payload bytes in file order, excluding both markers.
   * @throws std::runtime_error If a marker or payload is incomplete or the byte counts differ.
   */
  [[nodiscard]] std::vector<std::byte> read_record();

  /**
   * @brief Peek at the stream without consuming the next record.
   * @return True if the stream has no byte available to read.
   */
  [[nodiscard]] bool eof();

  /**
   * @brief Decode a record containing exactly one scalar.
   * @tparam T Trivially copyable scalar. Byte reversal is supported for four- and eight-byte
   *   values.
   * @return The decoded scalar, with byte order adjusted for supported widths.
   * @throws std::runtime_error If the record is malformed or its size differs from sizeof(T).
   */
  template <class T>
  [[nodiscard]] T read_scalar() {
    static_assert(std::is_trivially_copyable_v<T>);
    const auto record = read_record();
    if (record.size() != sizeof(T)) {
      throw std::runtime_error("record size mismatch");
    }
    T value{};
    std::memcpy(&value, record.data(), sizeof(T));
    if constexpr (sizeof(T) == 4 || sizeof(T) == 8) {
      if (needs_swap_) {
        byteswap_inplace(reinterpret_cast<std::byte*>(&value), sizeof(T));
      }
    }
    return value;
  }

  /**
   * @brief Decode a record containing a contiguous sequence of equal-width values.
   * @tparam T Trivially copyable scalar. Byte reversal is supported for four- and eight-byte
   *   values.
   * @param count Expected number of elements in the record.
   * @return Elements in file sequence, with byte order adjusted for supported widths.
   * @throws std::runtime_error If the record is malformed or its size differs from count ×
   *   sizeof(T).
   */
  template <class T>
  [[nodiscard]] std::vector<T> read_array(std::size_t count) {
    static_assert(std::is_trivially_copyable_v<T>);
    const auto record = read_record();
    if (record.size() % sizeof(T) != 0 || record.size() / sizeof(T) != count) {
      throw std::runtime_error("record size mismatch");
    }
    if (record.empty()) {
      return {};
    }
    std::vector<T> values(count);
    std::memcpy(values.data(), record.data(), record.size());
    if constexpr (sizeof(T) == 4 || sizeof(T) == 8) {
      if (needs_swap_) {
        for (auto& value : values) {
          byteswap_inplace(reinterpret_cast<std::byte*>(&value), sizeof(T));
        }
      }
    }
    return values;
  }

 private:
  /**
   * @brief Check the native order used to decode markers and scalar payloads.
   * @return True if the host stores the least significant byte first.
   */
  static bool host_is_little_endian();

  /**
   * @brief Reverse the bytes of one marker or scalar.
   * @param[in,out] data First byte of the writable value.
   * @param size Number of bytes in this value.
   */
  static void byteswap_inplace(std::byte* data, std::size_t size);

  /**
   * @brief Read a record byte count at the configured width and convert it to host byte order.
   * @return Payload length in bytes.
   * @throws std::runtime_error If the stream ends before the marker is complete.
   */
  std::uint64_t read_marker();

  /** @brief Input positioned at the next marker between successful reads. */
  std::ifstream stream_;
  /** @brief Width used for all record lengths in this file. */
  MarkerSize marker_size_;
  /** @brief True if native and file byte orders differ. */
  bool needs_swap_;
};

}  // namespace msis21::detail
