/**
 * @file status.hpp
 * @brief Status values shared by model loading, preparation and evaluation.
 * @author Watson
 */
#pragma once

#include <string_view>

namespace msis21 {

/** @brief Outcome of an atmospheric model operation. */
enum class Status {
  /** @brief All requested values were computed, subject to species availability. */
  Ok,
  /** @brief The model or profile handle has no usable state. */
  NotInitialized,
  /** @brief A driver, history or buffer size violates the interface contract. */
  InvalidInput,
  /** @brief The requested coefficient path does not exist. */
  ParmFileNotFound,
  /** @brief The coefficient matrix has an unexpected byte count or shape. */
  ParmFileFormatError,
  /** @brief A computed temperature, profile parameter or density is invalid. */
  NumericalError,
  /** @brief No species contributes mass at the requested geopotential height. */
  OutOfDomain,
  /** @brief The coefficient path could not be opened or read as a regular file. */
  ParmFileReadError,
  /** @brief Coefficient values fail finite or baseline temperature checks. */
  ParmFileInvalidData,
  /** @brief A legacy switch has an unsupported value. */
  InvalidOptions,
};

/**
 * @brief Return the diagnostic spelling of a status without allocation.
 * @param status Outcome of a library operation.
 * @return A static string view, or UnknownStatus for an unrecognized value.
 */
[[nodiscard]] constexpr std::string_view status_to_string(Status status) noexcept {
  switch (status) {
    case Status::Ok:
      return "Ok";
    case Status::NotInitialized:
      return "NotInitialized";
    case Status::InvalidInput:
      return "InvalidInput";
    case Status::ParmFileNotFound:
      return "ParmFileNotFound";
    case Status::ParmFileFormatError:
      return "ParmFileFormatError";
    case Status::NumericalError:
      return "NumericalError";
    case Status::OutOfDomain:
      return "OutOfDomain";
    case Status::ParmFileReadError:
      return "ParmFileReadError";
    case Status::ParmFileInvalidData:
      return "ParmFileInvalidData";
    case Status::InvalidOptions:
      return "InvalidOptions";
  }
  return "UnknownStatus";
}

}  // namespace msis21
