/**
 * @file options.hpp
 * @brief Legacy switch values used to prepare a model.
 * @author Watson
 */
#pragma once

#include <array>

namespace msis21 {

/** @brief Legacy NRLMSIS switch configuration. */
struct Switches {
  /**
   * @brief NRL switches in Fortran order. All default to 1.
   *
   * Each value may be 0, 1 or 2. Only index 8 (switch 9) accepts −1, which
   * requests storm history for legacy calls. The typed API selects this mode
   * from Query::geomagnetic. The translated mask uses only switches 1–14.
   */
  std::array<int, 25> legacy = [] {
    std::array<int, 25> values{};
    values.fill(1);
    return values;
  }();
};

/** @brief Options applied once when loading coefficients. */
struct Options {
  /** @brief Settings used to construct the immutable calculation masks. */
  Switches switches{};
};

}  // namespace msis21
