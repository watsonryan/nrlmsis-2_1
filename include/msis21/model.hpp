/**
 * @file model.hpp
 * @brief Checked model loading and single, batch and vertical profile evaluation.
 * @author Watson
 */
#pragma once

#include <concepts>
#include <expected>
#include <filesystem>
#include <memory>
#include <span>
#include <utility>

#include "msis21/error.hpp"
#include "msis21/input.hpp"
#include "msis21/options.hpp"
#include "msis21/output.hpp"

namespace msis21::detail {
struct Parameters;
struct ProfileData;
} // namespace msis21::detail

namespace msis21 {

/** @brief Legacy result with a status and CGS output. */
struct Result {
  /** @brief Outcome of the legacy call. */
  Status status{Status::Ok};
  /** @brief Valid atmospheric values only when status is Status::Ok. */
  Output out{};
};

/**
 * @brief Immutable vertical profile at fixed time, location and space weather.
 *
 * Copies share the prepared data. A profile can outlive its source Model and
 * supports concurrent reads at arbitrary heights.
 */
class Profile {
public:
  /**
   * @brief Evaluate the prepared atmosphere at a new height.
   * @param altitude_km Geodetic height from −1 through 2000 km.
   * @return An SI sample or a status. Status::OutOfDomain means that no
   * species contributes mass at the corresponding geopotential height.
   */
  [[nodiscard]] std::expected<Sample, Status> evaluate(double altitude_km) const noexcept;

private:
  /** @brief Only a model with validated coefficients can prepare profile data. */
  friend class Model;
  /**
   * @brief Adopt a successfully prepared vertical profile.
   * @param data Altitude-independent temperature and species parameters.
   */
  explicit Profile(std::shared_ptr<const detail::ProfileData> data) : data_(std::move(data)) {}
  /** @brief Shared parameters, empty after a move. */
  std::shared_ptr<const detail::ProfileData> data_;
};

/**
 * @brief NRLMSIS 2.1 model with immutable coefficients and switch masks.
 *
 * Load once and share copies across callers. Const operations can run
 * concurrently on distinct output buffers. Evaluation never retains caller
 * buffers. Loading and profile preparation can allocate.
 */
class Model {
public:
  /**
   * @brief Read and validate all coefficients and prepare the switch masks.
   * @param path Path to the original NRLMSIS 2.1 binary coefficient file.
   * @param options Legacy switches. The defaults enable the standard model.
   * @return A usable model or a LoadError containing the status and path.
   * @throws std::bad_alloc If storage for the model cannot be allocated.
   */
  [[nodiscard]] static std::expected<Model, LoadError> load(const std::filesystem::path &path,
                                                            Options options = {});

  /**
   * @brief Evaluate a typed point and report the result in SI units.
   *
   * The geomagnetic alternative overrides legacy switch 9. Constrained
   * deduction preserves the legacy overload for a bare braced initializer.
   * @tparam Q The Query type.
   * @param query Geodetic position, UT epoch and complete weather drivers.
   * @return A sample or the first validation, domain or numerical error.
   */
  template <std::same_as<Query> Q>
  [[nodiscard]] std::expected<Sample, Status> evaluate(const Q &query) const noexcept {
    return evaluate_query(query);
  }

  /**
   * @brief Evaluate typed points in input order, stopping at the first failure.
   *
   * Both spans may be empty. A size or initialization error leaves all
   * outputs untouched. For a failing row only earlier rows have been written.
   * @tparam Queries Range convertible to a span of constant Query objects.
   * @param in Non-overlapping input range.
   * @param[out] out Caller storage with exactly one slot for each query.
   * @return Success or a BatchError with an optional zero-based row index.
   */
  template <class Queries>
    requires std::convertible_to<const Queries &, std::span<const Query>>
  [[nodiscard]] std::expected<void, BatchError>
  evaluate_batch(const Queries &in, std::span<Sample> out) const noexcept {
    return evaluate_queries(in, out);
  }

  /**
   * @brief Prepare altitude-independent parameters for repeated vertical sampling.
   * @param query Fixed time, latitude, longitude and weather. Height is ignored.
   * @return An independently owned Profile or the preparation error.
   * @throws std::bad_alloc If storage for the prepared state cannot be allocated.
   */
  [[nodiscard]] std::expected<Profile, Status> prepare_profile(const Query &query) const;

  /**
   * @brief Load through the legacy interface and preserve any failure in the handle.
   * @param path Path to the NRLMSIS coefficient file.
   * @param options Switches controlling subsequent legacy evaluations.
   * @return A model whose initialization_status() reports the load result.
   */
  [[nodiscard]] static Model load_from_file(const std::filesystem::path &path,
                                            Options options = {});
  /**
   * @brief Check whether the handle can evaluate queries.
   * @return Status::Ok, the original load error or Status::NotInitialized
   * after a move.
   */
  [[nodiscard]] Status initialization_status() const noexcept;
  /**
   * @brief Evaluate a legacy point with the configured switch 9 setting.
   * @param input Legacy drivers, including Ap history when storm mode is active.
   * @return Status and, on success, the CGS result.
   */
  [[nodiscard]] Result evaluate(const Input &input) const noexcept;

  /** @brief Empty compatibility type. Use prepare_profile() to reuse calculations. */
  class Scratch {};
  /**
   * @brief Evaluate a legacy point, ignoring the obsolete workspace argument.
   * @param input Legacy point and weather drivers.
   * @return The same Result as the overload without Scratch.
   */
  [[nodiscard]] Result evaluate(const Input &input, Scratch &) const noexcept {
    return evaluate(input);
  }
  /**
   * @brief Evaluate a legacy batch, retaining only the successful prefix on failure.
   * @param in Legacy inputs in evaluation order.
   * @param[out] out Equally sized, disjoint CGS output buffer.
   * @return Status::Ok or the first failure. Use the typed overload for a row index.
   */
  Status evaluate_batch(std::span<const Input> in, std::span<Output> out) const noexcept;

private:
  /**
   * @brief Construct a handle from the result of coefficient loading.
   * @param status Outcome of the load attempt.
   * @param parameters Immutable coefficients, empty on failure.
   */
  Model(Status status, std::shared_ptr<const detail::Parameters> parameters)
      : init_status_(status), parameters_(std::move(parameters)) {}
  /**
   * @brief Translate typed drivers and dispatch a scalar kernel call.
   * @param query Point with daily or storm forcing.
   * @return A checked SI sample or the failure status.
   */
  [[nodiscard]] std::expected<Sample, Status> evaluate_query(const Query &query) const noexcept;
  /**
   * @brief Implement typed batch evaluation after conversion to spans.
   * @param in Input points in evaluation order.
   * @param[out] out Caller-owned storage for successful samples.
   * @return Success or the first batch failure.
   */
  [[nodiscard]] std::expected<void, BatchError>
  evaluate_queries(std::span<const Query> in, std::span<Sample> out) const noexcept;
  /** @brief Recorded load outcome, independent of moves of the shared state. */
  Status init_status_;
  /** @brief Coefficient snapshot shared by model copies. */
  std::shared_ptr<const detail::Parameters> parameters_;
};

} // namespace msis21
