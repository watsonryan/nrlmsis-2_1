/**
 * @file model.cpp
 * @brief Adapt typed and legacy requests to the shared NRLMSIS calculation.
 * @note Modified 2026-12-25 to add checked C++23 entry points and SI views
 *       over the translated NRLMSIS kernels.
 * @author Watson
 */
#include "msis21/model.hpp"

#include "msis21/detail/calc.hpp"
#include "msis21/detail/parm_reader.hpp"

namespace msis21 {
/** @brief Conversion from typed queries to the legacy inputs shared by both APIs. */
namespace {

/** @brief Validated date and Ap selection before the kernel validates the other drivers. */
struct Request {
  /** @brief Internal request in legacy field order. */
  Input input;
  /** @brief Switch mask selected by the typed geomagnetic alternative. */
  detail::ApMode mode;
};

/**
 * @brief Project a typed query onto the compatibility fields in NRL order.
 * @param q Typed input with an unprefixed day of year.
 * @return A request with an explicit Ap mode or Status::InvalidInput for a bad date.
 */
std::expected<Request, Status> translate(const Query &q) noexcept {
  // Do not let a YYDDD value accidentally pass as a typed day of year.
  if (q.day_of_year < 1 || q.day_of_year > 366)
    return std::unexpected(Status::InvalidInput);

  Input in{.iyd = q.day_of_year,
           .sec = q.ut_seconds,
           .alt_km = q.altitude_km,
           .glat_deg = q.latitude_deg,
           .glon_deg = q.longitude_deg,
           .f107a = q.f107_average,
           .f107 = q.f107_previous_day};
  if (const auto *daily = std::get_if<DailyAp>(&q.geomagnetic)) {
    in.ap = daily->value;
    return Request{in, detail::ApMode::Daily};
  }
  const auto &h = std::get<ApHistory>(q.geomagnetic);
  in.ap = h.daily;
  in.ap_history = {h.daily,
                   h.current,
                   h.three_hours_ago,
                   h.six_hours_ago,
                   h.nine_hours_ago,
                   h.average_12_to_33_hours,
                   h.average_36_to_57_hours};
  in.has_ap_history = true;
  return Request{in, detail::ApMode::Storm};
}

} // namespace

std::expected<Model, LoadError> Model::load(const std::filesystem::path &path, Options options) {
  auto parameters = std::make_shared<detail::Parameters>();
  const auto status = detail::load_parameters(path, *parameters, options);
  if (status != Status::Ok)
    return std::unexpected(LoadError{status, path});
  return Model(Status::Ok, std::move(parameters));
}

Model Model::load_from_file(const std::filesystem::path &path, Options options) {
  auto result = load(path, options);
  if (!result)
    return Model(result.error().status, nullptr);
  return std::move(*result);
}

Status Model::initialization_status() const noexcept {
  if (init_status_ == Status::Ok && !parameters_)
    return Status::NotInitialized;
  return init_status_;
}

Result Model::evaluate(const Input &input) const noexcept {
  if (const auto status = initialization_status(); status != Status::Ok)
    return {status};
  const auto calc = detail::evaluate_prepared(input, *parameters_);
  return {calc.status, calc.out};
}

std::expected<Sample, Status> Model::evaluate_query(const Query &query) const noexcept {
  if (const auto status = initialization_status(); status != Status::Ok)
    return std::unexpected(status);
  const auto request = translate(query);
  if (!request)
    return std::unexpected(request.error());
  const auto result = detail::evaluate_prepared(request->input, *parameters_, request->mode);
  if (result.status != Status::Ok)
    return std::unexpected(result.status);
  return Sample(result.out);
}

std::expected<Profile, Status> Model::prepare_profile(const Query &query) const {
  if (const auto status = initialization_status(); status != Status::Ok)
    return std::unexpected(status);
  const auto request = translate(query);
  if (!request)
    return std::unexpected(request.error());
  auto data = std::make_shared<detail::ProfileData>();
  const auto status = detail::prepare_profile(request->input, *parameters_, request->mode, *data);
  if (status != Status::Ok)
    return std::unexpected(status);
  return Profile(std::move(data));
}

std::expected<Sample, Status> Profile::evaluate(double altitude_km) const noexcept {
  if (!data_)
    return std::unexpected(Status::NotInitialized);
  const auto result = detail::evaluate_profile(*data_, altitude_km);
  if (result.status != Status::Ok)
    return std::unexpected(result.status);
  return Sample(result.out);
}

std::expected<void, BatchError> Model::evaluate_queries(std::span<const Query> in,
                                                        std::span<Sample> out) const noexcept {
  if (const auto status = initialization_status(); status != Status::Ok)
    return std::unexpected(BatchError{status, std::nullopt});
  if (in.size() != out.size())
    return std::unexpected(BatchError{Status::InvalidInput, std::nullopt});
  for (std::size_t i = 0; i < in.size(); ++i) {
    const auto sample = evaluate_query(in[i]);
    if (!sample)
      return std::unexpected(BatchError{sample.error(), i});
    out[i] = *sample;
  }
  return {};
}

Status Model::evaluate_batch(std::span<const Input> in, std::span<Output> out) const noexcept {
  if (const auto status = initialization_status(); status != Status::Ok)
    return status;
  if (in.size() != out.size())
    return Status::InvalidInput;
  for (std::size_t i = 0; i < in.size(); ++i) {
    const auto result = evaluate(in[i]);
    if (result.status != Status::Ok)
      return result.status;
    out[i] = result.out;
  }
  return Status::Ok;
}

} // namespace msis21
