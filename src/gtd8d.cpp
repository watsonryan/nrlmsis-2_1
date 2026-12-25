/**
 * @file gtd8d.cpp
 * @brief Implement caller-owned legacy state using the checked model loader.
 * @note Modified 2026-12-25 to return the load status directly without a dummy evaluation.
 * @author Watson
 */

#include "msis21/legacy.hpp"

#include <utility>

namespace msis21 {

Status msisinit(LegacyState& state, const std::filesystem::path& parm_path, Options options) {
  state.model = Model::load_from_file(parm_path, std::move(options));
  return state.model->initialization_status();
}

Result msiscalc(const LegacyState& state, const Input& input) {
  if (!state.model.has_value()) {
    return Result{.status = Status::NotInitialized};
  }
  return state.model->evaluate(input);
}

Result gtd8d(const LegacyState& state, const Input& input) { return msiscalc(state, input); }

}  // namespace msis21
