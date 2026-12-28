/**
 * @file test_public_api.cpp
 * @brief Verify typed SI, compatibility, batch and concurrent profile contracts.
 * @author Watson
 */
#include "msis21/msis21.hpp"
#include "test_paths.hpp"
#include <array>
#include <cmath>
#include <future>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <utility>

/** @brief Shared controls and contract checks for typed and legacy callers. */
namespace {
using namespace msis21;
/** @brief Reference matrix shared by public API tests. */
const auto coefficients = msis21_data_path("msis21.parm");
/** @brief Quiet equatorial control at 400 km on day 178. */
constexpr Query daily{178, 64800, 400, 0, 0, 150, 150, DailyAp{4}};
/** @brief Asymmetric storm sequence that exposes shifted history slots. */
constexpr ApHistory storm{20, 100, 40, 20, 10, 8, 4};
/** @brief Ordering used to compare legacy CGS fields with SI values. */
constexpr std::array species{
    Species::Helium,          Species::AtomicOxygen,    Species::MolecularNitrogen,
    Species::MolecularOxygen, Species::Argon,           Species::Hydrogen,
    Species::AtomicNitrogen,  Species::AnomalousOxygen, Species::NitricOxide};

/**
 * @brief Compare two successful samples exactly, including missing species.
 * @param a First SI sample.
 * @param b Sample evaluated through a second API path.
 * @return True if all eleven fields and their availability agree.
 */
bool identical(const Sample &a, const Sample &b) {
  if (a.temperature_k() != b.temperature_k() || a.mass_density_kg_m3() != b.mass_density_kg_m3())
    return false;
  for (auto s : species)
    if (a.number_density_m3(s) != b.number_density_m3(s))
      return false;
  return true;
}

/** @brief Distinguish missing drivers from an explicitly quiet daily Ap. */
TEST(PublicApi, OmittedDriversDoNotDefaultToZero) {
  auto model = Model::load(coefficients);
  ASSERT_TRUE(model);
  EXPECT_EQ(model->evaluate_batch({}, {}), Status::Ok);
  EXPECT_EQ(model->evaluate(Query{.day_of_year = 178, .altitude_km = 400}),
            std::unexpected(Status::InvalidInput));
  Query q{178, 64800, 400, 0, 0, 150, 150};
  EXPECT_EQ(model->evaluate(q), std::unexpected(Status::InvalidInput));
  q.geomagnetic = ApHistory{20, 100};
  EXPECT_EQ(model->evaluate(q), std::unexpected(Status::InvalidInput));
  q.geomagnetic = DailyAp{0};
  EXPECT_TRUE(model->evaluate(q));
  EXPECT_EQ(model->evaluate(Query{178, 0, 400, 0, 0, 1, 1, DailyAp{0}}),
            std::unexpected(Status::NumericalError));
  q.f107_average = 0;
  EXPECT_EQ(model->evaluate(q), std::unexpected(Status::InvalidInput));
}

/** @brief Check every CGS conversion and preserve missing oxygen near the surface. */
TEST(PublicApi, DailyUnitsAndMissingSpecies) {
  auto m = Model::load(coefficients);
  ASSERT_TRUE(m);
  auto sample = m->evaluate(daily);
  ASSERT_TRUE(sample);
  EXPECT_NEAR(sample->mass_density_kg_m3(), 3.3853654641104253e-12, 1e-20);
  EXPECT_NEAR(sample->temperature_k(), 1158.2837720418788, 1e-5);
  const auto result = m->evaluate(Input{70178, 64800, 400, 0, 0, 18, 150, 150, 4});
  ASSERT_EQ(result.status, Status::Ok);
  const auto &x = result.out;
  EXPECT_EQ(x.rho * 1000, sample->mass_density_kg_m3());
  const std::array counts{x.he, x.o, x.n2, x.o2, x.ar, x.h, x.n, x.o_anom, x.no};
  for (std::size_t i = 0; i < counts.size(); ++i)
    EXPECT_EQ(sample->number_density_m3(species[i]), counts[i] * 1e6);
  auto q = daily;
  q.altitude_km = 0;
  sample = m->evaluate(q);
  ASSERT_TRUE(sample);
  EXPECT_FALSE(sample->number_density_m3(Species::AtomicOxygen));
  EXPECT_TRUE(sample->number_density_m3(Species::MolecularNitrogen));
  q.day_of_year = 70178;
  EXPECT_EQ(m->evaluate(q), std::unexpected(Status::InvalidInput));
  EXPECT_EQ(m->prepare_profile(q), std::unexpected(Status::InvalidInput));
  EXPECT_EQ(m->evaluate({}).status, Status::InvalidInput);
}

/** @brief Probe each active Ap bin and verify per-query selection of daily and storm modes. */
TEST(PublicApi, TypedModeOverridesLegacySwitchAndUsesAllStormBins) {
  auto q = daily;
  q.geomagnetic = storm;
  for (int legacy : {1, -1}) {
    Options options;
    options.switches.legacy[8] = legacy;
    auto model = Model::load(coefficients, options);
    ASSERT_TRUE(model);
    const auto s = model->evaluate(q);
    ASSERT_TRUE(s);
    EXPECT_NEAR(s->mass_density_kg_m3(), 4.0868421408443371e-12, 1e-20);
    auto other = q;
    std::get<ApHistory>(other.geomagnetic).daily = 77;
    const auto same = model->evaluate(other);
    ASSERT_TRUE(same);
    EXPECT_TRUE(identical(*same, *s));
    for (auto member : {&ApHistory::current, &ApHistory::three_hours_ago, &ApHistory::six_hours_ago,
                        &ApHistory::nine_hours_ago, &ApHistory::average_12_to_33_hours,
                        &ApHistory::average_36_to_57_hours}) {
      other = q;
      std::get<ApHistory>(other.geomagnetic).*member += 10;
      const auto changed = model->evaluate(other);
      ASSERT_TRUE(changed);
      EXPECT_NE(changed->mass_density_kg_m3(), s->mass_density_kg_m3());
    }
    const auto d = model->evaluate(daily);
    ASSERT_TRUE(d);
    EXPECT_NEAR(d->mass_density_kg_m3(), 3.3853654641104253e-12, 1e-20);
  }
}

/** @brief Reject a lost Ap alternative after a failed history update and allow a retry. */
TEST(PublicApi, FailedHistoryReplacement) {
  struct BadHistory {
    operator ApHistory() const { throw std::invalid_argument("incomplete history"); }
  };
  const auto model = Model::load(coefficients);
  ASSERT_TRUE(model);
  std::array inputs{daily, daily, daily};
  auto &q = inputs[1];
  EXPECT_THROW(q.geomagnetic.emplace<ApHistory>(BadHistory{}), std::invalid_argument);
  std::array<Sample, 3> output{};
  if (q.geomagnetic.valueless_by_exception()) {
    EXPECT_EQ(model->evaluate(q), std::unexpected(Status::InvalidInput));
    EXPECT_EQ(model->prepare_profile(q), std::unexpected(Status::InvalidInput));
    const auto result = model->evaluate_batch(inputs, output);
    ASSERT_FALSE(result);
    EXPECT_EQ(result.error().status, Status::InvalidInput);
    EXPECT_EQ(result.error().index, 1u);
    EXPECT_GT(output[0].temperature_k(), 0);
    EXPECT_EQ(output[1].temperature_k(), 0);
    EXPECT_EQ(output[2].temperature_k(), 0);
  } else {
    // Some standard libraries construct a temporary and preserve daily Ap.
    EXPECT_TRUE(model->evaluate(q));
  }
  q.geomagnetic = storm;
  ASSERT_TRUE(model->evaluate_batch(inputs, output));
  EXPECT_NEAR(output[1].mass_density_kg_m3(), 4.0868421408443371e-12, 1e-20);
}

/** @brief A failed caller conversion is a preflight failure and cannot write any row. */
TEST(PublicApi, FailedBatchConversion) {
  struct InputView {
    bool ready{};
    operator std::span<const Query>() const {
      if (!ready)
        throw std::invalid_argument("input unavailable");
      return {&daily, 1};
    }
  } view;
  const auto model = Model::load(coefficients);
  ASSERT_TRUE(model);
  std::array<Sample, 1> out{};
  const auto failed = Model::load_from_file(msis21_data_path("missing.parm"));
  const auto not_loaded = failed.evaluate_batch(view, out);
  ASSERT_FALSE(not_loaded);
  EXPECT_EQ(not_loaded.error().status, Status::ParmFileNotFound);
  auto result = model->evaluate_batch(view, out);
  ASSERT_FALSE(result);
  EXPECT_EQ(result.error().status, Status::InvalidInput);
  EXPECT_FALSE(result.error().index);
  EXPECT_EQ(out.front().temperature_k(), 0);
  view.ready = true;
  ASSERT_TRUE(model->evaluate_batch(view, out));
  EXPECT_GT(out.front().temperature_k(), 0);
}

/** @brief A move transfers a failed attempt just like a successful snapshot. */
TEST(PublicApi, MoveFailedModelAndRetryLegacyInitialization) {
  LegacyState state;
  ASSERT_EQ(msisinit(state, coefficients), Status::Ok);
  auto saved = *state.model;
  Options invalid;
  invalid.switches.legacy[0] = -1;
  ASSERT_EQ(msisinit(state, coefficients, invalid), Status::InvalidOptions);
  EXPECT_EQ(gtd8d(state, {}).status, Status::InvalidOptions);
  auto failed = std::move(*state.model);
  EXPECT_EQ(failed.initialization_status(), Status::InvalidOptions);
  EXPECT_EQ(msiscalc(state, {}).status, Status::NotInitialized);
  EXPECT_TRUE(saved.evaluate(daily));
  saved = std::move(failed);
  EXPECT_EQ(saved.initialization_status(), Status::InvalidOptions);
  EXPECT_EQ(failed.evaluate(daily), std::unexpected(Status::NotInitialized));
  ASSERT_EQ(msisinit(state, coefficients), Status::Ok);
  EXPECT_TRUE(state.model->evaluate(daily));
}

/** @brief Empty legacy storage cannot claim a successful zero-temperature result. */
TEST(PublicApi, EmptyResultRequiresEvaluation) {
  EXPECT_EQ(LoadError{}.status, Status::NotInitialized);
  EXPECT_EQ(BatchError{}.status, Status::NotInitialized);
  Result result;
  EXPECT_EQ(result.status, Status::NotInitialized);
  auto model = Model::load(coefficients);
  ASSERT_TRUE(model);
  result = model->evaluate(Input{70178, 64800, 400, 0, 0, 18, 150, 150, 4});
  EXPECT_EQ(result.status, Status::Ok);
  EXPECT_GT(result.out.t, 0);
}

/** @brief Preserve initialization errors and detect handles emptied by moves. */
TEST(PublicApi, FailedAndMovedFromModelsNeverSucceed) {
  const auto absent = msis21_data_path("missing.parm");
  auto invalid = coefficients;
  invalid += std::filesystem::path::value_type{};
  invalid += ".other";
  const auto truncated = Model::load(invalid);
  ASSERT_FALSE(truncated);
  EXPECT_EQ(truncated.error().status, Status::ParmFileReadError);
  EXPECT_EQ(truncated.error().path, invalid);
  auto failed = Model::load(absent);
  ASSERT_FALSE(failed);
  EXPECT_EQ(failed.error().path, absent);
  EXPECT_EQ(failed.error().status, Status::ParmFileNotFound);
  LegacyState state;
  EXPECT_EQ(msisinit(state, absent), Status::ParmFileNotFound);
  EXPECT_EQ(msiscalc(state, {}).status, Status::ParmFileNotFound);
  ASSERT_EQ(msisinit(state, coefficients), Status::Ok);
  auto loaded = std::move(*state.model);
  EXPECT_TRUE(loaded.evaluate(daily));
  EXPECT_EQ(state.model->initialization_status(), Status::NotInitialized);
  EXPECT_EQ(state.model->evaluate(daily), std::unexpected(Status::NotInitialized));
  EXPECT_EQ(gtd8d(state, {}).status, Status::NotInitialized);
  std::array<Output, 1> out{};
  out[0].rho = 42;
  EXPECT_EQ(state.model->evaluate_batch(std::array<Input, 1>{}, out), Status::NotInitialized);
  EXPECT_EQ(out[0].rho, 42);
}

/** @brief Stop at the first invalid row without changing later output slots. */
TEST(PublicApi, BatchOnlyWritesTheSuccessfulPrefix) {
  auto m = Model::load(coefficients);
  ASSERT_TRUE(m);
  std::array<Query, 3> inputs{daily, daily, daily};
  inputs[1].geomagnetic = storm;
  std::array<Sample, 3> outputs{};
  EXPECT_TRUE(m->evaluate_batch(std::span<const Query>{}, std::span<Sample>{}));
  auto mismatch = m->evaluate_batch(inputs, std::span(outputs).first(2));
  ASSERT_FALSE(mismatch);
  EXPECT_FALSE(mismatch.error().index);
  EXPECT_EQ(mismatch.error().status, Status::InvalidInput);
  for (std::size_t stop = 0; stop < inputs.size(); ++stop) {
    auto invalid = inputs;
    invalid[stop].altitude_km = std::numeric_limits<double>::quiet_NaN();
    const auto result = m->evaluate_batch(invalid, outputs);
    ASSERT_FALSE(result);
    EXPECT_EQ(result.error().index, stop);
    EXPECT_EQ(result.error().status, Status::InvalidInput);
    for (std::size_t i = 0; i < inputs.size(); ++i) {
      if (i < stop)
        EXPECT_TRUE(identical(outputs[i], m->evaluate(inputs[i]).value()));
      else
        EXPECT_EQ(outputs[i].mass_density_kg_m3(), 0);
    }
    outputs = {};
  }
  ASSERT_TRUE(m->evaluate_batch(inputs, outputs));
  for (std::size_t i = 0; i < inputs.size(); ++i)
    EXPECT_TRUE(identical(outputs[i], m->evaluate(inputs[i]).value()));
}

/** @brief A nonphysical reference temperature fails the whole fit before any sample is exposed. */
TEST(PublicApi, RejectInvalidReferenceTemperature) {
  const auto model = Model::load(coefficients);
  ASSERT_TRUE(model);
  // In range for validation but drives the fitted 85 km temperature below zero.
  Query extreme{178, 64800, 0, 30, 0, 5000, 150, DailyAp{1e6}};
  EXPECT_EQ(model->prepare_profile(extreme), std::unexpected(Status::NumericalError));
  EXPECT_EQ(model->evaluate(extreme), std::unexpected(Status::NumericalError));
  EXPECT_TRUE(model->prepare_profile(daily));
}

/** @brief Fail and retry on separate buffers while sharing an immutable model across modes. */
TEST(PublicApi, ConcurrentBatchRetriesKeepTheirOwnPrefix) {
  const auto model = Model::load(coefficients);
  ASSERT_TRUE(model);
  auto disturbed = daily;
  disturbed.geomagnetic = storm;
  auto run = [&](Query first, Query last) {
    const auto a = model->evaluate(first);
    const auto b = model->evaluate(last);
    if (!a || !b)
      return false;
    std::array out{*b, *b, *a};
    std::array in{first, first, last};
    in[1].latitude_deg = 60;
    in[1].altitude_km = -1;
    for (int pass = 0; pass < 8; ++pass) {
      const auto result = model->evaluate_batch(in, out);
      if (result || result.error().index != 1 || result.error().status != Status::OutOfDomain ||
          !identical(out[0], *a) || !identical(out[1], *b) || !identical(out[2], *a))
        return false;
    }
    in[1] = first;
    return model->evaluate_batch(in, out) && identical(out[0], *a) && identical(out[1], *a) &&
           identical(out[2], *b);
  };
  auto worker = std::async(std::launch::async, run, daily, disturbed);
  EXPECT_TRUE(run(disturbed, daily));
  EXPECT_TRUE(worker.get());
}

/** @brief Compare shared profile reads at shuffled heights after the original model expires. */
TEST(PublicApi, PreparedProfilesOwnTheirStateAndAgreeWithConcurrentScalars) {
  auto m = Model::load(coefficients);
  ASSERT_TRUE(m);
  for (auto q : {daily, Query{178, 64800, 400, -30, 75, 150, 150, storm}}) {
    q.altitude_km = std::numeric_limits<double>::quiet_NaN();
    auto profile = Model::load(coefficients).value().prepare_profile(q);
    ASSERT_TRUE(profile);
    auto copy = std::move(*profile);
    EXPECT_EQ(profile->evaluate(400), std::unexpected(Status::NotInitialized));
    EXPECT_EQ(copy.evaluate(q.altitude_km), std::unexpected(Status::InvalidInput));
    std::array<std::future<bool>, 4> tasks;
    for (auto &task : tasks) {
      task = std::async(std::launch::async, [&, q]() mutable {
        for (double z : {400., 0., 85., 72.5, 1., 2000., 122.5, 70., 400.}) {
          q.altitude_km = z;
          const auto s = m->evaluate(q);
          const auto p = copy.evaluate(z);
          if (!s || !p || !identical(*s, *p))
            return false;
        }
        return true;
      });
    }
    for (auto &task : tasks)
      EXPECT_TRUE(task.get());
  }
}
} // namespace
