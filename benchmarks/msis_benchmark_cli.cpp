/**
 * @file msis_benchmark_cli.cpp
 * @brief Measure scalar, batch, vertical profile and concurrent NRLMSIS queries.
 * @author Watson
 */

#include "cli_common.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

// Optional separate measurement build. Count ordinary C++ operator new
// calls from all threads, including profile setup and worker construction.
#ifdef MSIS21_BENCH_COUNT_NEW
#include <atomic>
#include <cstdlib>
#include <new>

/** @brief Total ordinary allocations across all benchmark threads when counting is enabled. */
static std::atomic_size_t new_calls{};
/**
 * @brief Count successful allocations in the optional instrumentation build.
 * @param size Requested number of bytes. Zero requests still reserve one byte.
 * @return Storage for the requested object.
 * @throws std::bad_alloc If allocation fails.
 */
void *operator new(std::size_t size) {
  if (void *p = std::malloc(size ? size : 1)) {
    new_calls.fetch_add(1, std::memory_order_relaxed);
    return p;
  }
  throw std::bad_alloc{};
}
/**
 * @brief Release a counted allocation.
 * @param p Storage returned by the replacement allocator, or null.
 */
void operator delete(void *p) noexcept { std::free(p); }
/**
 * @brief Handle sized deallocation through the same allocator. The size is unused.
 * @param p Storage returned by the replacement allocator, or null.
 */
void operator delete(void *p, std::size_t) noexcept { std::free(p); }
#endif

/** @brief Fixture loading, equivalence checks and timing for each evaluation path. */
namespace {
/** @brief Monotonic timer for setup and workload passes. */
using Clock = std::chrono::steady_clock;
/** @brief Read-only view of prepared input rows. */
using Queries = std::span<const msis21::Query>;
/** @brief Output slots reused across repetitions. */
using Samples = std::span<msis21::Sample>;

/**
 * @brief Parse NRL point inputs and construct daily queries in file order.
 * @param path Location of the text fixture with its nine-column header.
 * @return Nonempty collection of benchmark inputs.
 * @throws std::runtime_error If the file cannot be read or has invalid rows.
 */
std::vector<msis21::Query> read_fixture(const char *path) {
  std::ifstream file(path);
  if (!file) {
    throw std::runtime_error(std::string("Cannot open inputs at ") + path);
  }
  std::vector<msis21::Query> inputs;
  std::string line;
  constexpr std::array<std::string_view, 9> header{"iyd", "sec",   "alt",  "glat", "glong",
                                                   "stl", "f107a", "f107", "Ap"};
  for (int row = 1; std::getline(file, line); ++row) {
    std::istringstream stream(line);
    std::array<std::string, 9> fields;
    std::array<const char *, 9> tokens;
    for (std::size_t i = 0; i < fields.size(); ++i) {
      if (!(stream >> fields[i]) || fields[i].find('\0') != std::string::npos ||
          (row == 1 && fields[i] != header[i])) {
        throw std::runtime_error("Invalid input row " + std::to_string(row));
      }
      tokens[i] = fields[i].c_str();
    }
    stream >> std::ws;
    if (!stream.eof()) {
      throw std::runtime_error("Extra columns in row " + std::to_string(row));
    }
    if (row == 1) {
      continue;
    }
    msis21::Input in;
    if (!cli::parse_point(tokens, in) || in.stl_hr < 0 || in.stl_hr > 24) {
      throw std::runtime_error("Invalid numeric input in row " + std::to_string(row));
    }
    inputs.push_back({in.iyd % 1000, in.sec, in.alt_km, in.glat_deg, in.glon_deg, in.f107a, in.f107,
                      msis21::DailyAp{in.ap}});
  }
  if (file.bad() || inputs.empty()) {
    throw std::runtime_error("Cannot read benchmark inputs or empty input file");
  }
  return inputs;
}

/**
 * @brief Evaluate one point at a time to establish a reference for this workload.
 * @param model Loaded model shared by all calls.
 * @param inputs Ordered atmospheric drivers.
 * @param[out] samples One output slot per input.
 * @throws std::runtime_error If any evaluation fails.
 */
void scalar(const msis21::Model &model, Queries inputs, Samples samples) {
  for (std::size_t i = 0; i < inputs.size(); ++i) {
    const auto result = model.evaluate(inputs[i]);
    if (!result) {
      throw std::runtime_error("Scalar evaluation failed at input " + std::to_string(i) + " (" +
                               std::string(msis21::status_to_string(result.error())) + ")");
    }
    samples[i] = *result;
  }
}

/**
 * @brief Check physical bounds and exact agreement with the scalar path.
 * @param actual Timed output.
 * @param expected Reference from an independent scalar call.
 * @return True if temperature, mass and all species including availability agree.
 */
bool equivalent(const msis21::Sample &actual, const msis21::Sample &expected) {
  using enum msis21::Species;
  for (auto species : {Helium, AtomicOxygen, MolecularNitrogen, MolecularOxygen, Argon, Hydrogen,
                       AtomicNitrogen, AnomalousOxygen, NitricOxide}) {
    const auto density = actual.number_density_m3(species);
    if (density != expected.number_density_m3(species) ||
        (density && (!std::isfinite(*density) || *density < 0))) {
      return false;
    }
  }
  const double rho = actual.mass_density_kg_m3();
  const double t = actual.temperature_k();
  return std::isfinite(rho) && rho > 0 && rho == expected.mass_density_kg_m3() &&
         std::isfinite(t) && t > 0 && t == expected.temperature_k();
}

// A repetition is one pass through a workload. Check every field outside
// the timed region, including the warmup, against independent scalar calls.
/**
 * @brief Time a complete workload and verify its outputs outside the timed interval.
 * @param[out] report Destination for per-sample timing statistics and checksum.
 * @param name Workload identifier printed with the measurements.
 * @param repeats Number of timed passes following a warmup.
 * @param model Shared model used for the reference and benchmark.
 * @param inputs Points evaluated in each pass.
 * @param evaluate Callable that fills the sample buffer for one pass.
 * @throws std::runtime_error On invalid timing, failed evaluation or a mismatch.
 */
void measure(std::ostream &report, std::string_view name, int repeats, const msis21::Model &model,
             Queries inputs, auto evaluate) {
  std::vector<msis21::Sample> reference(inputs.size()), samples(inputs.size());
  scalar(model, inputs, reference);

  std::vector<double> timings;
  timings.reserve(repeats);
  double checksum = 0;
#ifdef MSIS21_BENCH_COUNT_NEW
  std::size_t allocations = 0;
#endif
  for (int pass = 0; pass <= repeats; ++pass) {
    std::ranges::fill(samples, msis21::Sample{});
#ifdef MSIS21_BENCH_COUNT_NEW
    const auto before = new_calls.load();
#endif
    const auto start = Clock::now();
    evaluate(inputs, samples);
    const auto elapsed = std::chrono::duration<double, std::nano>(Clock::now() - start).count();
#ifdef MSIS21_BENCH_COUNT_NEW
    if (pass > 0) {
      allocations += new_calls.load() - before;
    }
#endif
    for (std::size_t i = 0; i < samples.size(); ++i) {
      if (!equivalent(samples[i], reference[i])) {
        throw std::runtime_error(std::string(name) + " failed validation at input " +
                                 std::to_string(i));
      }
      if (pass > 0) {
        checksum += samples[i].mass_density_kg_m3();
      }
    }
    if (pass > 0) {
      timings.push_back(elapsed / inputs.size());
    }
  }
  const auto mean = std::accumulate(timings.begin(), timings.end(), 0.0) / repeats;
  if (!(mean > 0) || !std::isfinite(checksum)) {
    throw std::runtime_error("Invalid benchmark timing or checksum");
  }
  std::ranges::sort(timings);
  report << "workload=" << name << " rows=" << inputs.size() << " repeats=" << repeats
         << " total_calls=" << inputs.size() * repeats << std::fixed << std::setprecision(3)
         << " ns_per_call=" << mean << " p50_ns=" << timings[(repeats - 1) / 2]
         << " p95_ns=" << timings[(95 * repeats - 1) / 100] << " calls_per_sec=" << 1e9 / mean
         << std::scientific << std::setprecision(16) << " sink=" << checksum;
#ifdef MSIS21_BENCH_COUNT_NEW
  report << " new_calls=" << allocations;
#endif
  report << '\n';
}
} // namespace

/**
 * @brief Run the eight reference-checked workloads and report time per sample.
 * @param argc Number of arguments including the program name.
 * @param argv Optional coefficient path, input fixture and repetition count, or --help.
 * @return Zero on success or help, otherwise a nonzero error code.
 */
int main(int argc, char **argv) try {
  constexpr auto usage = "Usage: msis21_benchmark_cli [--parm path] [--inputs path] [repeats]\n"
                         "Defaults are data/msis21.parm, data/msis2.1_test_in.txt and 2000.\n";
  cli::Args args(argv + 1, argc - 1);
  if (args.size() == 1 && std::string_view(args.front()) == "--help") {
    std::cout << usage;
    return cli::finish_output();
  }
  const char *parm = cli::parm_path(args);
  const char *fixture = cli::take_path(args, "--inputs", "data/msis2.1_test_in.txt");
  int repeats = 2000;
  if (!args.empty() && (args.size() != 1 || !cli::integer(args.front(), repeats) || repeats < 1 ||
                        repeats > 1000000)) {
    std::cerr << "Expected 1 to 1000000 repeats.\n" << usage;
    return 1;
  }

  const auto inputs = read_fixture(fixture);
  const auto begin = Clock::now();
  const auto model = cli::load(parm);
  if (!model) {
    return 2;
  }
  const auto load_us = std::chrono::duration<double, std::micro>(Clock::now() - begin).count();

  std::ostringstream report;
  report << "parm=" << std::quoted(parm) << " inputs=" << std::quoted(fixture)
         << " hardware_threads=" << std::thread::hardware_concurrency()
         << " warmup_passes=1 load_us=" << load_us << '\n';
  auto run = [&](std::string_view name, Queries rows, auto evaluate) {
    measure(report, name, repeats, *model, rows, evaluate);
  };
  const auto serial = [&](Queries rows, Samples out) { scalar(*model, rows, out); };
  const auto batch = [&](Queries rows, Samples out) {
    if (!model->evaluate_batch(rows, out)) {
      throw std::runtime_error("Batch evaluation failed");
    }
  };
  const msis21::Query control{178, 64800, 400, 0, 0, 150, 150, msis21::DailyAp{4}};
  run("single", std::span{&control, 1}, serial);
  run("scalar", inputs, serial);
  run("batch", inputs, batch);

  std::vector<msis21::Query> heights;
  for (int altitude = 2000; altitude >= 250; altitude -= 25) {
    heights.push_back(control);
    heights.back().altitude_km = altitude;
  }
  run("profile", heights, serial);
  run("prepared_profile", heights, [&](Queries rows, Samples out) {
    const auto profile = model->prepare_profile(rows.front());
    if (!profile) {
      throw std::runtime_error("Profile preparation failed");
    }
    for (std::size_t i = 0; i < rows.size(); ++i) {
      const auto sample = profile->evaluate(rows[i].altitude_km);
      if (!sample) {
        throw std::runtime_error("Profile evaluation failed");
      }
      out[i] = *sample;
    }
  });

  auto epoch = inputs;
  auto storm = inputs;
  for (std::size_t i = 0; i < inputs.size(); ++i) {
    epoch[i] = control;
    epoch[i].latitude_deg = inputs[i].latitude_deg;
    epoch[i].longitude_deg = inputs[i].longitude_deg;
    const double daily = std::get<msis21::DailyAp>(inputs[i].geomagnetic).value;
    storm[i].geomagnetic = msis21::ApHistory{daily, 20 + daily, daily, 18, 12, 8, 4};
  }
  run("epoch", epoch, batch);
  run("storm", storm, batch);
  run("concurrent", inputs, [&](Queries rows, Samples out) {
    // Include the cost of starting and joining the second thread for each batch.
    const auto split = rows.size() / 2;
    bool first_ok = false;
    std::thread worker(
        [&] { first_ok = model->evaluate_batch(rows.first(split), out.first(split)).has_value(); });
    const auto other = model->evaluate_batch(rows.subspan(split), out.subspan(split));
    worker.join();
    if (!first_ok || !other) {
      throw std::runtime_error("Concurrent evaluation failed");
    }
  });
  std::cout << report.view();
  return cli::finish_output();
} catch (const std::exception &ex) {
  std::cerr << ex.what() << '\n';
  return 3;
}
