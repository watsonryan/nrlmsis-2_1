# Measuring model evaluation

Build the benchmark separately from tests. Run from the repository root, or pass absolute coefficient and input paths. The defaults resolve relative to the working directory.

```sh
cmake -S . -B build/performance -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DMSIS21_STRICT_PARITY_CPP=ON \
  -DMSIS21_BUILD_BENCHMARKS=ON -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
cmake --build build/performance --target msis21_benchmark_cli
build/performance/msis21_benchmark_cli \
  --parm data/msis21.parm --inputs data/msis2.1_test_in.txt 100
```

The last argument is the number of timed passes per workload, from 1 to 1,000,000. The default is 2,000. The fixture requires the nine-column header and at least one complete row in [the supplied format](../data/msis2.1_test_in.txt). The program exits with a diagnostic on malformed data, model errors or a mismatch with scalar evaluation.

## Reading the results

`load_us` measures coefficient loading and initialization once, with the filesystem cache in its current state. Fixture parsing, scalar reference calculation, buffer setup and one warmup pass per workload are outside the timed interval. The [benchmark](../benchmarks/msis_benchmark_cli.cpp) times each pass with a steady clock. It checks every result, including the warmup, for exact agreement with a separate scalar call on temperature, total density and all nine species with their availability. This comparison tests consistency with the current scalar implementation. Use the independent Fortran comparison for scientific validation.

`ns_per_call` is mean nanoseconds per **sample**. The median and 95th percentile summarize the elapsed time of each pass divided by the number of rows, using nearest rank. Only `single` times one request per pass. `calls_per_sec` reports total samples per second. `sink` sums the mass densities in kg/m³ over all timed passes. The comparison and checksum run outside the timer.

| Workload | One pass |
|---|---|
| `single` | One daily query at 400 km on day 178, UT 64,800 s, equator, longitude 0°, both solar fluxes 150, Ap 4 |
| `scalar` | One scalar call for each input row |
| `batch` | One batch call on the same rows |
| `profile` | 71 scalar calls with the single query's drivers and altitudes from 2,000 to 250 km in descending 25 km steps |
| `prepared_profile` | One preparation and the same 71 samples, including setup and destruction in the timer |
| `epoch` | One batch at the single query's epoch, height and weather with the fixture's locations |
| `storm` | One batch on the fixture with synthetic Ap histories in NRL order. For daily Ap A, the seven slots are A, A + 20, A, 18, 12, 8, 4 |
| `concurrent` | Two threads evaluate disjoint halves of a mixed batch on one shared model, including worker creation and join |

## Counting allocations

Use a separate build to count ordinary C++ `operator new` calls across all threads during the timed passes. The opt-in replacement belongs only to the benchmark executable. Avoid using instrumented runs for timing comparisons.

```sh
cmake -S . -B build/allocation-counts -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DMSIS21_STRICT_PARITY_CPP=ON \
  -DMSIS21_BUILD_BENCHMARKS=ON -DCMAKE_CXX_FLAGS=-DMSIS21_BENCH_COUNT_NEW
cmake --build build/allocation-counts --target msis21_benchmark_cli
build/allocation-counts/msis21_benchmark_cli 5
```

`new_calls` counts observed calls in the whole workload across all timed passes. Direct C allocations and over-aligned allocations are outside this counter. Library and thread implementations can differ. The results below describe just the measured configurations.

## Local measurements, 25 December 2026

On an Apple M4 with ten logical processors under macOS 15.7.3 arm64, three independent 100-pass runs used the C++23 working tree based on `e38c298` with the numerical and profile changes. Both builds used Release with `-O3 -DNDEBUG -ffp-contract=off -fno-fast-math -frounding-math`. The 200-row input fixture had SHA-256 `1fb1948af99ee9243de7fa350e5d57ceb2e38c3b176a627877c711aea41c4716` and the parameters had SHA-256 `a322a749f368e73117dd20f3fdcf7389dabc5509f4c27073cc5580999381b508`.

Each cell gives the median of the three reported values for that metric. Median initialization time was 588 µs with Apple Clang 17 and 177 µs with GCC 16.2.

| Workload | Clang p50 / p95 (µs per sample) | Clang samples/s | GCC p50 / p95 (µs per sample) | GCC samples/s |
|---|---:|---:|---:|---:|
| Single | 28.08 / 37.88 | 36,987 | 25.00 / 25.00 | 40,667 |
| Scalar | 29.07 / 42.34 | 33,832 | 25.12 / 48.02 | 35,219 |
| Batch | 31.55 / 44.67 | 31,350 | 21.68 / 27.09 | 44,537 |
| Profile | 35.49 / 179.74 | 16,602 | 20.31 / 33.23 | 44,107 |
| Prepared profile | 0.93 / 1.37 | 1,007,676 | 0.52 / 0.54 | 1,915,295 |
| Epoch | 33.05 / 93.63 | 22,905 | 20.60 / 27.81 | 46,428 |
| Storm | 30.61 / 40.37 | 32,387 | 24.82 / 53.46 | 32,721 |
| Concurrent | 13.42 / 15.24 | 73,477 | 14.12 / 29.12 | 58,761 |

Preparing one profile reduced the measured time for a 71-height sweep in all six runs. The host was shared with other work. For example, the Clang scalar median varied from 23.24 to 36.93 µs across runs. Repeat on a quiet target host before setting a performance budget or comparing compilers.

In separate five-pass counting runs on both compilers, scalar, batch, single, epoch, storm and independent profile evaluations registered zero ordinary `operator new` calls inside the timer. Each prepared profile registered one per sweep. Concurrent batches registered three per pass with Clang and one with GCC, including thread setup.

For a new baseline, save the full benchmark output, Git revision and local diff, fixture hashes, OS, CPU, compiler version, `CMakeCache.txt` and `compile_commands.json`. Use identical input and coefficient bytes, flags, thread counts and repetitions for before-and-after measurements.
