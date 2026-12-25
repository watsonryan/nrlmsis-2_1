# Atmospheric model API

Include `<msis21/msis21.hpp>` and link `msis21::msis21`. For a complete program, start with [the SI example](../examples/sample.cpp). The [legacy interface](MIGRATION.md) uses different units.

## Choosing a query

Use [`Model::load(path, options)`](../include/msis21/model.hpp) once. It reads and owns a snapshot of the coefficients. On a failed load the `std::expected` contains a `LoadError` with the attempted path and a `Status`. The caller decides where to log or display the error.

Populate a [`Query`](../include/msis21/input.hpp) with the following values. Fields with physical zeroes as valid inputs must still be supplied. The default floating values are NaNs to catch omissions. All required inputs must be finite.

| Field | Meaning and accepted range |
|---|---|
| `day_of_year` | Integer 1–366. The caller resolves the year and leap days. |
| `ut_seconds` | UT seconds since midnight, 0–86400 inclusive. The input day stays as supplied at the endpoint. Convert calendar time before calling. |
| `altitude_km` | Geodetic height in kilometres, −1 through 2000. See the lower limit below. |
| `latitude_deg` | Geodetic latitude in degrees, −90 through 90. |
| `longitude_deg` | Degrees positive east, −180 through 360. The model derives local solar time from UT and longitude. |
| `f107_average` | Centered 81-day mean of observed F10.7 at the actual Sun–Earth distance, in solar flux units. |
| `f107_previous_day` | Previous day's observed F10.7, in the same units. |
| `geomagnetic` | Either `DailyAp` with one daily Ap or a complete `ApHistory`. The variant selects the mode for each point, overriding legacy switch 9. |

Fluxes must be in the positive normal `float` range. Ap values may range from zero through the same maximum. These are validation limits. All drivers enter the [model calculation](NUMERICS.md) in double precision. Keep the weather within a scientifically defensible range and supply real observations or a documented forecast. The library does no weather lookup, interpolation or gap filling.

Use the following order for `ApHistory`. The current bin is the three-hour UT interval containing the epoch. Each mean covers eight bins, including both endpoints. Supply all seven entries even though the storm response uses only the last six.

| C++ field | NRL Ap index | Value in the example |
|---|---:|---:|
| `daily` | 1 | 20 |
| `current` | 2 | 100 |
| `three_hours_ago` | 3 | 40 |
| `six_hours_ago` | 4 | 20 |
| `nine_hours_ago` | 5 | 10 |
| `average_12_to_33_hours` | 6 | 8 |
| `average_36_to_57_hours` | 7 | 4 |

```cpp
auto storm = query;
storm.geomagnetic = msis21::ApHistory{20, 100, 40, 20, 10, 8, 4};
auto result = model->evaluate(storm);
```

With the other drivers from the README, the expected total is about 4.08684214084e−12 kg/m³. See [the provider example](ASTROFORCES.md) for constructing histories across day boundaries.

## Reading a sample

On success `evaluate(query)` returns a [`Sample`](../include/msis21/output.hpp) inside `std::expected<Sample, Status>`. Read `temperature_k()` and `mass_density_kg_m3()` directly. Call `number_density_m3(Species::AtomicOxygen)` or another species accessor and check the `std::optional<double>` before using the value. An absent species has no model value at this height. Preserve the distinction from a measured or calculated zero.

| Species enum | Legacy field | Included in total mass when available |
|---|---|---|
| `Helium` | `he` | Yes |
| `AtomicOxygen` | `o` | Yes |
| `MolecularNitrogen` | `n2` | Yes |
| `MolecularOxygen` | `o2` | Yes |
| `Argon` | `ar` | Yes |
| `Hydrogen` | `h` | Yes |
| `AtomicNitrogen` | `n` | Yes |
| `AnomalousOxygen` | `o_anom` | Yes |
| `NitricOxide` | `no` | No |

Conversion to geopotential height depends on latitude. Near the lower geodetic limit a point can fall below every contributing species' domain. That point returns `OutOfDomain`. A valid geodetic range check alone cannot guarantee an atmospheric sample.

## Selecting an evaluation strategy

- For unrelated points use scalar calls or `evaluate_batch`. Pass equal-sized, non-overlapping input and output buffers. A valid model accepts two empty spans. Output objects are storage until a row succeeds. A size or initialization error writes nothing and has no `BatchError::index`. A row error reports its zero-based index and leaves that row and all later rows untouched. The preceding rows remain valid.
- For fixed time, position and weather, `prepare_profile(query)` ignores the altitude field, validates the other fields and captures the temperature and density parameters. Supply a height to each `Profile::evaluate` call in any order. Prepare a new profile when a driver changes. It remains valid after the original model is destroyed.
- Models and profiles share immutable state when copied. Concurrent const evaluation is supported on distinct output buffers. Do not move, destroy or replace an object while another thread uses it. A moved-from handle returns `NotInitialized`. Batches execute sequentially. The caller controls concurrency.

```cpp
std::array<msis21::Query, 2> inputs{query, storm};
std::array<msis21::Sample, 2> outputs;
auto batch = model->evaluate_batch(inputs, outputs);
if (!batch) {
  const auto valid_rows = batch.error().index.value_or(0);
  std::cerr << msis21::status_to_string(batch.error().status)
            << " after " << valid_rows << " rows\n";
}
auto profile = model->prepare_profile(query);
if (profile) {
  for (double km : {250.0, 400.0, 500.0}) {
    auto point = profile->evaluate(km);
    if (point)
      std::cout << km << ' ' << point->mass_density_kg_m3() << '\n';
  }
}
```

The snippet extends the README program with `<array>` and the `storm` query above. Check each error before using its result, including profile preparation and each new altitude.

## Failure policy

| [Status](../include/msis21/status.hpp) | Caller action |
|---|---|
| `ParmFileNotFound`, `ParmFileReadError` | Check the explicit path, file type and permissions. |
| `ParmFileFormatError`, `ParmFileInvalidData` | Check the [coefficient identity](NUMERICS.md) and byte count. The loader also checks finite values and constraints on the baseline temperature parameters. |
| `InvalidOptions` | Check the switch settings before retrying the load. |
| `NotInitialized` | Use a valid loaded model or profile. Initialize legacy state first. |
| `InvalidInput` | Check driver ranges, missing fields, history and batch sizes. |
| `OutOfDomain` | Report an unavailable atmosphere at this height. |
| `NumericalError` | Inspect input plausibility, coefficient provenance and build settings. Record the full query and avoid using the failed sample. |

Load and profile preparation can allocate. Resource exceptions such as `std::bad_alloc` may propagate. Scalar, profile and batch evaluation are `noexcept`. There is no process-wide logger or active model. The [performance report](PERFORMANCE.md) describes allocation measurements.

## Implementation boundaries

`src/model.cpp` translates the public and compatibility APIs. `src/parameters` reads the file and builds immutable switch masks. `src/physics` computes basis terms and profiles and evaluates individual heights. Private declarations live under `src/msis21/detail`. The [experimental frames library](FRAMES.md) is independent of this calculation. See [the routine map](PORTING_NOTES.md) for tracing a numerical difference.
