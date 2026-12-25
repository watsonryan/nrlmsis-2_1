# Migrating to the C++23 library

1. **Rebuild callers.** The C++ package is pre-1.0. There is no stable binary ABI. Use a C++23-capable compiler and standard library with `std::expected`. The `msis21::msis21` target propagates the language requirement. With the installed package use `find_package(msis21 0.1 CONFIG REQUIRED)`. See the [build example](../README.md).
2. **Choose components.** The defaults produce the atmospheric core. Request `MSIS21_BUILD_CLI`, `MSIS21_BUILD_TESTS`, `MSIS21_BUILD_BENCHMARKS`, `MSIS21_BUILD_VALIDATION` and `MSIS21_BUILD_FRAMES` individually as needed. Link `msis21::frames` for time, coordinate and Earth orientation APIs. Installed consumers can require `COMPONENTS core frames`. Remove assumptions about transitive fmt, spdlog or Eigen dependencies.
3. **Supply the coefficient path.** Keep `msis21.parm` with your application's data. Verify the digest in [NUMERICS.md](NUMERICS.md). Use `Model::load` and handle the error before evaluating. Existing callers can keep `load_from_file` and check `initialization_status()`. `msisinit` returns the actual load status and replaces any previously held model, including after a failed load.
4. **Choose one unit system per boundary.** Existing `Input`, `Output`, `Result`, `LegacyState`, `msisinit`, `msiscalc` and `gtd8d` remain available from the umbrella header. The wrappers are also in `<msis21/legacy.hpp>`. The old `<msis21/detail/gtd8d.hpp>` forwards to it. Other `detail` headers are implementation files. `Model::Scratch` remains an empty compatibility argument. Migrate repeated altitude calls to `prepare_profile`. The compatibility entry points and forwarding header are retained for the 0.1 series. No removal date has been set.
5. **Rebaseline scientific results.** Save the old build, options, weather inputs and coefficient identity. Compare the new build against the original NRL routine. Both input APIs now preserve the supplied doubles through the kernel. Fractional time, geodetic coordinates and weather drivers can change the low digits of the results. Review [the reference cases and sensitivity checks](NUMERICS.md). Recheck weather providers that previously worked around the storm index shift. The [Astroforces guide](ASTROFORCES.md) gives a concrete example.

## Field translations

| Legacy | C++23 typed API |
|---|---|
| `iyd` in YYDDD form | `day_of_year = iyd % 1000` in 1–366 |
| `sec`, `alt_km`, `glat_deg`, `glon_deg` | `ut_seconds`, `altitude_km`, `latitude_deg`, `longitude_deg` |
| `stl_hr` | Omit. The legacy field is range checked at 0–24 hours. Both paths compute solar time from UT and east longitude. |
| `f107a`, `f107` | `f107_average`, `f107_previous_day` |
| `ap` or `ap_history[0]` when `has_ap_history` is set in daily mode | `DailyAp{value}` |
| `has_ap_history = true`, all seven `ap_history` entries and `options.switches.legacy[8] = -1` | `ApHistory` in [NRL order](DESIGN.md). The typed alternative overrides switch 9. |
| `result.status == Status::Ok` | Test the returned `std::expected` before accessing the sample. |
| `out.rho` in g/cm³ | `mass_density_kg_m3()` already applies the factor 1000. |
| `out.t` in K | `temperature_k()` |
| Number densities in cm⁻³, `kMissingDensity` equal to 9.999e−38 | `number_density_m3(species)` returns absence or the value scaled by 10⁶. Never scale the marker. |
| Batch returns a `Status` | Typed batch provides a zero-based failing row when applicable. Both write only the successful prefix. |

The 25-element compatibility switch array defaults to ones. Values 0, 1 and 2 are accepted, with −1 allowed only in slot 9 (C++ index 8). Only the first 14 switches affect the translated mask. The reference comparison qualifies the default configuration and its storm variant. Independently verify other combinations before relying on them.

## Keeping a legacy caller

```cpp
auto old = msis21::Model::load_from_file(path);
if (old.initialization_status() != msis21::Status::Ok)
  return 2;
msis21::Input input{70178, 64800, 400, 0, 0, 18, 150, 150, 4};
const auto result = old.evaluate(input);
if (result.status != msis21::Status::Ok)
  return 3;
std::cout << result.out.rho << " g/cm^3\n";
```

The expected density is about 3.38536546e−15 g/cm³. Compare with the SI output in the README. Scripts using `msis21_profile_cli` must also handle `NA` for missing oxygen and nonzero exit codes for invalid arguments and failed calculations.
