# Using the Astroforces NRLMSIS 2.1 adapter

The production Astroforces adapter consumes the C++23 SI API. Use a checkout containing `Nrlmsis21AtmosphereAdapter::ApMode` and `WeatherIndices::msis_daily`. The old shared dependency tag could resolve to a different NRLMSIS checkout. Select the reviewed version explicitly. The example paths assume the two repositories are siblings.

## Build the consumer

For the CLI, configure Astroforces 0.3 with the adapter group and the CLI enabled. Install DTM2020 0.2, HWM14 0.1 and the CLI dependencies first, or use the pinned downloads below. The NRLMSIS adapter enables the frames component for WGS84 conversion. For an offline adapter-only check, use the standalone project below.

```sh
cmake -S ../astroforces -B build/af-source-release -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DASTROFORCES_BUILD_ADAPTERS=ON -DASTROFORCES_BUILD_CLI=ON -DASTROFORCES_FETCH_DEPS=ON \
  -DASTROFORCES_MSIS21_SOURCE_DIR="$PWD"
cmake --build build/af-source-release --parallel 4
ctest --test-dir build/af-source-release --no-tests=error --output-on-failure
build/af-source-release/drag_cli 6778137 0 0 0 7670 0 1782583200 \
  nrlmsis-storm data/msis21.parm zero "" tests/astroforces/synthetic.csv
```

For a package build, enable ASTROFORCES_BUILD_NRLMSIS21 and omit `ASTROFORCES_MSIS21_SOURCE_DIR`. Set `CMAKE_PREFIX_PATH` to an install created with `MSIS21_BUILD_FRAMES=ON` and `ASTROFORCES_MSIS21_PARM` to the absolute path of the reference coefficients for the tests. A clean build tree avoids a stale cached dependency. The package requires components `core` and `frames`. Record the reviewed revisions and data hashes with a run.

## Choose the weather mode

| CLI model | Adapter configuration | Input |
|---|---|---|
| `nrlmsis` | `ApMode::Daily` (default) | Daily Ap from the UTC date of the state |
| `nrlmsis-storm` | `ApMode::Storm` | Daily Ap followed by six history entries, described below |

The provider keeps the existing interpolated values for other consumers. The adapter uses exact `msis_daily` drivers from the CelesTrak CSV, including the previous UTC day's `F10.7_OBS`, the current date's `F10.7_OBS_CENTER81` and `AP_AVG`. The history is anchored to the three-hour UT bin containing the request. Copy provider entries 0 through 5 after daily Ap. These are the current, 3, 6 and 9 hour bins and the arithmetic means over 12–33 and 36–57 hours ago. Entry 6 is the 60–81 hour mean and is unused.

The new `has_ap_57h_history` flag checks all 20 bins for continuity. The existing `has_ap_msis_history` flag retains its 81-hour meaning. An incomplete history in storm mode returns `DataUnavailable`. There is no automatic daily fallback. Missing previous-day flux, a stale weather bin or extrapolation also yields `DataUnavailable`. The final UTC date remains usable through its last bin. Complete predicted records are accepted. Applications requiring an observations-only policy should supply a filtered provider. For constant drivers, use `StaticSpaceWeatherProvider`. Custom providers must populate the daily fields explicitly and report the applicable history coverage.

Direct adapters take ECEF coordinates in metres and Unix UTC seconds. `DragAccelerationModel` converts ECI states before calling the adapter. The adapter converts ECEF to WGS84 geodetic altitude, latitude and east longitude. The [model](NUMERICS.md) preserves fractional seconds and geodetic coordinates in double precision. Read density directly in kg/m³. The C++23 accessor already applies the legacy CGS conversion.

## Check just the adapter and provider

The [standalone project](../tests/astroforces/CMakeLists.txt) links the Astroforces 0.3 weather and NRLMSIS targets against the installed msis21 0.2 package. Omit ASTROFORCES_SOURCE_DIR to use an installed Astroforces package on CMAKE_PREFIX_PATH. It needs neither Astroforces' other model dependencies nor a Fortran compiler.

```sh
prefix="$PWD/build/af-standalone/prefix"
cmake -S . -B build/af-standalone/library -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DMSIS21_BUILD_FRAMES=ON -DCMAKE_INSTALL_PREFIX="$prefix"
cmake --build build/af-standalone/library --target install
cmake -S tests/astroforces -B build/af-standalone/consumer -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$prefix" \
  -DASTROFORCES_SOURCE_DIR="$PWD/../astroforces"
cmake --build build/af-standalone/consumer
ctest --test-dir build/af-standalone/consumer --no-tests=error --output-on-failure
```

The [synthetic CSV](../tests/astroforces/synthetic.csv) contains distinct bins and flux values. Reference samples use the original Fortran `MSISCALC`, GNU Fortran `-cpp -DDBLE -O0`, double-precision real inputs, geodetic height 400 km, zero latitude and longitude and switch 9 set to +1 or −1.

| Day | UT seconds | F10.7 average | Previous F10.7 | NRL Ap array |
|---:|---:|---:|---:|---|
| 177 | 86399 | 151 | 133 | 56, 63, 61, 59, 57, 48, 32 |
| 178 | 0 | 150 | 142 | 72, 65, 63, 61, 59, 50, 34 |
| 178 | 64799 | 150 | 142 | 72, 75, 73, 71, 69, 60, 44 |
| 178 | 64800 | 150 | 142 | 72, 77, 75, 73, 71, 62, 46 |

[The test](../tests/astroforces/weather_check.cpp) checks all eight densities and temperatures at 1e−8 relative tolerance plus the first instant with enough storm history. The final storm case gives about **4.43372730893e−12 kg/m³** and **1177.29690368 K**.

## Check a full year through the batch executable

[The independent comparison](../tests/astroforces/check_year.py) runs every three-hour boundary in 2024 through the actual batch CLI in both modes. It builds the original Fortran reference in a temporary directory and prepares weather independently using the Python reader from [the model validation suite](NUMERICS.md). It checks timestamps, statuses, density, temperature, dynamic pressure and along-track acceleration for a 400 km equatorial ECEF state, 7,670 m/s along +Y, zero wind and the CLI's default spacecraft.

```sh
python3 -B tests/astroforces/check_year.py build/af-source-release/drag_batch_cli \
  /path/to/NRLMSIS-2.1 /path/to/SW-Last5Years.csv build/astroforces-year.json
```

The reference run on 25 December 2026 passed 2,928 daily cases and 2,928 storm cases. Maximum relative mass errors were 7.04e−15 and 7.10e−15 or less respectively. All four fields met the 1e−8 threshold. The report includes the CLI, coefficient, weather and Fortran source digests and the worst reproducible input per field. This comparison uses fixed geometry. Astroforces' own adapter tests separately cover off-axis coordinates, poles, a fractional epoch, gaps and ECI dispatch through drag.
