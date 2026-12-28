# NRLMSIS 2.1 for C++23

This C++23 library implements the NRLMSIS 2.1 (**Naval Research Laboratory Mass Spectrometer and Incoherent Scatter radar**) atmospheric model.

Estimate atmospheric temperature, total mass density and the number densities of nine neutral species from geodetic position, time and space weather. Load the model once, then evaluate individual points, batches or a vertical profile. The static core uses the C++ standard library and an external NRL coefficient file. It has no Fortran runtime dependency.

**Use restrictions.** Read the [NRL agreement](data/nrlmsis2.1_license.txt) and [notices](THIRD_PARTY_NOTICES.md) before use or distribution. The upstream terms restrict use to research, academic and non-profit purposes and prohibit commercial use. Review the modification and delivery requirements with the person responsible for distribution.

**Status.** C++ package 0.3.0, pre-release. The atmospheric model is NRLMSIS 2.1. [Recent corrections](CHANGELOG.md) change results for storm histories and near sea level. The [validation results](docs/NUMERICS.md) measure agreement with the original implementation. They do not establish predictive accuracy for any particular atmosphere.

## Try one point

Use CMake 3.25 or newer, Ninja and a C++23 toolchain with `std::expected` on a little-endian IEEE binary64 host. Local builds have exercised Apple Clang 17 and GCC 16.2 on macOS arm64, and GCC 15 and Clang 21 on Linux arm64.

Run from the repository root. The library and examples build offline.

```sh
cmake -S . -B build/quick -G Ninja -DCMAKE_BUILD_TYPE=Release -DMSIS21_BUILD_CLI=ON
cmake --build build/quick --parallel 4
build/quick/msis21_sample data/msis21.parm
```

Expected output at 400 km, day 178, 18 UT, equator and Greenwich, both fluxes 150 and daily Ap 4, to the precision shown on the reference host

```text
3.38536546411e-12 kg/m^3
1158.28377204 K
```

The complete [example](examples/sample.cpp) is also compiled and run by the downstream package test.

```cpp
/**
 * @file sample.cpp
 * @brief Load NRLMSIS 2.1 and print one equatorial sample in SI units.
 * @author Watson
 */
#include <msis21/msis21.hpp>

#include <iomanip>
#include <iostream>

/**
 * @brief Evaluate the day 178 reference query at a geodetic height of 400 km.
 * @param argc Number of arguments including the program name.
 * @param argv The program name and the path to msis21.parm.
 * @return Zero on success, 1 for usage, 2 for loading, 3 for evaluation or 4 for output errors.
 */
int main(int argc, char **argv) {
  if (argc != 2) {
    std::cerr << "Pass the path to msis21.parm\n";
    return 1;
  }
  auto model = msis21::Model::load(argv[1]);
  if (!model) {
    std::cerr << model.error().path << " " << msis21::status_to_string(model.error().status)
              << '\n';
    return 2;
  }
  const msis21::Query query{
      .day_of_year = 178,
      .ut_seconds = 64800,
      .altitude_km = 400,
      .latitude_deg = 0,
      .longitude_deg = 0,
      .f107_average = 150,
      .f107_previous_day = 150,
      .geomagnetic = msis21::DailyAp{4},
  };
  auto sample = model->evaluate(query);
  if (!sample) {
    std::cerr << msis21::status_to_string(sample.error()) << '\n';
    return 3;
  }
  std::cout << std::setprecision(12) << sample->mass_density_kg_m3() << " kg/m^3\n"
            << sample->temperature_k() << " K\n";

  if (!std::cout.flush()) {
    std::cerr << "Failed to write sample\n";
    return 4;
  }
}
```

For a three-hour run, set `query.geomagnetic` on a mutable query to an `msis21::ApHistory` with all seven fields. [Inputs, outputs and errors](docs/DESIGN.md) explains the history order, bounds, optional species, batch failures and shared ownership.

## Install and consume

```sh
cmake --install build/quick --prefix "$PWD/build/prefix"
```

The install contains the library, public headers, package files, license notices and the two requested command-line tools. Supply the original [NRL 2.1 coefficients](data/msis21.parm) at runtime. The installer leaves the file with the application owner. Preserve its [SHA-256 identity](docs/NUMERICS.md) when deploying it.

For an independent consumer, copy `examples/sample.cpp` to `app/main.cpp` and put the following in `app/CMakeLists.txt`.

```cmake
cmake_minimum_required(VERSION 3.25)
project(atmosphere LANGUAGES CXX)
find_package(msis21 0.3 CONFIG REQUIRED)
add_executable(atmosphere main.cpp)
target_link_libraries(atmosphere PRIVATE msis21::msis21)
```

```sh
cmake -S app -B build/app -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/build/prefix"
cmake --build build/app
build/app/atmosphere "$PWD/data/msis21.parm"
```

Alternatively use `add_subdirectory(path/to/nrlmsis-2_1)` and the same link target. A plain build enables only the core and, at top level, installation. Applications starting with Cartesian positions can use [Astrobase](docs/FRAMES.md) for WGS84 conversion.

## Command-line tools

Both tools accept `--parm path` before positional arguments. The default is `data/msis21.parm` relative to the working directory. Check the exit code before consuming stdout. Invalid arguments, failed loading and failed calculations write to stderr and return 1, 2 and 3 respectively. Output errors return 4.

```sh
# YYDDD, UT seconds, km, latitude, east longitude, legacy local hour, mean F10.7, previous F10.7, daily Ap
build/quick/msis21_cli --parm data/msis21.parm 70178 64800 400 0 0 18 150 150 4
# Descend from 2000 to 250 km by 25 km
build/quick/msis21_profile_cli --parm data/msis21.parm 2000 250 25
```

Both tools read real inputs in double precision. The point tool retains legacy units of g/cm³, cm⁻³ and K. The profile tool uses day 178, 12 UT, latitude and longitude 0°, both fluxes 150 and daily Ap 4. It prints altitude in km, total mass density, atomic and anomalous oxygen partial mass densities in g/cm³ and a status column. Missing oxygen is `NA`. Use a positive step that produces distinct heights and at most 100,000 rows. See [spatial sensitivity](docs/NUMERICS.md#spatial-sensitivity) for the effect of small displacements.

Generate the [example plot](docs/figures/msis_profile_2000_250.png) with Python 3 and Matplotlib.

```sh
python3 examples/plot_msis_profile.py --cli build/quick/msis21_profile_cli \
  --parm data/msis21.parm --start-km 2000 --end-km 250 --step-km 25 --output build/profile.png
```

## Further reading

- [State machines, failure traces and regression tests](docs/STATE_MACHINES.md)
- [Generate the Doxygen reference](CONTRIBUTING.md#documentation) or read the [API guide](docs/guide.dox).
- [Migrate existing C++ callers](docs/MIGRATION.md) and [check the Astroforces weather mapping](docs/ASTROFORCES.md).
- [Build and test a change](CONTRIBUTING.md), [reproduce Fortran comparisons](docs/NUMERICS.md) or [measure performance](docs/PERFORMANCE.md).
- [Find the corresponding Fortran routines](docs/PORTING_NOTES.md) and [understand the scientific interface](docs/DESIGN.md).

This software incorporates the MSIS® empirical atmospheric model
software designed and provided by NRL. Use is governed by the Open Source
Academic Research License Agreement contained in the file
nrlmsis2.1_license.txt.
