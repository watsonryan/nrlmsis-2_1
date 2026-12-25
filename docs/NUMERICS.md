# Reproducing the scientific checks

The goal is to reproduce the NRLMSIS 2.1 calculation from the same drivers and coefficient bytes. This comparison measures differences between implementations. Atmospheric prediction errors and orbit propagation errors require independent physical observations.

## Data and arithmetic

The supplied [coefficient file](../data/msis21.parm) contains a column-major 512 × 131 array of little-endian IEEE binary64 values, 536,576 bytes in total. The runtime checks representation, size, finite coefficients and basic temperature constraints. The test configuration and the independent comparison also verify the original file's digest. Check the digest yourself when provisioning data for an installation.

```sh
shasum -a 256 data/msis21.parm data/msis2.1_test_in.txt data/msis2.1_test_ref_dp.txt
```

| File | SHA-256 |
|---|---|
| `msis21.parm` | `a322a749f368e73117dd20f3fdcf7389dabc5509f4c27073cc5580999381b508` |
| `msis2.1_test_in.txt` | `1fb1948af99ee9243de7fa350e5d57ceb2e38c3b176a627877c711aea41c4716` |
| `msis2.1_test_ref_dp.txt` | `59210a442f175b6b3f9e15034856989eea46d54ddb4fe3057a289a77512b7ce3` |

The SI and CGS entry points use one double-precision calculation. Time, geodetic coordinates, solar flux and daily or storm Ap values pass to the kernel at the precision supplied by the caller. Prepared profiles retain the same latitude and evaluate each altitude in double precision. The [weather validation limits](DESIGN.md) still apply. The reference pressure constant keeps its published Fortran value, which the original source initializes from a default-kind literal.

The comparison driver reads the original `MSISCALC` inputs directly as `REAL(kind=rp)`, which is binary64 with `-DDBLE`. Only the integer-valued legacy switches passed to `MSISINIT` use `REAL(4)`. Both sides use day of year. Comparisons preserve the missing marker and use the CGS units of the legacy wrapper.

The default GNU and Clang builds disable contraction with `-ffp-contract=off`. Strict Release adds `-fno-fast-math -frounding-math`. MSVC strict builds request `/fp:strict`. Avoid fast math and record the actual flags when comparing platforms. Different math libraries and rounding can affect the low bits.

## Two independent checks

1. [The C++ regression suite](../tests/regression/test_golden_vectors.cpp) aligns the 200 [input records](../data/msis2.1_test_in.txt) with the [rounded NRL text results](../data/msis2.1_test_ref_dp.txt). It checks the headers, complete rows, driver alignment, missing species and all 11 output fields. The text stores densities to four significant digits and temperatures to 0.01 K. The guarded relative tolerances are 2e−3 for densities and 1e−4 for temperature. Additional high-precision cases check sea level, daily Ap and each history slot. Run these tests using [the development presets](../CONTRIBUTING.md).
2. [The differential comparison](../validation/compare.py) builds a fresh Fortran reference and strict C++ driver in a temporary directory. The reference outputs retain full precision. It rejects malformed, missing, extra or nonfinite rows, mismatched availability and missing temperature or mass. For available values it requires `abs(actual - reference) / max(abs(reference), 1e-30) <= 1e-8`. Apply this in g/cm³ for mass, cm⁻³ for species and K for temperature. The denominator floor only affects very small values. The JSON reports the available count, median, nearest-rank 95th percentile, maximum and worst input for each output and mode. A failed run returns nonzero. Use a fresh output path for each run.

Use Bash, Python 3, GNU Fortran, CMake and Ninja. Supply an original NRLMSIS 2.1 source directory containing `msis21.parm` and the seven `msis_*.F90` modules listed in [the build script](../tools/compare_fortran_parity.sh). The original distribution and optional historical weather archive are supplied separately.

```sh
python3 -B validation/test_compare.py
tools/compare_fortran_parity.sh /path/to/NRLMSIS-2.1 build/parity.json
CXX=g++ tools/compare_fortran_parity.sh /path/to/NRLMSIS-2.1 build/parity-gcc.json
# Include a complete year of weather data
tools/compare_fortran_parity.sh /path/to/NRLMSIS-2.1 build/weather.json /path/to/SW-Last5Years.csv
```

The base run has 5,204 cases. It uses four equatorial points at −1, −0.001, 0 and 0.001 km, the 200 supplied inputs and two runs of the same 2,500 synthetic queries. The generator uses Python `random.Random(2026)`, days 1–365, times 0–86,399 s, heights 0.001–2,000 km, latitudes ±90°, longitudes ±180°, both fluxes 80–200 and seven independent Ap entries 1–100. Synthetic histories deliberately separate the effects of individual slots.

The optional CelesTrak CSV must include 2023-12-29 through 2024-12-31 with `AP1` through `AP8`, `AP_AVG`, `F10.7_OBS`, `F10.7_OBS_CENTER81` and flux type `OBS` or `INT`. For each of the 2,928 three-hour boundaries in 2024, both modes run at 400 km and 0° latitude and longitude. The script constructs the history from the last 20 bins including the current bin. The [provider integration check](ASTROFORCES.md) separately tests field mapping and time boundaries. The weather run compares the models given identical inputs. It does not independently validate the source weather measurements.

## Observed agreement on 25 December 2026

The double-precision working tree based on `18bc88c` was tested on macOS 15.7.3 arm64. Both Apple Clang 17 and GCC 16.2 used strict Release. GNU Fortran 16.2 used `-cpp -DDBLE -O0`. Each compiler passed 11,060 cases. The weather file SHA-256 was `4fb6e4a34caa150a4a5acf33cde89c82dada5f175e5b9cec1871bcce511875d7`. One flux record on 26 August carried an `INT` flag. Retain the per-suite input hashes in the JSON to identify these rows if a provider revises its archive.

| Inputs | Cases | Max relative mass error | Max relative T error | Max across 11 outputs |
|---|---:|---:|---:|---:|
| Near sea level | 4 | 1.858e−16 | 0 | 1.858e−16 |
| NRL inputs, fresh reference | 200 | 2.210e−16 | 0 | 2.210e−16 |
| Synthetic daily | 2,500 | 8.406e−15 | 0 | 3.562e−14 |
| Synthetic storm | 2,500 | 4.207e−15 | 1.360e−16 | 2.142e−14 |
| 2024 daily | 2,928 | 7.007e−15 | 0 | 1.424e−14 |
| 2024 storm | 2,928 | 7.053e−15 | 0 | 1.079e−14 |

Across these 11,060 inputs, the largest change from the previous C++ density at `18bc88c` was 8.23e−7 relative to the new density. For the 2024 weather samples alone it was 9.73e−8 or less. These changes reflect input rounding.

The largest pre-correction storm density discrepancy was 30.81% on the synthetic sweep. At the equatorial sea-level control the earlier temperature was 331.26951 K. The corrected result is 299.13353 K. See [the porting notes](PORTING_NOTES.md) for the index changes.

These results cover default switches and the switch 9 storm variant with this coefficient set and input precision. There is no claim of bitwise identity on every platform, parity for arbitrary switch combinations or validation of the optional frame calculations by the atmospheric suite. [Frames](FRAMES.md) and [performance](PERFORMANCE.md) have separate evidence.

## Spatial sensitivity

At 400 km the spacing between adjacent binary32 heights is about 30.5 mm. The previous input conversion therefore gave identical densities at 400 km ±1 mm. A small displacement along a horizontal axis could also produce a zero slope.

[The spatial regression](../tests/regression/test_golden_vectors.cpp) evaluates day 178 at 64800 UT seconds, 45° N, 120° E, 400 km, centered flux 150, previous-day flux 142 and Ap entries `72 77 75 73 71 62 46`. It compares signed density slopes with independent Fortran evaluations in daily and storm mode. To regenerate a control, run the [reference driver](../validation/reference.F90) on records of the form `70178 64800 400 45 120 18 150 142 72 77 75 73 71 62 46`. Vary one coordinate at a time and convert output column 6 to kg/m³. For a centered difference `D(h) = [ρ(x+h) − ρ(x−h)] / (2h)`, use `[4 D(h/2) − D(h)] / 3` at outer steps of 0.256 km or 0.032°. The C++ check uses different distances.

| C++ centered difference | Largest relative gap at this control, previous C++ | Double-precision C++ |
|---|---:|---:|
| Height ±10 m, both modes | 9.77e−4 | 8.32e−9 |
| Latitude or longitude ±0.00125°, both modes | 9.77e−4 | 1.07e−8 |
| Height ±1 mm, both modes | 1 | 1.27e−5 |

At millimetre distances subtraction of nearly equal densities costs precision. The fine probes catch loss of sensitivity. Use a step sweep when estimating gradients. These results apply to a smooth location and do not establish an error bound at species cutoffs or in propagated orbits.
