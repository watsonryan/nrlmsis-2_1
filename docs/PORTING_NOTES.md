# Tracing the NRLMSIS 2.1 translation

The original NRL Fortran implementation supplies the reference calculation. The C++ library reads the same coefficients and has no linked Fortran code. The following map identifies the principal translations. [Numerics](NUMERICS.md) describes the input precision, coverage and limitations.

| NRL source | C++ location | What to compare |
|---|---|---|
| `msis_constants.F90` | [constants.hpp](../src/msis21/detail/constants.hpp) | Basis offsets, masses, nodes, physical constants and missing values |
| `msis_utils.F90` | [utils.cpp](../src/physics/utils.cpp) | B-splines, integrals and geodetic to geopotential conversions |
| `msis_init.F90` | [parm_reader.cpp](../src/parameters/parm_reader.cpp) and [calc.cpp](../src/physics/calc.cpp) | Raw column-major coefficients and legacy switch expansion |
| `msis_gfn.F90` | [gfn.cpp](../src/physics/gfn.cpp) | Horizontal, temporal, solar and geomagnetic basis terms |
| `msis_tfn.F90` | [tfn.cpp](../src/physics/tfn.cpp) | Temperature profile parameters and spline evaluation |
| `msis_dfn.F90` | [dfn.cpp](../src/physics/dfn.cpp) | Species profiles, availability thresholds and density evaluation |
| `msis_calc.F90` | [calc.cpp](../src/physics/calc.cpp) | Profile preparation, height evaluation and mass reconstruction |
| `msis_gtd8d.F90` | [legacy.hpp](../include/msis21/legacy.hpp) and [gtd8d.cpp](../src/gtd8d.cpp) | C++ compatibility calls with caller-owned state. No Fortran ABI is exported. |

## Differences to preserve during maintenance

- The C++ parameter loader reads the flat binary matrix. [The Fortran record reader](../src/parameters/fortran_unformatted_reader.cpp) is a test utility. The model stores immutable coefficients and three switch masks for legacy, daily and storm use.
- Storm history uses six basis entries at offsets 1 through 6. Offset 0 holds the daily average. The previous loop consumed offsets 0 through 5. A constant history hides that error. Perturb one entry at a time and verify both modes.
- Near the lower edge of the temperature spline the coefficient loop may start at zero. The weight array still corresponds to Fortran indices −3 through 0. Use `k - iz + 3` for the weight even when the coefficient range was clipped.
- The [boundary tests](../tests/unit/test_calc.cpp) bracket knots and species cutoffs in geopotential kilometres at five latitudes. Atomic O, NO, H, N and anomalous O become available at 50, 72.5, 75, 90 and 120 geopotential km respectively. Converting those heights to geodetic km matters. When every mass contributor is unavailable, C++ reports `OutOfDomain`.
- [The SI API](DESIGN.md) and the legacy path use the same calculation. Preparing a profile stores the altitude-independent state in the handle. Scalar calls use local storage. Avoid introducing mutable global caches.
- [The independent reference driver](../validation/reference.F90) converts mass and number densities to the legacy units, leaves absent values untouched and writes the same column order as [the C++ driver](../validation/compare.cpp). Keep the reference independent of the C++ kernels.

## Change history

The 25 December 2026 revision corrects the two indices above, checks inputs and computed values, precomputes switch masks and adds reusable vertical profiles. The test configuration identifies the original NRL coefficient data by digest. Consult the [NRL notice](../THIRD_PARTY_NOTICES.md) for modification and delivery obligations.
