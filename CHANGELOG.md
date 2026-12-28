# C++ library changes

## Unreleased · 0.3.0

The experimental frame component moved to [Astrobase](docs/FRAMES.md). Request `msis21 0.3` and link `msis21::msis21` for the standalone atmospheric model. The coefficients and scientific formulas are unchanged from 0.2.

See the [state machine audit](docs/STATE_MACHINES.md) for corrected error handling, retry behavior, profile validation, CLI output and validation reports. Rebuild callers to pick up the handle and batch changes in the public headers.

## 0.2.0 · C++23 transition

The 0.2 package introduced double-precision inputs for NRLMSIS 2.1. See the [migration guide](docs/MIGRATION.md) before replacing an earlier build.

### Scientific corrections

- Both C++ interfaces retain double precision for time, geodetic position, solar flux and Ap. This restores sensitivity to small spatial changes, including millimetre altitude displacements at the [400 km regression point](docs/NUMERICS.md#spatial-sensitivity). Recheck decimal-input baselines against the original double-precision MSISCALC routine.
- The storm calculation now uses the current through 36–57 hour Ap history entries. The previous implementation included daily Ap and omitted the oldest average. The original maximum relative mass density discrepancy was 30.81%. The [double-precision comparison](docs/NUMERICS.md) now reaches 4.207e−15 across 2,500 synthetic storm cases on the reference host.
- The lower temperature spline retains the correct weight origin when the coefficient range ends near sea level. The day 178 equatorial control at sea level now returns about 299.13 K, previously 331.27 K. A point with no contributing mass species now reports `OutOfDomain`.
- Time and frame utilities became an optional component in 0.2.

### Library and tools

- Added checked loading, per-query daily or storm selection, SI accessors, explicit species availability, indexed batch errors and reusable profiles. Kept the legacy CGS API. Invalid drivers, options, malformed coefficient files and numerical failures receive explicit statuses.
- The C++23 core builds offline with no external library dependencies. CMake exports a relocatable package and keeps development tools opt-in. Internal headers have moved into the source tree. The application supplies `msis21.parm`.
- Both CLIs accept `--parm` and report failures on stderr with nonzero status. The profile tool prints `NA` for missing oxygen. Removed the runtime dependency on logging libraries and the `MSIS21_LOG_LEVEL` setting.
- Added installed and embedded consumer checks, optional [Fortran comparisons](docs/NUMERICS.md), [benchmarks](docs/PERFORMANCE.md) and [production Astroforces checks](docs/ASTROFORCES.md). The matching adapter revision supports explicit daily and storm modes. Rebuild Astroforces consumers because the weather snapshot layout changed.
- Replaced a machine-local license path with a bundled notice and restored the agreement filename referenced by that notice. The agreement contents are unchanged. Distribution review remains open.
