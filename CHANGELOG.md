# C++ library changes

## Unreleased · C++23 transition

The CMake package version remains 0.1.0 during development. The underlying atmospheric model and coefficient set remain NRLMSIS 2.1. Rebuild downstream binaries and review [migration guidance](docs/MIGRATION.md) before replacing a previous build.

### Scientific corrections

- The storm calculation now uses the current through 36–57 hour Ap history entries. The previous implementation included daily Ap and omitted the oldest average. Against 2,500 synthetic storm cases, the maximum relative mass density discrepancy fell from 30.81% to 1.198e−14 on the reference host.
- The lower temperature spline retains the correct weight origin when the coefficient range ends near sea level. The day 178 equatorial control at sea level now returns about 299.13 K, previously 331.27 K. A point with no contributing mass species now reports `OutOfDomain`.
- Time and frame utilities moved to an optional component. Pole conversion, rotation conventions, leap handling and fixed-width EOP parsing have new [tests and documented limits](docs/FRAMES.md).

### Library and tools

- Added checked loading, per-query daily or storm selection, SI accessors, explicit species availability, indexed batch errors and reusable profiles. Kept the legacy CGS API. Invalid drivers, options, malformed coefficient files and numerical failures receive explicit statuses.
- The C++23 core builds offline with no external library dependencies. CMake exports a relocatable package and keeps development tools opt-in. Internal headers have moved into the source tree. The application supplies `msis21.parm`.
- Both CLIs accept `--parm` and report failures on stderr with nonzero status. The profile tool prints `NA` for missing oxygen. Removed the runtime dependency on logging libraries and the `MSIS21_LOG_LEVEL` setting.
- Added installed and embedded consumer checks, optional [Fortran comparisons](docs/NUMERICS.md), [benchmarks](docs/PERFORMANCE.md) and [production Astroforces checks](docs/ASTROFORCES.md). The matching adapter revision supports explicit daily and storm modes. Rebuild Astroforces consumers because the weather snapshot layout changed.
- Replaced a machine-local license path with a bundled notice and restored the agreement filename referenced by that notice. The agreement contents are unchanged. Distribution review remains open.
