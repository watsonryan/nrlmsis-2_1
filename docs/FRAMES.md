# Optional time and coordinate utilities

The atmospheric model takes geodetic inputs directly. Enable `MSIS21_BUILD_FRAMES=ON` when building the library to add the experimental `msis21::frames` target. Applications can link that target independently. Include `<msis21/coordinates.hpp>`, `<msis21/time_transforms.hpp>` or `<msis21/eop.hpp>` explicitly.

## Choosing the transformation

- **ECEF ↔ geodetic** uses WGS 84, radians, east-positive longitude and ellipsoidal height in metres. Convert radians to degrees and metres to kilometres for a legacy MSIS input. Use terrestrial positions near or above the surface. Exact poles use longitude zero. The Earth centre and nonfinite positions produce three NaNs. ENU routines transform position *differences* in the local east, north and up basis.
- **ECI ↔ ECEF** is a mean sidereal rotation using GMST with a nominal fixed spin rate for velocity. It omits precession, nutation and polar motion. Use it only for states in the corresponding mean-of-date convention.
- **GCRF ↔ ITRF** requires a UTC date, terrestrial time (TT), modelled celestial intermediate pole X and Y, the CIO locator s and Earth orientation parameters. The caller supplies X, Y and s from a consistent precession and nutation model. Supply uncorrected X and Y because the transformation adds dX and dY itself. All angles are radians. Use consistent lengths and velocities per second. Velocity includes the derivative of Earth rotation adjusted for length of day. The derivative holds both poles and locators fixed. No subdaily tidal terms or pole rates are modelled.

## Loading Earth orientation

The reader accepts the daily, midnight UTC rows of the [USNO finals2000A format](https://maia.usno.navy.mil/ser7/readme.finals2000A). It reads the Bulletin A columns and ignores uncertainties and Bulletin B. Select the product explicitly upstream. Older `finals` products can have similar columns with different quantities.

```cpp
#include <cmath>
#include <msis21/eop.hpp>

int main(int argc, char** argv) {
  if (argc != 2) return 1;
  const auto table = msis21::eop::Series::load(argv[1]);
  if (!table) return 2;  // Inspect table.error().code and table.error().line.

  const msis21::time::UtcDateTime epoch{2020, 1, 1, 12, 0, 0.};
  const double jd = msis21::time::calendar_to_jd_utc(epoch);
  const auto sample = table->sample_mjd_utc(msis21::time::jd_to_mjd(jd));
  if (!sample || sample->predicted || !sample->has_lod || !sample->has_cip_offsets) {
    return 3;  // This application requires complete observed records.
  }
  const auto orientation = sample->orientation();
  const double ut1 = msis21::time::jd_ut1_from_utc(epoch, orientation.dut1_s);
  return std::isfinite(ut1) ? 0 : 4;
}
```

`Series::parse` takes a stream with the same format. Blank lines, comments starting with `#` and date-only placeholders are skipped. The calendar date must match MJD. Malformed measurement fields, unsupported flags, duplicate epochs and decreasing dates fail the load with a one-based line number. File errors and an empty series have separate codes. The compatibility loader `load_iers_finals` returns an empty series on error.

`sample_mjd_utc` preserves availability flags and marks the sample predicted if any contributing record has a prediction flag. Interpolation is linear between consecutive dates. It removes any leap step in UT1−UTC until the following midnight. A missing optional field at either endpoint makes the interpolated field unavailable. Outside coverage, inside a gap or at a nonfinite epoch, the query returns an empty optional. A single record covers only that instant.

`Record::orientation()` and the convenience `at_utc`, `at_jd_utc` and `at_mjd_utc` queries substitute zero for unavailable length of day and pole corrections. Inspect the sample first if that fallback or predicted data would be inappropriate.

## Time conventions and limits

UTC Julian dates and MJD use the fraction of the actual UTC day. A positive leap day has 86,401 seconds. Use the conversion functions for TT and UT1, which have uniform 86,400-second days. Use `valid_utc` for Gregorian dates in years 1–9999. Invalid calendar input yields a NaN date, and an invalid Julian date converts to a zero-initialized calendar value. Single-double Julian dates near 2000 have a spacing of about 40 microseconds.

The [TAI−UTC table](https://maia.usno.navy.mil/ser7/leapsec.dat) begins on 1972-01-01. TT conversion and the EOP reader reject earlier dates. The legacy integer offset lookup clamps earlier dates to 10 seconds. The last transition in the compiled table is 2017-01-01. Later dates assume 37 seconds until the table is updated. Check the current leap-second announcements before using future epochs. The two-digit years of this reader cover 1972–2099.

## Verification

[The frame tests](../tests/regression/test_time_coords.cpp) compare all nine elements of two rotations and one-way states against independently calculated ERFA results. They use the same rounded Julian dates in both implementations. For velocity the reference uses the difference of ERFA Earth rotation angles one second before and after the epoch, with fixed poles and a length-of-day adjustment. Analytic checks cover the WGS 84 axes and ENU basis. Synthetic fixed-width samples exercise mixed signs, missing values, bad dates, predictions, gaps and the 2016 leap second. These checks cover the stated approximations. They do not establish a mission-specific accuracy bound.
