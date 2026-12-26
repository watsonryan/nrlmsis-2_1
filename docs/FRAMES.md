# Cartesian inputs

NRLMSIS takes geodetic latitude, east longitude and ellipsoidal height. The atmospheric library builds without a frame dependency. Version 0.3 removes the experimental `msis21::frames` target and its headers.

## WGS84 conversion

For Earth-fixed positions in meters, add Astrotrajectory 0.5 to the application.

```cmake
find_package(msis21 0.3 CONFIG REQUIRED COMPONENTS core)
find_package(astrotrajectory 0.5 CONFIG REQUIRED COMPONENTS geodesy)
target_link_libraries(app PRIVATE msis21::msis21 astrotrajectory::geodesy)
```

```cpp
#include <astrotrajectory/geodesy.hpp>
#include <msis21/model.hpp>
#include <cmath>

bool set_position(msis21::Query& query, const astrotrajectory::geodesy::Vec3& ecef_m) {
  namespace geo = astrotrajectory::geodesy;
  const auto site = geo::geodetic_from_ecef(ecef_m);
  if (!std::isfinite(site.height_m)) return false;
  query.latitude_deg = site.lat_rad / geo::radians_per_degree;
  query.longitude_deg = site.lon_rad / geo::radians_per_degree;
  query.altitude_km = site.height_m * 1e-3;
  return true;
}
```

The exact poles use longitude zero. At the Earth's center the conversion returns NaNs. For winds, rotate east, north and up components with `ecef_from_enu_vector`. Position helpers also translate the site origin.

## Time and orientation

For inertial states, transform to a terrestrial frame before computing latitude and height. Use `astrotrajectory::time` for UTC labels and exact epochs, `astrotrajectory::orientation` for pole and rotation calculations, and `astrotrajectory::earth` for trajectory transforms. Check Earth orientation coverage and prediction policy in the application. The low-level Unix time helpers cannot represent a leap second as a separate UTC label.

For finals2000A data, `astrotrajectory::orientation::eop::Series::load` returns a checked result with the failing line number. Use `sample_strict_at_utc_seconds` for a one-day maximum gap. Check `has_lod` and `has_cip_offsets` if the application needs those corrections. Missing endpoint fields enter interpolation as zero.

For the IAU 2006 sidereal angle, pass split UT1 and TT dates to `astrotrajectory::orientation::sofa::gmst06`. The UTC-only approximation in `gmst_rad_from_jd_utc` uses a different model. Use measured Earth orientation data for GCRF to ITRF conversion.

The [Astroforces adapter](ASTROFORCES.md) handles WGS84 and weather mapping for drag calculations.
