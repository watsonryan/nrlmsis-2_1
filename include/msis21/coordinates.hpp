/**
 * @file coordinates.hpp
 * @brief WGS 84, local horizon and celestial-to-terrestrial frame transformations.
 * @author Watson
 */
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "msis21/constants.hpp"
#include "msis21/time_transforms.hpp"

/** @brief Column-vector transformations with passive rotations and row-major matrices. */
namespace msis21::coords {

/** @brief Cartesian column vector in the frame and units of its caller. */
struct Vec3 {
  double x{};  ///< First component.
  double y{};  ///< Second component.
  double z{};  ///< Third component.
};

/** @brief Three-by-three matrix with zero-based row and column indices. */
struct Mat3 {
  std::array<double, 9> v{};  ///< Nine matrix elements stored in row-major order.

  /**
   * @brief Access a matrix element without bounds checking.
   * @param r Row in the range 0 through 2.
   * @param c Column in the range 0 through 2.
   * @return Mutable reference to the selected element.
   */
  [[nodiscard]] double& operator()(const int r, const int c) { return v[static_cast<std::size_t>(r * 3 + c)]; }

  /**
   * @brief Read a matrix element without bounds checking.
   * @param r Row in the range 0 through 2.
   * @param c Column in the range 0 through 2.
   * @return Value at the given row and column.
   */
  [[nodiscard]] double operator()(const int r, const int c) const { return v[static_cast<std::size_t>(r * 3 + c)]; }
};

/** @brief WGS 84 coordinates measured relative to the reference ellipsoid. */
struct Geodetic {
  double lat_rad{};   ///< Geodetic latitude in radians, positive north.
  double lon_rad{};   ///< Longitude in radians, positive east from Greenwich.
  double height_m{};  ///< Height above the ellipsoid in metres along the local normal.
};

// Compatibility aliases for the values in msis21::constants.
/** @brief Nominal Earth angular velocity in radians per second. */
inline constexpr double kEarthRotationRateRadPerSec = constants::kEarthRotationRateRadPerSec;
/** @brief WGS 84 semi-major axis in metres. */
inline constexpr double kWgs84A = constants::kWgs84A;
/** @brief Dimensionless flattening of the WGS 84 ellipsoid. */
inline constexpr double kWgs84F = constants::kWgs84F;
/** @brief WGS 84 semi-minor axis in metres. */
inline constexpr double kWgs84B = constants::kWgs84B;
/** @brief Squared first eccentricity of the WGS 84 ellipsoid. */
inline constexpr double kWgs84E2 = constants::kWgs84E2;
/** @brief Squared second eccentricity of the WGS 84 ellipsoid. */
inline constexpr double kWgs84Ep2 = constants::kWgs84Ep2;
/** @brief Radians per arcsecond. */
inline constexpr double kArcsecToRad = constants::kArcsecToRad;

/**
 * @brief Add Cartesian components.
 * @param a First vector.
 * @param b Second vector in the same frame and units.
 * @return Vector sum in the input frame.
 */
[[nodiscard]] inline Vec3 operator+(const Vec3& a, const Vec3& b) {
  return Vec3{a.x + b.x, a.y + b.y, a.z + b.z};
}

/**
 * @brief Subtract Cartesian components.
 * @param a First vector.
 * @param b Second vector in the same frame and units.
 * @return First vector minus the second.
 */
[[nodiscard]] inline Vec3 operator-(const Vec3& a, const Vec3& b) {
  return Vec3{a.x - b.x, a.y - b.y, a.z - b.z};
}

/**
 * @brief Scale each component of a vector.
 * @param a Input vector.
 * @param s Scale factor.
 * @return Scaled vector.
 */
[[nodiscard]] inline Vec3 operator*(const Vec3& a, const double s) {
  return Vec3{a.x * s, a.y * s, a.z * s};
}

/**
 * @brief Compute the right-handed cross product.
 * @param a First vector.
 * @param b Second vector in the same frame.
 * @return Vector perpendicular to both operands, or zero for parallel inputs.
 */
[[nodiscard]] inline Vec3 cross(const Vec3& a, const Vec3& b) {
  return Vec3{
      a.y * b.z - a.z * b.y,
      a.z * b.x - a.x * b.z,
      a.x * b.y - a.y * b.x,
  };
}

/**
 * @brief Construct the identity transformation.
 * @return Unit diagonal matrix with zero off-diagonal elements.
 */
[[nodiscard]] inline Mat3 mat_identity() {
  Mat3 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = 1.0;
  return m;
}

/**
 * @brief Compose two transformations of column vectors.
 * @param a Left matrix.
 * @param b Right matrix.
 * @return Product a times b, applying b first.
 */
[[nodiscard]] inline Mat3 mat_mul(const Mat3& a, const Mat3& b) {
  Mat3 c{};
  for (int r = 0; r < 3; ++r) {
    for (int col = 0; col < 3; ++col) {
      c(r, col) = a(r, 0) * b(0, col) + a(r, 1) * b(1, col) + a(r, 2) * b(2, col);
    }
  }
  return c;
}

/**
 * @brief Apply a matrix to a column vector.
 * @param m Transformation matrix.
 * @param x Input vector.
 * @return Transformed column vector.
 */
[[nodiscard]] inline Vec3 mat_vec(const Mat3& m, const Vec3& x) {
  return Vec3{
      m(0, 0) * x.x + m(0, 1) * x.y + m(0, 2) * x.z,
      m(1, 0) * x.x + m(1, 1) * x.y + m(1, 2) * x.z,
      m(2, 0) * x.x + m(2, 1) * x.y + m(2, 2) * x.z,
  };
}

/**
 * @brief Exchange matrix rows and columns.
 * @param m Input matrix.
 * @return Transpose, also the inverse for an orthogonal matrix.
 */
[[nodiscard]] inline Mat3 mat_transpose(const Mat3& m) {
  Mat3 t{};
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) {
      t(r, c) = m(c, r);
    }
  }
  return t;
}

/**
 * @brief Build a passive rotation about the x axis.
 * @param a Right-handed rotation of the axes in radians.
 * @return Matrix mapping column vectors into the rotated axes.
 */
[[nodiscard]] inline Mat3 rot_x(const double a) {
  Mat3 m = mat_identity();
  const double ca = std::cos(a);
  const double sa = std::sin(a);
  m(1, 1) = ca;
  m(1, 2) = sa;
  m(2, 1) = -sa;
  m(2, 2) = ca;
  return m;
}

/**
 * @brief Build a passive rotation about the y axis.
 * @param a Right-handed rotation of the axes in radians.
 * @return Matrix mapping column vectors into the rotated axes.
 */
[[nodiscard]] inline Mat3 rot_y(const double a) {
  Mat3 m = mat_identity();
  const double ca = std::cos(a);
  const double sa = std::sin(a);
  m(0, 0) = ca;
  m(0, 2) = -sa;
  m(2, 0) = sa;
  m(2, 2) = ca;
  return m;
}

/**
 * @brief Build a passive rotation about the z axis.
 * @param a Right-handed rotation of the axes in radians.
 * @return Matrix mapping column vectors into the rotated axes.
 */
[[nodiscard]] inline Mat3 rot_z(const double a) {
  Mat3 m = mat_identity();
  const double ca = std::cos(a);
  const double sa = std::sin(a);
  m(0, 0) = ca;
  m(0, 1) = sa;
  m(1, 0) = -sa;
  m(1, 1) = ca;
  return m;
}

/**
 * @brief Compute the Euclidean norm.
 * @param v Cartesian vector.
 * @return Magnitude in the same units as the input components.
 */
[[nodiscard]] inline double norm(const Vec3& v) {
  return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

/**
 * @brief Apply a passive rotation about the z axis.
 * @param v Input column vector.
 * @param angle_rad Right-handed rotation of the axes in radians.
 * @return Vector in the rotated axes, with its z component unchanged.
 */
[[nodiscard]] inline Vec3 rotate_z(const Vec3& v, const double angle_rad) {
  const double c = std::cos(angle_rad);
  const double s = std::sin(angle_rad);
  return Vec3{
      c * v.x + s * v.y,
      -s * v.x + c * v.y,
      v.z,
  };
}

/** @brief Orientation parameters at one UTC epoch. Unspecified corrections default to zero. */
struct EarthOrientation {
  double xp_rad{};  ///< Polar motion x coordinate in radians.
  double yp_rad{};  ///< Polar motion y coordinate in radians.
  double dut1_s{};  ///< UT1 minus UTC in seconds.
  double lod_s{};   ///< Excess length of day over 86,400 SI seconds, in seconds.
  double dX_rad{};  ///< Correction to the celestial intermediate pole X coordinate in radians.
  double dY_rad{};  ///< Correction to the celestial intermediate pole Y coordinate in radians.
};

/** @brief Celestial intermediate pole (CIP) and origin (CIO) at one epoch. */
struct CelestialIntermediatePole {
  double x_rad{};  ///< CIP X component in the geocentric celestial frame, in radians.
  double y_rad{};  ///< CIP Y component in the geocentric celestial frame, in radians.
  double s_rad{};  ///< CIO locator s in radians.
};

/** @brief Rotation and its approximate derivative with respect to elapsed seconds. */
struct RotationWithDerivative {
  Mat3 r{};   ///< Dimensionless rotation from the source to the destination frame.
  Mat3 dr{};  ///< Rotation derivative in inverse seconds, with poles and locators held fixed.
};

/**
 * @brief Convert WGS 84 geodetic coordinates to Earth-centred, Earth-fixed (ECEF) axes.
 * @param geod Latitude and longitude in radians and ellipsoidal height in metres.
 * @return ECEF position in metres.
 */
[[nodiscard]] inline Vec3 ecef_from_geodetic(const Geodetic& geod) {
  const double sin_lat = std::sin(geod.lat_rad);
  const double cos_lat = std::cos(geod.lat_rad);
  const double sin_lon = std::sin(geod.lon_rad);
  const double cos_lon = std::cos(geod.lon_rad);
  const double n = constants::kWgs84A / std::sqrt(1.0 - constants::kWgs84E2 * sin_lat * sin_lat);

  return Vec3{
      (n + geod.height_m) * cos_lat * cos_lon,
      (n + geod.height_m) * cos_lat * sin_lon,
      (n * (1.0 - constants::kWgs84E2) + geod.height_m) * sin_lat,
  };
}

/**
 * @brief Recover WGS 84 latitude, longitude and ellipsoidal height from ECEF.
 * @param ecef ECEF position in metres near or above Earth's surface.
 * @return Angles in radians and height in metres. Exact poles use longitude zero.
 * The Earth centre and nonfinite inputs produce three NaNs.
 */
[[nodiscard]] inline Geodetic geodetic_from_ecef(const Vec3& ecef) {
  const double p = std::hypot(ecef.x, ecef.y);
  if (!std::isfinite(p) || !std::isfinite(ecef.z) || (p == 0. && ecef.z == 0.)) {
    constexpr double invalid = std::numeric_limits<double>::quiet_NaN();
    return {invalid, invalid, invalid};
  }
  if (p == 0.) {
    const double lat = std::copysign(0.5 * constants::kPi, ecef.z);
    return Geodetic{lat, 0.0, std::abs(ecef.z) - constants::kWgs84B};
  }

  const double theta = std::atan2(ecef.z * constants::kWgs84A, p * constants::kWgs84B);
  const double sin_theta = std::sin(theta);
  const double cos_theta = std::cos(theta);
  double lat = std::atan2(
      ecef.z + constants::kWgs84Ep2 * constants::kWgs84B * sin_theta * sin_theta * sin_theta,
      p - constants::kWgs84E2 * constants::kWgs84A * cos_theta * cos_theta * cos_theta);
  const double lon = std::atan2(ecef.y, ecef.x);

  // One-to-few iteration Bowring refinement gives millimeter-class accuracy.
  for (int i = 0; i < 5; ++i) {
    const double sin_lat = std::sin(lat);
    const double n = constants::kWgs84A / std::sqrt(1.0 - constants::kWgs84E2 * sin_lat * sin_lat);
    const double lat_next = std::atan2(ecef.z + constants::kWgs84E2 * n * sin_lat, p);
    if (std::abs(lat_next - lat) < 1e-15) {
      lat = lat_next;
      break;
    }
    lat = lat_next;
  }

  const double sin_lat = std::sin(lat);
  // Project onto the ellipsoid normal to avoid dividing by cos(lat) near a pole.
  const double height = p * std::cos(lat) + ecef.z * sin_lat -
                        constants::kWgs84A * std::sqrt(1.0 - constants::kWgs84E2 * sin_lat * sin_lat);
  return Geodetic{lat, lon, height};
}

/**
 * @brief Resolve an ECEF displacement in the local east, north and up (ENU) basis.
 * @param ecef_delta Target ECEF position minus the local origin.
 * @param lat_rad Geodetic latitude of the local origin in radians.
 * @param lon_rad East-positive longitude of the local origin in radians.
 * @return East, north and up displacements in the original length units.
 */
[[nodiscard]] inline Vec3 enu_from_ecef_delta(const Vec3& ecef_delta, const double lat_rad, const double lon_rad) {
  const double sin_lat = std::sin(lat_rad);
  const double cos_lat = std::cos(lat_rad);
  const double sin_lon = std::sin(lon_rad);
  const double cos_lon = std::cos(lon_rad);

  return Vec3{
      -sin_lon * ecef_delta.x + cos_lon * ecef_delta.y,
      -sin_lat * cos_lon * ecef_delta.x - sin_lat * sin_lon * ecef_delta.y + cos_lat * ecef_delta.z,
      cos_lat * cos_lon * ecef_delta.x + cos_lat * sin_lon * ecef_delta.y + sin_lat * ecef_delta.z,
  };
}

/**
 * @brief Rotate a local displacement back into ECEF coordinates.
 * @param enu East, north and up displacements from the local origin.
 * @param lat_rad Geodetic latitude of the local origin in radians.
 * @param lon_rad East-positive longitude of the local origin in radians.
 * @return ECEF displacement in the original length units, ready to add to the local origin.
 */
[[nodiscard]] inline Vec3 ecef_delta_from_enu(const Vec3& enu, const double lat_rad, const double lon_rad) {
  const double sin_lat = std::sin(lat_rad);
  const double cos_lat = std::cos(lat_rad);
  const double sin_lon = std::sin(lon_rad);
  const double cos_lon = std::cos(lon_rad);

  return Vec3{
      -sin_lon * enu.x - sin_lat * cos_lon * enu.y + cos_lat * cos_lon * enu.z,
      cos_lon * enu.x - sin_lat * sin_lon * enu.y + cos_lat * sin_lon * enu.z,
      cos_lat * enu.y + sin_lat * enu.z,
  };
}

/**
 * @brief Rotate a position using Greenwich mean sidereal time alone.
 * @param r_eci Position in the mean-of-date inertial frame in metres.
 * @param jd_ut1 UT1 Julian date.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @return Approximate Earth-fixed position in metres.
 */
[[nodiscard]] inline Vec3 eci_to_ecef_position(const Vec3& r_eci, const double jd_ut1, const double jd_tt) {
  const double theta = time::gmst_rad(jd_ut1, jd_tt);
  return rotate_z(r_eci, theta);
}

/**
 * @brief Rotate a position using Greenwich mean sidereal time alone.
 * @param r_ecef Position in the Earth-fixed frame in metres.
 * @param jd_ut1 UT1 Julian date.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @return Approximate mean-of-date inertial position in metres.
 */
[[nodiscard]] inline Vec3 ecef_to_eci_position(const Vec3& r_ecef, const double jd_ut1, const double jd_tt) {
  const double theta = time::gmst_rad(jd_ut1, jd_tt);
  return rotate_z(r_ecef, -theta);
}

/**
 * @brief Transform a velocity using GMST and the nominal Earth spin rate.
 * @param r_eci Position in the mean-of-date inertial frame in metres.
 * @param v_eci Velocity in the mean-of-date inertial frame in metres per second.
 * @param jd_ut1 UT1 Julian date.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @return Approximate Earth-fixed velocity in metres per second.
 */
[[nodiscard]] inline Vec3 eci_to_ecef_velocity(
    const Vec3& r_eci,
    const Vec3& v_eci,
    const double jd_ut1,
    const double jd_tt) {
  const Vec3 r_ecef = eci_to_ecef_position(r_eci, jd_ut1, jd_tt);
  const Vec3 v_rot = rotate_z(v_eci, time::gmst_rad(jd_ut1, jd_tt));
  const Vec3 omega_ecef{0.0, 0.0, constants::kEarthRotationRateRadPerSec};
  return v_rot - cross(omega_ecef, r_ecef);
}

/**
 * @brief Transform a velocity using GMST and the nominal Earth spin rate.
 * @param r_ecef Position in the Earth-fixed frame in metres.
 * @param v_ecef Velocity in the Earth-fixed frame in metres per second.
 * @param jd_ut1 UT1 Julian date.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @return Approximate mean-of-date inertial velocity in metres per second.
 */
[[nodiscard]] inline Vec3 ecef_to_eci_velocity(
    const Vec3& r_ecef,
    const Vec3& v_ecef,
    const double jd_ut1,
    const double jd_tt) {
  const Vec3 omega_ecef{0.0, 0.0, constants::kEarthRotationRateRadPerSec};
  const Vec3 corrected = v_ecef + cross(omega_ecef, r_ecef);
  return rotate_z(corrected, -time::gmst_rad(jd_ut1, jd_tt));
}

/**
 * @brief Estimate the terrestrial intermediate origin (TIO) locator.
 * @param jd_tt Terrestrial time Julian date.
 * @return Locator s-prime in radians using the linear IERS approximation.
 */
[[nodiscard]] inline double tio_locator_sp_rad(const double jd_tt) {
  const double t = (jd_tt - constants::kJ2000Jd) / 36525.0;
  // IERS 2010: s' ~= -47 micro-arcseconds * T.
  return -47e-6 * constants::kArcsecToRad * t;
}

/**
 * @brief Construct the celestial-to-intermediate rotation from X, Y and s.
 * @param cip Pole coordinates with any desired corrections already applied and the CIO locator.
 * @return Matrix mapping GCRF vectors into the celestial intermediate reference system.
 */
[[nodiscard]] inline Mat3 c2i_from_xys(const CelestialIntermediatePole& cip) {
  // Equivalent to SOFA iauC2ixys formulation via R3-R2-R3 sequence.
  const double x = cip.x_rad;
  const double y = cip.y_rad;
  const double r2 = x * x + y * y;
  const double e = (r2 > 0.0) ? std::atan2(y, x) : 0.0;
  const double d = std::atan(std::sqrt(r2 / std::max(1e-30, 1.0 - r2)));
  return mat_mul(rot_z(-(e + cip.s_rad)), mat_mul(rot_y(d), rot_z(e)));
}

/**
 * @brief Combine polar motion with the terrestrial intermediate origin locator.
 * @param eop Earth orientation at the epoch. Only xp and yp are used.
 * @param sp_rad TIO locator s-prime in radians.
 * @return Matrix mapping terrestrial intermediate coordinates into the ITRF.
 */
[[nodiscard]] inline Mat3 polar_motion_matrix(const EarthOrientation& eop, const double sp_rad) {
  return mat_mul(rot_x(-eop.yp_rad), mat_mul(rot_y(-eop.xp_rad), rot_z(sp_rad)));
}

/**
 * @brief Compose the celestial, Earth rotation and polar motion matrices.
 * @param jd_utc UTC quasi-Julian date using the actual day length.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @param cip Modelled pole and CIO locator before applying the observed offsets.
 * @param eop Earth orientation parameters at the same epoch, including any pole offsets.
 * @return Rotation from the geocentric celestial frame (GCRF) to the terrestrial frame (ITRF).
 */
[[nodiscard]] inline Mat3 gcrf_to_itrf_matrix(
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  const double jd_ut1 = time::jd_ut1_from_jd_utc(jd_utc, eop.dut1_s);
  CelestialIntermediatePole corrected = cip;
  corrected.x_rad += eop.dX_rad;
  corrected.y_rad += eop.dY_rad;
  const Mat3 rc2i = c2i_from_xys(corrected);      // GCRF -> CIRS
  const Mat3 r3era = rot_z(time::earth_rotation_angle_rad(jd_ut1));  // CIRS -> TIRS
  const Mat3 rpom = polar_motion_matrix(eop, tio_locator_sp_rad(jd_tt));  // TIRS -> ITRF
  return mat_mul(rpom, mat_mul(r3era, rc2i));
}

/**
 * @brief Compute the GCRF to ITRF rotation and its spin contribution to velocity.
 * @param jd_utc UTC quasi-Julian date using the actual day length.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @param cip Modelled pole and CIO locator before applying the observed offsets.
 * @param eop Earth orientation parameters at the same epoch, including any pole offsets.
 * @return Rotation and its derivative per second. The rate includes excess length of day
 * and holds the celestial and terrestrial poles and locators fixed.
 */
[[nodiscard]] inline RotationWithDerivative gcrf_to_itrf_rotation_with_derivative(
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  const double jd_ut1 = time::jd_ut1_from_jd_utc(jd_utc, eop.dut1_s);
  CelestialIntermediatePole corrected = cip;
  corrected.x_rad += eop.dX_rad;
  corrected.y_rad += eop.dY_rad;

  const Mat3 rc2i = c2i_from_xys(corrected);  // GCRF -> CIRS
  const double era = time::earth_rotation_angle_rad(jd_ut1);
  const Mat3 r3era = rot_z(era);  // CIRS -> TIRS
  const Mat3 rpom = polar_motion_matrix(eop, tio_locator_sp_rad(jd_tt));  // TIRS -> ITRF

  // dR3/dt = omega * S * R3, where S = [[0,1,0],[-1,0,0],[0,0,0]]
  // Differentiate the ERA expression with the celestial and terrestrial poles held fixed.
  constexpr double nominal_rate = constants::kTwoPi * 1.00273781191135448 / constants::kSecondsPerDay;
  const double omega = nominal_rate / (1.0 + eop.lod_s / constants::kSecondsPerDay);
  Mat3 s{};
  s(0, 1) = 1.0;
  s(1, 0) = -1.0;
  const Mat3 dr3era = mat_mul(s, r3era);
  Mat3 dr3era_scaled{};
  for (int i = 0; i < 9; ++i) {
    dr3era_scaled.v[static_cast<std::size_t>(i)] = omega * dr3era.v[static_cast<std::size_t>(i)];
  }

  RotationWithDerivative out{};
  out.r = mat_mul(rpom, mat_mul(r3era, rc2i));
  out.dr = mat_mul(rpom, mat_mul(dr3era_scaled, rc2i));
  return out;
}

/**
 * @brief Transform a position from GCRF to ITRF.
 * @param r_gcrf GCRF position in metres.
 * @param jd_utc UTC quasi-Julian date using the actual day length.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @param cip Modelled pole and CIO locator before applying the observed offsets.
 * @param eop Earth orientation parameters at the same epoch, including any pole offsets.
 * @return ITRF position in metres.
 */
[[nodiscard]] inline Vec3 gcrf_to_itrf_position(
    const Vec3& r_gcrf,
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  return mat_vec(gcrf_to_itrf_matrix(jd_utc, jd_tt, cip, eop), r_gcrf);
}

/**
 * @brief Transform a position from ITRF to GCRF.
 * @param r_itrf ITRF position in metres.
 * @param jd_utc UTC quasi-Julian date using the actual day length.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @param cip Modelled pole and CIO locator before applying the observed offsets.
 * @param eop Earth orientation parameters at the same epoch, including any pole offsets.
 * @return GCRF position in metres.
 */
[[nodiscard]] inline Vec3 itrf_to_gcrf_position(
    const Vec3& r_itrf,
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  return mat_vec(mat_transpose(gcrf_to_itrf_matrix(jd_utc, jd_tt, cip, eop)), r_itrf);
}

/**
 * @brief Transform a velocity from GCRF to ITRF with a length-of-day correction.
 * @param r_gcrf GCRF position in metres.
 * @param v_gcrf GCRF velocity in metres per second.
 * @param jd_utc UTC quasi-Julian date using the actual day length.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @param cip Modelled pole and CIO locator before applying the observed offsets.
 * @param eop Earth orientation parameters at the same epoch, including any pole offsets.
 * @return ITRF velocity in metres per second with pole and locator rates neglected.
 */
[[nodiscard]] inline Vec3 gcrf_to_itrf_velocity(
    const Vec3& r_gcrf,
    const Vec3& v_gcrf,
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  const RotationWithDerivative rd = gcrf_to_itrf_rotation_with_derivative(jd_utc, jd_tt, cip, eop);
  return mat_vec(rd.r, v_gcrf) + mat_vec(rd.dr, r_gcrf);
}

/**
 * @brief Transform a velocity from ITRF to GCRF with a length-of-day correction.
 * @param r_itrf ITRF position in metres.
 * @param v_itrf ITRF velocity in metres per second.
 * @param jd_utc UTC quasi-Julian date using the actual day length.
 * @param jd_tt Terrestrial time Julian date at the same instant.
 * @param cip Modelled pole and CIO locator before applying the observed offsets.
 * @param eop Earth orientation parameters at the same epoch, including any pole offsets.
 * @return GCRF velocity in metres per second with pole and locator rates neglected.
 */
[[nodiscard]] inline Vec3 itrf_to_gcrf_velocity(
    const Vec3& r_itrf,
    const Vec3& v_itrf,
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  const RotationWithDerivative rd = gcrf_to_itrf_rotation_with_derivative(jd_utc, jd_tt, cip, eop);
  const Mat3 rt = mat_transpose(rd.r);
  const Vec3 r_gcrf = mat_vec(rt, r_itrf);
  const Vec3 correction = mat_vec(rd.dr, r_gcrf);
  return mat_vec(rt, v_itrf - correction);
}

}  // namespace msis21::coords
