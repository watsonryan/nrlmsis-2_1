/**
 * @file coordinates.hpp
 * @brief Coordinate transforms for ECI/ECEF, geodetic, and local ENU frames.
 * @author Watosn
 */
#pragma once

#include <array>
#include <cmath>

#include "msis21/time_transforms.hpp"

namespace msis21::coords {

struct Vec3 {
  double x{};
  double y{};
  double z{};
};

struct Mat3 {
  // Row-major storage.
  std::array<double, 9> v{};

  [[nodiscard]] double& operator()(const int r, const int c) { return v[static_cast<std::size_t>(r * 3 + c)]; }
  [[nodiscard]] double operator()(const int r, const int c) const { return v[static_cast<std::size_t>(r * 3 + c)]; }
};

struct Geodetic {
  double lat_rad{};
  double lon_rad{};
  double height_m{};
};

inline constexpr double kEarthRotationRateRadPerSec = 7.2921150e-5;
inline constexpr double kWgs84A = 6378137.0;
inline constexpr double kWgs84F = 1.0 / 298.257223563;
inline constexpr double kWgs84B = kWgs84A * (1.0 - kWgs84F);
inline constexpr double kWgs84E2 = (kWgs84A * kWgs84A - kWgs84B * kWgs84B) / (kWgs84A * kWgs84A);
inline constexpr double kWgs84Ep2 = (kWgs84A * kWgs84A - kWgs84B * kWgs84B) / (kWgs84B * kWgs84B);
inline constexpr double kArcsecToRad = 4.848136811095359935899141e-6;

[[nodiscard]] inline Vec3 operator+(const Vec3& a, const Vec3& b) {
  return Vec3{a.x + b.x, a.y + b.y, a.z + b.z};
}

[[nodiscard]] inline Vec3 operator-(const Vec3& a, const Vec3& b) {
  return Vec3{a.x - b.x, a.y - b.y, a.z - b.z};
}

[[nodiscard]] inline Vec3 operator*(const Vec3& a, const double s) {
  return Vec3{a.x * s, a.y * s, a.z * s};
}

[[nodiscard]] inline Vec3 cross(const Vec3& a, const Vec3& b) {
  return Vec3{
      a.y * b.z - a.z * b.y,
      a.z * b.x - a.x * b.z,
      a.x * b.y - a.y * b.x,
  };
}

[[nodiscard]] inline Mat3 mat_identity() {
  Mat3 m{};
  m(0, 0) = 1.0;
  m(1, 1) = 1.0;
  m(2, 2) = 1.0;
  return m;
}

[[nodiscard]] inline Mat3 mat_mul(const Mat3& a, const Mat3& b) {
  Mat3 c{};
  for (int r = 0; r < 3; ++r) {
    for (int col = 0; col < 3; ++col) {
      c(r, col) = a(r, 0) * b(0, col) + a(r, 1) * b(1, col) + a(r, 2) * b(2, col);
    }
  }
  return c;
}

[[nodiscard]] inline Vec3 mat_vec(const Mat3& m, const Vec3& x) {
  return Vec3{
      m(0, 0) * x.x + m(0, 1) * x.y + m(0, 2) * x.z,
      m(1, 0) * x.x + m(1, 1) * x.y + m(1, 2) * x.z,
      m(2, 0) * x.x + m(2, 1) * x.y + m(2, 2) * x.z,
  };
}

[[nodiscard]] inline Mat3 mat_transpose(const Mat3& m) {
  Mat3 t{};
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) {
      t(r, c) = m(c, r);
    }
  }
  return t;
}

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

[[nodiscard]] inline double norm(const Vec3& v) {
  return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

[[nodiscard]] inline Vec3 rotate_z(const Vec3& v, const double angle_rad) {
  const double c = std::cos(angle_rad);
  const double s = std::sin(angle_rad);
  return Vec3{
      c * v.x + s * v.y,
      -s * v.x + c * v.y,
      v.z,
  };
}

struct EarthOrientation {
  // Earth orientation parameters:
  // xp, yp  [rad]  polar motion
  // dut1    [s]    UT1-UTC
  // lod     [s]    excess length-of-day
  // dX, dY  [rad]  CIP corrections (optional)
  double xp_rad{};
  double yp_rad{};
  double dut1_s{};
  double lod_s{};
  double dX_rad{};
  double dY_rad{};
};

struct CelestialIntermediatePole {
  // CIP X,Y and CIO locator s in radians.
  // For full-accuracy transforms, source from IERS conventions product.
  double x_rad{};
  double y_rad{};
  double s_rad{};
};

struct RotationWithDerivative {
  Mat3 r{};
  Mat3 dr{};
};

[[nodiscard]] inline Vec3 ecef_from_geodetic(const Geodetic& geod) {
  const double sin_lat = std::sin(geod.lat_rad);
  const double cos_lat = std::cos(geod.lat_rad);
  const double sin_lon = std::sin(geod.lon_rad);
  const double cos_lon = std::cos(geod.lon_rad);
  const double n = kWgs84A / std::sqrt(1.0 - kWgs84E2 * sin_lat * sin_lat);

  return Vec3{
      (n + geod.height_m) * cos_lat * cos_lon,
      (n + geod.height_m) * cos_lat * sin_lon,
      (n * (1.0 - kWgs84E2) + geod.height_m) * sin_lat,
  };
}

[[nodiscard]] inline Geodetic geodetic_from_ecef(const Vec3& ecef) {
  const double p = std::hypot(ecef.x, ecef.y);
  if (p < 1e-12) {
    const double lat = (ecef.z >= 0.0) ? 0.5 * time::kTwoPi : -0.5 * time::kTwoPi;
    return Geodetic{lat, 0.0, std::abs(ecef.z) - kWgs84B};
  }

  const double theta = std::atan2(ecef.z * kWgs84A, p * kWgs84B);
  const double sin_theta = std::sin(theta);
  const double cos_theta = std::cos(theta);
  double lat = std::atan2(
      ecef.z + kWgs84Ep2 * kWgs84B * sin_theta * sin_theta * sin_theta,
      p - kWgs84E2 * kWgs84A * cos_theta * cos_theta * cos_theta);
  const double lon = std::atan2(ecef.y, ecef.x);

  // One-to-few iteration Bowring refinement gives millimeter-class accuracy.
  for (int i = 0; i < 5; ++i) {
    const double sin_lat = std::sin(lat);
    const double n = kWgs84A / std::sqrt(1.0 - kWgs84E2 * sin_lat * sin_lat);
    const double h = p / std::cos(lat) - n;
    const double lat_next = std::atan2(ecef.z, p * (1.0 - kWgs84E2 * n / (n + h)));
    if (std::abs(lat_next - lat) < 1e-15) {
      lat = lat_next;
      break;
    }
    lat = lat_next;
  }

  const double sin_lat = std::sin(lat);
  const double n = kWgs84A / std::sqrt(1.0 - kWgs84E2 * sin_lat * sin_lat);
  const double height = p / std::cos(lat) - n;
  return Geodetic{lat, lon, height};
}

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

[[nodiscard]] inline Vec3 eci_to_ecef_position(const Vec3& r_eci, const double jd_ut1, const double jd_tt) {
  const double theta = time::gmst_rad(jd_ut1, jd_tt);
  return rotate_z(r_eci, theta);
}

[[nodiscard]] inline Vec3 ecef_to_eci_position(const Vec3& r_ecef, const double jd_ut1, const double jd_tt) {
  const double theta = time::gmst_rad(jd_ut1, jd_tt);
  return rotate_z(r_ecef, -theta);
}

[[nodiscard]] inline Vec3 eci_to_ecef_velocity(
    const Vec3& r_eci,
    const Vec3& v_eci,
    const double jd_ut1,
    const double jd_tt) {
  const Vec3 r_ecef = eci_to_ecef_position(r_eci, jd_ut1, jd_tt);
  const Vec3 v_rot = rotate_z(v_eci, time::gmst_rad(jd_ut1, jd_tt));
  const Vec3 omega_ecef{0.0, 0.0, kEarthRotationRateRadPerSec};
  return v_rot - cross(omega_ecef, r_ecef);
}

[[nodiscard]] inline Vec3 ecef_to_eci_velocity(
    const Vec3& r_ecef,
    const Vec3& v_ecef,
    const double jd_ut1,
    const double jd_tt) {
  const Vec3 omega_ecef{0.0, 0.0, kEarthRotationRateRadPerSec};
  const Vec3 corrected = v_ecef + cross(omega_ecef, r_ecef);
  return rotate_z(corrected, -time::gmst_rad(jd_ut1, jd_tt));
}

[[nodiscard]] inline double tio_locator_sp_rad(const double jd_tt) {
  const double t = (jd_tt - time::kJ2000Jd) / 36525.0;
  // IERS 2010: s' ~= -47 micro-arcseconds * T.
  return -47e-6 * kArcsecToRad * t;
}

[[nodiscard]] inline Mat3 c2i_from_xys(const CelestialIntermediatePole& cip) {
  // Equivalent to SOFA iauC2ixys formulation via R3-R2-R3 sequence.
  const double x = cip.x_rad;
  const double y = cip.y_rad;
  const double r2 = x * x + y * y;
  const double e = (r2 > 0.0) ? std::atan2(y, x) : 0.0;
  const double d = std::atan(std::sqrt(r2 / std::max(1e-30, 1.0 - r2)));
  return mat_mul(rot_z(e), mat_mul(rot_y(d), rot_z(-(e + cip.s_rad))));
}

[[nodiscard]] inline Mat3 polar_motion_matrix(const EarthOrientation& eop, const double sp_rad) {
  return mat_mul(rot_z(sp_rad), mat_mul(rot_y(-eop.xp_rad), rot_x(-eop.yp_rad)));
}

[[nodiscard]] inline Mat3 gcrf_to_itrf_matrix(
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  const double jd_ut1 = jd_utc + eop.dut1_s / time::kSecondsPerDay;
  CelestialIntermediatePole corrected = cip;
  corrected.x_rad += eop.dX_rad;
  corrected.y_rad += eop.dY_rad;
  const Mat3 rc2i = c2i_from_xys(corrected);      // GCRF -> CIRS
  const Mat3 r3era = rot_z(time::earth_rotation_angle_rad(jd_ut1));  // CIRS -> TIRS
  const Mat3 rpom = polar_motion_matrix(eop, tio_locator_sp_rad(jd_tt));  // TIRS -> ITRF
  return mat_mul(rpom, mat_mul(r3era, rc2i));
}

[[nodiscard]] inline RotationWithDerivative gcrf_to_itrf_rotation_with_derivative(
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  const double jd_ut1 = jd_utc + eop.dut1_s / time::kSecondsPerDay;
  CelestialIntermediatePole corrected = cip;
  corrected.x_rad += eop.dX_rad;
  corrected.y_rad += eop.dY_rad;

  const Mat3 rc2i = c2i_from_xys(corrected);  // GCRF -> CIRS
  const double era = time::earth_rotation_angle_rad(jd_ut1);
  const Mat3 r3era = rot_z(era);  // CIRS -> TIRS
  const Mat3 rpom = polar_motion_matrix(eop, tio_locator_sp_rad(jd_tt));  // TIRS -> ITRF

  // dR3/dt = omega * S * R3, where S = [[0,1,0],[-1,0,0],[0,0,0]]
  const double omega = kEarthRotationRateRadPerSec / (1.0 + eop.lod_s / 86400.0);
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

[[nodiscard]] inline Vec3 gcrf_to_itrf_position(
    const Vec3& r_gcrf,
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  return mat_vec(gcrf_to_itrf_matrix(jd_utc, jd_tt, cip, eop), r_gcrf);
}

[[nodiscard]] inline Vec3 itrf_to_gcrf_position(
    const Vec3& r_itrf,
    const double jd_utc,
    const double jd_tt,
    const CelestialIntermediatePole& cip,
    const EarthOrientation& eop) {
  return mat_vec(mat_transpose(gcrf_to_itrf_matrix(jd_utc, jd_tt, cip, eop)), r_itrf);
}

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
