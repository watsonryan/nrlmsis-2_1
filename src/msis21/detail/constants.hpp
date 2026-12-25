/**
 * @file constants.hpp
 * @brief Physical constants, spectral layout and spline tables for NRLMSIS 2.1.
 * @note Modified 2026-12-25 to share the missing-density sentinel with the public API.
 * @author Watson
 */
#pragma once

#include "msis21/types.hpp"
#include <array>
#include <cstddef>

namespace msis21::detail {

/** @brief Half a revolution in radians. */
inline constexpr double kPi = 3.1415926535897932384626433832795;
/** @brief Radians per degree of latitude or longitude. */
inline constexpr double kDeg2Rad = kPi / 180.0;
/** @brief Seasonal phase in radians per day on the model's fixed 365-day cycle. */
inline constexpr double kDoy2Rad = 2.0 * kPi / 365.0;
/** @brief Diurnal phase in radians per hour of local solar time. */
inline constexpr double kLst2Rad = kPi / 12.0;

/** @brief Row count of a coefficient column, including reserved terms. */
inline constexpr std::size_t kMaxBasisFunctions = 512;
/** @brief Total columns in the NRLMSIS 2.1 temperature and species fits. */
inline constexpr std::size_t kParmColumnCount = 131;
/** @brief Last temperature knot index before the two extra integration knots. */
inline constexpr int kNd = 27;
/** @brief Order of the cubic reciprocal-temperature spline. */
inline constexpr int kSplineOrder = 4;
/** @brief Last zero-based coefficient index for the temperature spline and its integrals. */
inline constexpr int kNl = kNd - kSplineOrder;
/** @brief Last knot index in the lower atomic oxygen fit. */
inline constexpr int kNdO1 = 13;
/** @brief Free atomic oxygen coefficients before imposing value and slope continuity. */
inline constexpr int kNsplO1 = kNdO1 - 5;
/** @brief Last knot index in the lower nitric oxide fit. */
inline constexpr int kNdNo = 13;
/** @brief Free nitric oxide coefficients before imposing value and slope continuity. */
inline constexpr int kNsplNo = kNdNo - 5;
/** @brief Spline index below which the reference model assumes fully mixed air. */
inline constexpr int kIzfmx = 13;
/** @brief First cubic coefficient contributing to temperature at 70 km. */
inline constexpr int kIzfx = 14;
/** @brief First cubic coefficient contributing to temperature at 85 km. */
inline constexpr int kIzax = 17;
/** @brief Coefficient column for the exospheric temperature. */
inline constexpr int kItex = kNl;
/** @brief Coefficient column for the temperature gradient at the Bates base. */
inline constexpr int kItgb0 = kNl - 1;
/** @brief Coefficient column for the temperature at the Bates base. */
inline constexpr int kItb0 = kNl - 2;
/** @brief Upper boundary of fully mixed air in geopotential kilometres. */
inline constexpr double kZetaF = 70.0;
/** @brief Atomic oxygen reference height in geopotential kilometres. */
inline constexpr double kZetaA = 85.0;
/** @brief Join between the temperature spline and Bates profile in geopotential kilometres. */
inline constexpr double kZetaB = 122.5;
/** @brief Boltzmann constant in J/K. */
inline constexpr double kKb = 1.380649e-23;
/** @brief Avogadro constant in mol⁻¹. */
inline constexpr double kNa = 6.02214076e23;
/** @brief Standard gravity in m/s² used to define geopotential height. */
inline constexpr double kG0 = 9.80665;
/** @brief Hydrostatic factor in K/(kg km) for heights expressed in kilometres. */
inline constexpr double kG0DivKb = kG0 / kKb * 1.0e3;
/** @brief Mean mass per particle of fully mixed air in kilograms. */
inline constexpr double kMbar = 28.96546 / (1.0e3 * kNa);
/** @brief Hydrostatic factor for the well-mixed gas in K/km. */
inline constexpr double kMbarG0DivKb = kMbar * kG0 / kKb * 1.0e3;
// Legacy Fortran defines lnP0 without kind suffix, so it is rounded to default
// REAL(4) before promotion in DBLE mode. Keep that exact value for parity.
/** @brief Natural logarithm of the reference pressure at zero geopotential height in pascals. */
inline constexpr double kLnP0 = 11.515613555908203;
/** @brief Effective temperature of anomalous oxygen in kelvin. */
inline constexpr double kToa = 4000.0;
/** @brief Scale height of anomalous oxygen in geopotential kilometres. */
inline constexpr double kHoa =
    (kKb * kToa) / ((16.0 / (1.0e3 * kNa)) * kG0) * 1.0e-3;
/** @brief Sentinel for unavailable number densities, preserved across unit conversions. */
inline constexpr double kDmissing = kMissingDensity;
/** @brief Particle masses in kilograms indexed by NRL species ID minus one. Slot zero is unused. */
inline constexpr std::array<double, 10> kSpecMass = {
    0.0,
    28.0134 / (1.0e3 * kNa),
    31.9988 / (1.0e3 * kNa),
    (31.9988 / 2.0) / (1.0e3 * kNa),
    4.0 / (1.0e3 * kNa),
    1.0 / (1.0e3 * kNa),
    39.948 / (1.0e3 * kNa),
    (28.0134 / 2.0) / (1.0e3 * kNa),
    (31.9988 / 2.0) / (1.0e3 * kNa),
    ((28.0134 + 31.9988) / 2.0) / (1.0e3 * kNa)};

/**
 * @brief Natural log of the mixed-region volume fractions for N₂, O₂, He and Ar, with unused
 *   slots zero.
 */
inline constexpr std::array<double, 10> kLnVmr = {
    0.0,
    -0.24737477036295383,   // log(0.780848)
    -1.563556737177912,     // log(0.209390)
    0.0,
    -12.166851932376892,    // log(5.2e-6)
    0.0,
    -4.674305924822954,     // log(0.009332)
    0.0,
    0.0,
    0.0};
/** @brief Last zero-based row used by the linear part of each fit. */
inline constexpr int kMbf = 383;
/** @brief Highest degree of the latitude polynomials. */
inline constexpr int kMaxLegendreDegree = 6;
/** @brief Highest latitude degree of the zonal mean and its seasonal variations. */
inline constexpr int kAmaxN = 6;
/** @brief Highest seasonal harmonic in the zonal mean. */
inline constexpr int kAmaxS = 2;
/** @brief Highest harmonic of local solar time in the migrating tides. */
inline constexpr int kTmaxL = 3;
/** @brief Highest latitude degree of the migrating tides. */
inline constexpr int kTmaxN = 6;
/** @brief Highest seasonal harmonic modulating the migrating tides. */
inline constexpr int kTmaxS = 2;
/** @brief Highest zonal wavenumber of the stationary planetary waves. */
inline constexpr int kPmaxM = 2;
/** @brief Highest latitude degree of the stationary planetary waves. */
inline constexpr int kPmaxN = 6;
/** @brief Highest seasonal harmonic modulating stationary planetary waves. */
inline constexpr int kPmaxS = 2;
/** @brief Number of linear basis terms formed from F10.7 departures and their products. */
inline constexpr int kNsfx = 5;
/** @brief Number of flux drivers reserved for nonlinear solar modulation. */
inline constexpr int kNsfxMod = 5;
/** @brief Combined size of the daily and storm-time geomagnetic parameter blocks. */
inline constexpr int kNmag = 54;
/** @brief Number of coefficients for the universal-time response. */
inline constexpr int kNut = 12;
/** @brief First row of the time-independent zonal terms. */
inline constexpr int kCtimeInd = 0;
/** @brief First row of the annual and semiannual zonal terms. */
inline constexpr int kCintAnn = kCtimeInd + (kAmaxN + 1);
/** @brief First row of the migrating tide terms. */
inline constexpr int kCtide = kCintAnn + ((kAmaxN + 1) * 2 * kAmaxS);
/** @brief First row of the stationary planetary wave terms. */
inline constexpr int kCspw =
    kCtide + (4 * kTmaxS + 2) * (kTmaxL * (kTmaxN + 1) - (kTmaxL * (kTmaxL + 1)) / 2);
/** @brief First row of the linear solar flux terms. */
inline constexpr int kCsfx =
    kCspw + (4 * kPmaxS + 2) * (kPmaxM * (kPmaxN + 1) - (kPmaxM * (kPmaxM + 1)) / 2);
/** @brief First row of the solar zenith and additional flux interaction terms. */
inline constexpr int kCextra = kCsfx + kNsfx;
/** @brief First row reserved for nonlinear forcing. */
inline constexpr int kCnonLin = kMbf + 1;
/** @brief First row of the nonlinear solar modulation block. */
inline constexpr int kCsfxMod = kCnonLin;
/** @brief First row of the daily and storm-time geomagnetic block. */
inline constexpr int kCmag = kCsfxMod + kNsfxMod;
/** @brief First row of the universal-time block. */
inline constexpr int kCut = kCmag + kNmag;
/** @brief Baseline for the 81-day mean F10.7 departure in solar flux units. */
inline constexpr double kSfluxAvgReference = 150.0;

/**
 * @brief Mean F10.7 in solar flux units above which the extra quadratic term follows its
 *   tangent.
 */
inline constexpr double kSfluxAvgQuadCutoff = 150.0;
/** @brief Midpoint of the chemical scale-height taper in geopotential kilometres. */
inline constexpr double kZetagamma = 100.0;
/** @brief Inverse width of the chemical scale-height taper in km⁻¹. */
inline constexpr double kHgamma = 1.0 / 30.0;
/** @brief Temperature knots in geopotential kilometres, extended for two spline integrations. */
inline constexpr std::array<double, 30> kNodesTN = {
    -15.0, -10.0, -5.0, 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0,
    35.0,  40.0,  45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0,
    85.0,  92.5,  102.5, 112.5, 122.5, 132.5, 142.5, 152.5, 162.5, 172.5};
/** @brief Atomic oxygen log-density knots in geopotential kilometres for the 50–85 km fit. */
inline constexpr std::array<double, 14> kNodesO1 = {
    35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 92.5, 102.5, 112.5};
/** @brief Nitric oxide log-density knots in geopotential kilometres. Samples start at 72.5 km. */
inline constexpr std::array<double, 14> kNodesNO = {
    47.5, 55.0, 62.5, 70.0, 77.5, 85.0, 92.5, 100.0, 107.5, 115.0, 122.5, 130.0, 137.5, 145.0};
/** @brief Cubic basis weights for reciprocal temperature at 85 km. */
inline constexpr std::array<double, 3> kS4zetaA = {
    0.257142857142857, 0.653968253968254, 0.088888888888889};
/** @brief Derivatives of the cubic basis weights at 85 km in km⁻¹. */
inline constexpr std::array<double, 3> kWghtAxdz = {
    -0.102857142857, 0.0495238095238, 0.053333333333};
/** @brief Cubic basis weights for reciprocal temperature at 70 km. */
inline constexpr std::array<double, 3> kS4zetaF = {
    0.166666666666667, 0.666666666666667, 0.166666666666667};
/** @brief First-integral spline weights at the zero-height pressure reference. */
inline constexpr std::array<double, 3> kS5zeta0 = {
    0.458333333333333, 0.458333333333333, 0.041666666666667};
/** @brief First-integral spline weights at the Bates join. */
inline constexpr std::array<double, 4> kS5zetaB = {
    0.041666666666667, 0.458333333333333, 0.458333333333333, 0.041666666666667};
/** @brief First-integral spline weights at 85 km. */
inline constexpr std::array<double, 4> kS5zetaA = {
    0.085714285714286, 0.587590187590188, 0.313020313020313, 0.013675213675214};
/** @brief First-integral spline weights at 70 km. */
inline constexpr std::array<double, 4> kS5zetaF = {
    0.041666666666667, 0.458333333333333, 0.458333333333333, 0.041666666666667};
/** @brief Second-integral spline weights at the Bates join. */
inline constexpr std::array<double, 5> kS6zetaB = {
    0.008771929824561, 0.216228070175439, 0.55, 0.216666666666667, 0.008333333333333};
/** @brief Second-integral spline weights at 85 km. */
inline constexpr std::array<double, 5> kS6zetaA = {
    0.023376623376623, 0.378732378732379, 0.500743700743701, 0.095538448479625,
    0.001608848667672};
/** @brief Value and slope weights for the last free atomic oxygen coefficient at 85 km. */
inline constexpr std::array<double, 2> kC1o1Adj = {
    2.5714285714285701e-01, -1.0285714268684400e-01};
/** @brief Inverse two-by-two system matching the atomic oxygen log density and slope at 85 km. */
inline constexpr std::array<double, 4> kC1o1 = {
    1.7500000000000000e+00, -2.9166665734050610e+00, -1.6249999000768520e+00, 2.1458332647194382e+01};
/** @brief Value and slope weights for the last free nitric oxide coefficient at 122.5 km. */
inline constexpr std::array<double, 2> kC1noAdj = {
    1.6666666666666701e-01, -6.6666666666667005e-02};
/** @brief Inverse two-by-two system matching the nitric oxide log density and slope at 122.5 km. */
inline constexpr std::array<double, 4> kC1no = {
    1.5000000000000000e+00, -3.7500000000000000e+00, 0.0000000000000000e+00, 1.5000000000000000e+01};
/** @brief Chemical scale-height taper at the atomic oxygen join. */
inline constexpr double kHRfactO1ref = 2.6894142136999510e-01;
/** @brief Dimensionless derivative factor for the tapered chemical correction at 85 km. */
inline constexpr double kDHRfactO1ref = 6.4365636569180902e+00;
/** @brief Chemical scale-height taper at the nitric oxide join. */
inline constexpr double kHRfactNOref = 8.1757447619364365e-01;
/** @brief Dimensionless derivative factor for the tapered chemical correction at 122.5 km. */
inline constexpr double kDHRfactNOref = 8.8843491992578505e-01;

}  // namespace msis21::detail
