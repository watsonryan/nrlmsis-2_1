/**
 * @file output.hpp
 * @brief SI accessors for temperature, mass density and available species.
 * @author Watson
 */
#pragma once

#include "msis21/types.hpp"
#include <optional>

namespace msis21 {

/** @brief Neutral species reported by the NRLMSIS 2.1 model. */
enum class Species {
  /** @brief Helium atoms (He). */
  Helium,
  /** @brief Neutral atomic oxygen (O). */
  AtomicOxygen,
  /** @brief Nitrogen molecules (N₂). */
  MolecularNitrogen,
  /** @brief Oxygen molecules (O₂). */
  MolecularOxygen,
  /** @brief Argon atoms (Ar). */
  Argon,
  /** @brief Hydrogen atoms (H). */
  Hydrogen,
  /** @brief Neutral atomic nitrogen (N). */
  AtomicNitrogen,
  /** @brief Anomalous oxygen (O*), included in total mass. */
  AnomalousOxygen,
  /** @brief Nitric oxide (NO), excluded from total mass. */
  NitricOxide
};

/** @brief Atmospheric state in SI units for one successfully evaluated point. */
class Sample {
public:
  /**
   * @brief Convert total mass density to SI units.
   * @return Mass in kg/m³ including available anomalous oxygen and excluding NO.
   */
  [[nodiscard]] constexpr double mass_density_kg_m3() const noexcept { return output_.rho * 1e3; }
  /**
   * @brief Read the local neutral temperature.
   * @return Temperature in kelvin at the sample height.
   */
  [[nodiscard]] constexpr double temperature_k() const noexcept { return output_.t; }
  /**
   * @brief Read a species concentration without scaling the missing-value marker.
   * @param species Neutral constituent to look up.
   * @return Number per m³, or an empty optional when the species is absent
   * at this altitude or the identifier is unknown.
   */
  [[nodiscard]] constexpr std::optional<double> number_density_m3(Species species) const noexcept {
    double value = kMissingDensity;
    switch (species) {
    case Species::Helium:
      value = output_.he;
      break;
    case Species::AtomicOxygen:
      value = output_.o;
      break;
    case Species::MolecularNitrogen:
      value = output_.n2;
      break;
    case Species::MolecularOxygen:
      value = output_.o2;
      break;
    case Species::Argon:
      value = output_.ar;
      break;
    case Species::Hydrogen:
      value = output_.h;
      break;
    case Species::AtomicNitrogen:
      value = output_.n;
      break;
    case Species::AnomalousOxygen:
      value = output_.o_anom;
      break;
    case Species::NitricOxide:
      value = output_.no;
      break;
    }
    if (value == kMissingDensity)
      return std::nullopt;
    return value * 1e6;
  }

  /** @brief Reserve space in a batch output buffer. Read only successful rows. */
  Sample() = default;

private:
  /** @brief Construct a sample after a successful point or batch evaluation. */
  friend class Model;
  /** @brief Construct a sample after evaluating a prepared profile at one height. */
  friend class Profile;
  /**
   * @brief Wrap the validated CGS result produced by the shared kernel.
   * @param output Successful legacy output at one point.
   */
  explicit Sample(const Output &output) noexcept : output_(output) {}
  /** @brief Unscaled kernel values retained for lossless availability checks. */
  Output output_{};
};

} // namespace msis21
