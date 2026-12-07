#pragma once

#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <ostream>
#include <string>
#include <string_view>
#include <utility>

namespace fem {

/// Physical dimension of a quantity.
///
/// The enumerators cover the property families a material card can store and
/// the unit conversions solver backends need.
enum class QuantityKind {
  dimensionless,
  length,
  mass,
  time,
  force,
  pressure,
  density,
  thermal_conductivity,
  specific_heat,
  viscosity,
  permittivity,
  permeability,
  electric_conductivity,
};

/// A numeric value together with the unit it was written in, e.g. {210, "GPa"}.
struct Quantity {
  double value = 0.0;
  std::string unit;

  bool operator==(const Quantity &) const = default;
};

/// The SI unit symbol of @p kind, e.g. "Pa" for pressure and "-" for a
/// dimensionless quantity.
const char *si_unit(QuantityKind kind);

/// Parses "<number> [unit]" such as "210 GPa", "7.85 g/cm3" or "0.3".
///
/// A missing unit means dimensionless. The unit is kept as written; use
/// to_si() to convert it.
///
/// @throws std::runtime_error when no number can be read.
Quantity parse_quantity(std::string_view text);

/// Converts @p quantity to the SI unit of @p kind.
///
/// Common engineering spellings are accepted, for example "GPa", "MPa" and
/// "psi" for pressure, "g/cm3" for density or "W/m/K" for thermal
/// conductivity.
///
/// @throws std::runtime_error when the unit is unknown or measures a different
///         kind (for example "GPa" for a length).
double to_si(const Quantity &quantity, QuantityKind kind);

/// One named material with optional, SI-normalised properties.
///
/// The workbench hands material values to solver backends as strings, but
/// backends need numbers in one unit system. A card parses whatever the user
/// typed ("210 GPa", "7.85 g/cm3") and stores SI values, so every backend sees
/// the same numbers. The supported properties are:
///
/// | property              | SI unit |
/// |-----------------------|---------|
/// | density               | kg/m3   |
/// | young_modulus         | Pa      |
/// | poisson_ratio         | -       |
/// | thermal_conductivity  | W/m/K   |
/// | specific_heat         | J/kg/K  |
/// | dynamic_viscosity     | Pa s    |
/// | relative_permittivity | -       |
/// | relative_permeability | -       |
/// | electric_conductivity | S/m     |
///
/// JSON form (numbers are SI values, strings carry an explicit unit):
/// @code{.json}
/// {"name": "Steel", "properties": {"density": 7850, "young_modulus": "210 GPa"}}
/// @endcode
class MaterialCard {
public:
  MaterialCard() = default;
  explicit MaterialCard(std::string name);

  const std::string &name() const { return name_; }
  void set_name(std::string name) { name_ = std::move(name); }

  /// Parses @p quantity, converts it to SI and stores it under @p property.
  ///
  /// @throws std::runtime_error for an unknown property, an unknown unit or a
  ///         unit that does not measure the property.
  void set(std::string_view property, std::string_view quantity);

  /// Returns the SI value of @p property, or std::nullopt when it is unset.
  ///
  /// @throws std::runtime_error for an unknown property name.
  std::optional<double> get(std::string_view property) const;

  /// Returns true when @p property is known and has a value.
  bool has(std::string_view property) const;

  /// Number of properties that have a value.
  std::size_t size() const { return properties_.size(); }

  /// Checks the card before it is handed to a backend.
  ///
  /// Rejects an empty name, unknown properties, non-finite values, a Poisson
  /// ratio outside (-1, 0.5), a non-positive density or Young's modulus, and
  /// negative values for the remaining properties. Unknown units are rejected
  /// when a value enters the card (see set() and from_json()). On failure,
  /// writes a human-readable reason to @p error.
  bool validate(std::ostream &error) const;

  /// Serialises the card to a JSON object. Values are written in SI units.
  std::string to_json() const;

  /// Parses a card from JSON text produced by to_json().
  ///
  /// Property values may be numbers (already SI) or strings with an explicit
  /// unit ("210 GPa"). An unknown property, an unknown unit or a card that
  /// fails validate() is rejected.
  ///
  /// @throws std::runtime_error when the text is malformed or the card invalid.
  static MaterialCard from_json(std::string_view text);

private:
  std::string name_;
  std::map<std::string, double, std::less<>> properties_;
};

} // namespace fem
