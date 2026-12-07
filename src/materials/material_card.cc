#include <fem/materials/material_card.h>

#include <fem/io/json.h>

#include <charconv>
#include <cmath>
#include <cstdlib>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>

namespace fem {

namespace {

std::string_view trim(std::string_view text) {
  const auto is_space = [](char c) {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r';
  };
  while (!text.empty() && is_space(text.front())) {
    text.remove_prefix(1);
  }
  while (!text.empty() && is_space(text.back())) {
    text.remove_suffix(1);
  }
  return text;
}

/// Canonical spelling of a unit: whitespace and exponent markers are removed,
/// "·" and "." become "*", and the micro sign becomes "u".
std::string normalize_unit(std::string_view unit) {
  std::string result;
  result.reserve(unit.size());
  for (std::size_t i = 0; i < unit.size(); ++i) {
    const unsigned char c = static_cast<unsigned char>(unit[i]);
    if (c == ' ' || c == '\t' || c == '^') {
      continue;
    }
    if (c == '.') {
      result += '*';
      continue;
    }
    if (c == 0xC2 && i + 1 < unit.size()) {
      const unsigned char next = static_cast<unsigned char>(unit[i + 1]);
      if (next == 0xB7) { // UTF-8 middle dot
        result += '*';
        ++i;
        continue;
      }
      if (next == 0xB5) { // UTF-8 micro sign
        result += 'u';
        ++i;
        continue;
      }
    }
    result += static_cast<char>(c);
  }
  return result;
}

struct UnitInfo {
  QuantityKind kind;
  double factor; ///< Multiplier to the SI unit of @c kind.
};

const std::map<std::string, UnitInfo, std::less<>> &unit_table() {
  static const std::map<std::string, UnitInfo, std::less<>> table = {
      // dimensionless
      {"", {QuantityKind::dimensionless, 1.0}},
      {"-", {QuantityKind::dimensionless, 1.0}},
      {"1", {QuantityKind::dimensionless, 1.0}},

      // length -> m
      {"m", {QuantityKind::length, 1.0}},
      {"mm", {QuantityKind::length, 1e-3}},
      {"cm", {QuantityKind::length, 1e-2}},
      {"um", {QuantityKind::length, 1e-6}},
      {"nm", {QuantityKind::length, 1e-9}},
      {"in", {QuantityKind::length, 0.0254}},
      {"ft", {QuantityKind::length, 0.3048}},

      // mass -> kg
      {"kg", {QuantityKind::mass, 1.0}},
      {"g", {QuantityKind::mass, 1e-3}},
      {"mg", {QuantityKind::mass, 1e-6}},
      {"t", {QuantityKind::mass, 1e3}},
      {"lb", {QuantityKind::mass, 0.45359237}},

      // time -> s
      {"s", {QuantityKind::time, 1.0}},
      {"ms", {QuantityKind::time, 1e-3}},
      {"min", {QuantityKind::time, 60.0}},
      {"h", {QuantityKind::time, 3600.0}},

      // force -> N
      {"N", {QuantityKind::force, 1.0}},
      {"kN", {QuantityKind::force, 1e3}},
      {"MN", {QuantityKind::force, 1e6}},
      {"lbf", {QuantityKind::force, 4.4482216152605}},

      // pressure -> Pa
      {"Pa", {QuantityKind::pressure, 1.0}},
      {"kPa", {QuantityKind::pressure, 1e3}},
      {"MPa", {QuantityKind::pressure, 1e6}},
      {"GPa", {QuantityKind::pressure, 1e9}},
      {"bar", {QuantityKind::pressure, 1e5}},
      {"mbar", {QuantityKind::pressure, 1e2}},
      {"psi", {QuantityKind::pressure, 6894.757293168}},
      {"ksi", {QuantityKind::pressure, 6.894757293168e6}},

      // density -> kg/m3
      {"kg/m3", {QuantityKind::density, 1.0}},
      {"g/cm3", {QuantityKind::density, 1e3}},
      {"kg/dm3", {QuantityKind::density, 1e3}},
      {"t/m3", {QuantityKind::density, 1e3}},

      // thermal conductivity -> W/m/K
      {"W/m/K", {QuantityKind::thermal_conductivity, 1.0}},
      {"W/mK", {QuantityKind::thermal_conductivity, 1.0}},
      {"W/(m*K)", {QuantityKind::thermal_conductivity, 1.0}},

      // specific heat -> J/kg/K
      {"J/kg/K", {QuantityKind::specific_heat, 1.0}},
      {"J/kgK", {QuantityKind::specific_heat, 1.0}},
      {"J/(kg*K)", {QuantityKind::specific_heat, 1.0}},

      // dynamic viscosity -> Pa s
      {"Pa*s", {QuantityKind::viscosity, 1.0}},
      {"Pas", {QuantityKind::viscosity, 1.0}},
      {"cP", {QuantityKind::viscosity, 1e-3}},
      {"mPas", {QuantityKind::viscosity, 1e-3}},

      // permittivity -> F/m
      {"F/m", {QuantityKind::permittivity, 1.0}},
      {"pF/m", {QuantityKind::permittivity, 1e-12}},
      {"nF/m", {QuantityKind::permittivity, 1e-9}},
      {"uF/m", {QuantityKind::permittivity, 1e-6}},

      // permeability -> H/m
      {"H/m", {QuantityKind::permeability, 1.0}},
      {"nH/m", {QuantityKind::permeability, 1e-9}},
      {"uH/m", {QuantityKind::permeability, 1e-6}},
      {"mH/m", {QuantityKind::permeability, 1e-3}},

      // electric conductivity -> S/m
      {"S/m", {QuantityKind::electric_conductivity, 1.0}},
      {"kS/m", {QuantityKind::electric_conductivity, 1e3}},
      {"MS/m", {QuantityKind::electric_conductivity, 1e6}},
      {"S/cm", {QuantityKind::electric_conductivity, 1e2}},
      {"mS/cm", {QuantityKind::electric_conductivity, 1e-1}},
  };
  return table;
}

struct PropertySpec {
  QuantityKind kind;
  bool strictly_positive = false; ///< Density and Young's modulus.
  bool poisson_ratio = false;      ///< Bounded to (-1, 0.5).
};

const std::map<std::string, PropertySpec, std::less<>> &property_table() {
  static const std::map<std::string, PropertySpec, std::less<>> table = {
      {"density", {QuantityKind::density, true, false}},
      {"young_modulus", {QuantityKind::pressure, true, false}},
      {"poisson_ratio", {QuantityKind::dimensionless, false, true}},
      {"thermal_conductivity", {QuantityKind::thermal_conductivity}},
      {"specific_heat", {QuantityKind::specific_heat}},
      {"dynamic_viscosity", {QuantityKind::viscosity}},
      {"relative_permittivity", {QuantityKind::dimensionless}},
      {"relative_permeability", {QuantityKind::dimensionless}},
      {"electric_conductivity", {QuantityKind::electric_conductivity}},
  };
  return table;
}

const PropertySpec &require_property(std::string_view property) {
  const auto &table = property_table();
  const auto it = table.find(property);
  if (it == table.end()) {
    throw std::runtime_error("unknown material property \"" + std::string(property) + "\"");
  }
  return it->second;
}

std::string escape_json(const std::string &value) {
  std::string result;
  result.reserve(value.size());
  for (const char c : value) {
    switch (c) {
    case '"':
      result += "\\\"";
      break;
    case '\\':
      result += "\\\\";
      break;
    case '\b':
      result += "\\b";
      break;
    case '\f':
      result += "\\f";
      break;
    case '\n':
      result += "\\n";
      break;
    case '\r':
      result += "\\r";
      break;
    case '\t':
      result += "\\t";
      break;
    default:
      result += c;
      break;
    }
  }
  return result;
}

std::string format_number(double value) {
  char buffer[64];
  const auto result = std::to_chars(buffer, buffer + sizeof(buffer), value);
  if (result.ec != std::errc{}) {
    throw std::runtime_error("cannot format material value");
  }
  return std::string(buffer, result.ptr);
}

} // namespace

const char *si_unit(QuantityKind kind) {
  switch (kind) {
  case QuantityKind::dimensionless:
    return "-";
  case QuantityKind::length:
    return "m";
  case QuantityKind::mass:
    return "kg";
  case QuantityKind::time:
    return "s";
  case QuantityKind::force:
    return "N";
  case QuantityKind::pressure:
    return "Pa";
  case QuantityKind::density:
    return "kg/m3";
  case QuantityKind::thermal_conductivity:
    return "W/m/K";
  case QuantityKind::specific_heat:
    return "J/kg/K";
  case QuantityKind::viscosity:
    return "Pa s";
  case QuantityKind::permittivity:
    return "F/m";
  case QuantityKind::permeability:
    return "H/m";
  case QuantityKind::electric_conductivity:
    return "S/m";
  }
  return "-";
}

Quantity parse_quantity(std::string_view text) {
  const std::string_view trimmed = trim(text);
  if (trimmed.empty()) {
    throw std::runtime_error("empty quantity");
  }

  const std::string literal(trimmed);
  const char *begin = literal.c_str();
  char *end = nullptr;
  const double value = std::strtod(begin, &end);
  if (end == begin) {
    throw std::runtime_error("missing numeric value in quantity \"" + literal + "\"");
  }
  return {value, std::string(trim(std::string_view(end)))};
}

double to_si(const Quantity &quantity, QuantityKind kind) {
  const auto &table = unit_table();
  const std::string unit = normalize_unit(quantity.unit);
  const auto it = table.find(unit);
  if (it == table.end()) {
    throw std::runtime_error("unknown unit \"" + quantity.unit + "\"");
  }
  if (it->second.kind != kind) {
    throw std::runtime_error("unit \"" + quantity.unit + "\" does not measure " +
                             std::string(si_unit(kind)));
  }
  return quantity.value * it->second.factor;
}

MaterialCard::MaterialCard(std::string name) : name_(std::move(name)) {}

void MaterialCard::set(std::string_view property, std::string_view quantity) {
  const PropertySpec &spec = require_property(property);
  properties_[std::string(property)] = to_si(parse_quantity(quantity), spec.kind);
}

std::optional<double> MaterialCard::get(std::string_view property) const {
  require_property(property);
  const auto it = properties_.find(property);
  if (it == properties_.end()) {
    return std::nullopt;
  }
  return it->second;
}

bool MaterialCard::has(std::string_view property) const {
  return properties_.find(property) != properties_.end();
}

bool MaterialCard::validate(std::ostream &error) const {
  if (name_.empty()) {
    error << "material name is empty\n";
    return false;
  }

  const auto &table = property_table();
  for (const auto &[property, value] : properties_) {
    const auto it = table.find(property);
    if (it == table.end()) {
      error << "material '" << name_ << "' has unknown property '" << property << "'\n";
      return false;
    }
    if (!std::isfinite(value)) {
      error << "material '" << name_ << "' property '" << property << "' is not finite\n";
      return false;
    }

    const PropertySpec &spec = it->second;
    if (spec.poisson_ratio) {
      if (!(value > -1.0 && value < 0.5)) {
        error << "material '" << name_ << "' Poisson ratio " << value
              << " is outside (-1, 0.5)\n";
        return false;
      }
    } else if (spec.strictly_positive) {
      if (!(value > 0.0)) {
        error << "material '" << name_ << "' property '" << property
              << "' must be positive\n";
        return false;
      }
    } else if (value < 0.0) {
      error << "material '" << name_ << "' property '" << property
            << "' must be non-negative\n";
      return false;
    }
  }
  return true;
}

std::string MaterialCard::to_json() const {
  std::ostringstream out;
  out << "{\"name\": \"" << escape_json(name_) << "\", \"properties\": {";
  bool first = true;
  for (const auto &[property, value] : properties_) {
    if (!first) {
      out << ", ";
    }
    first = false;
    out << '"' << escape_json(property) << "\": " << format_number(value);
  }
  out << "}}";
  return out.str();
}

MaterialCard MaterialCard::from_json(std::string_view text) {
  using detail::JsonValue;

  const JsonValue document = detail::JsonParser(text).parse_document();
  if (document.type != JsonValue::Type::Object) {
    throw std::runtime_error("material JSON: the top-level value must be an object");
  }

  MaterialCard card;
  const JsonValue *name = detail::find_member(document, "name");
  if (name == nullptr) {
    throw std::runtime_error("material JSON: missing field 'name'");
  }
  if (name->type != JsonValue::Type::String) {
    throw std::runtime_error("material JSON: field 'name' must be a string");
  }
  card.name_ = name->string_value;

  for (const auto &[key, value] : document.object) {
    (void)value;
    if (key != "name" && key != "properties") {
      throw std::runtime_error("material JSON: unknown field '" + key + "'");
    }
  }

  if (const JsonValue *properties = detail::find_member(document, "properties")) {
    if (properties->type != JsonValue::Type::Object) {
      throw std::runtime_error("material JSON: field 'properties' must be an object");
    }
    for (const auto &[property, value] : properties->object) {
      (void)require_property(property);
      if (value.type == JsonValue::Type::Number) {
        card.properties_[property] = value.number_value;
      } else if (value.type == JsonValue::Type::String) {
        card.set(property, value.string_value);
      } else {
        throw std::runtime_error("material JSON: property '" + property +
                                 "' must be a number or a string");
      }
    }
  }

  std::ostringstream error;
  if (!card.validate(error)) {
    std::string reason = error.str();
    while (!reason.empty() && (reason.back() == '\n' || reason.back() == ' ')) {
      reason.pop_back();
    }
    throw std::runtime_error("material JSON: invalid material: " + reason);
  }
  return card;
}

} // namespace fem
