#include <fem/materials/material_card.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

bool near(double actual, double expected) {
  const double scale = std::max({1.0, std::abs(actual), std::abs(expected)});
  return std::abs(actual - expected) <= 1e-12 * scale;
}

void check_throws(const std::function<void()> &action, const char *what) {
  try {
    action();
  } catch (const std::runtime_error &) {
    return;
  }
  std::cerr << "FAIL: " << what << " (no exception was thrown)\n";
  ++failures;
}

void check_invalid(const fem::MaterialCard &card, const char *what) {
  std::ostringstream error;
  check(!card.validate(error), what);
  check(!error.str().empty(), "a validation failure explains the reason");
}

} // namespace

int main() {
  using fem::MaterialCard;
  using fem::parse_quantity;
  using fem::QuantityKind;
  using fem::to_si;

  // --- quantities ---------------------------------------------------------
  const auto stress = parse_quantity("210 GPa");
  check(near(stress.value, 210.0), "the number before the unit is parsed");
  check(stress.unit == "GPa", "the unit is kept as written");
  check(near(to_si(stress, QuantityKind::pressure), 210e9), "GPa converts to Pa");

  check(near(to_si(parse_quantity("7.85 g/cm3"), QuantityKind::density), 7850.0),
        "g/cm3 converts to kg/m3");
  check(near(to_si(parse_quantity("500 mm"), QuantityKind::length), 0.5),
        "mm converts to m");
  check(near(to_si(parse_quantity("0.3"), QuantityKind::dimensionless), 0.3),
        "a bare number is dimensionless");
  check(near(to_si(parse_quantity("2.5 W/m/K"), QuantityKind::thermal_conductivity), 2.5),
        "thermal conductivity accepts W/m/K");

  check_throws([] { (void)parse_quantity("GPa"); }, "a missing number is rejected");
  check_throws([] { (void)to_si(parse_quantity("10 furlongs"), QuantityKind::length); },
               "an unknown unit is rejected");
  check_throws([] { (void)to_si(parse_quantity("210 GPa"), QuantityKind::length); },
               "a unit of the wrong dimension is rejected");

  // --- material card ------------------------------------------------------
  MaterialCard steel("Steel");
  steel.set("density", "7.85 g/cm3");
  steel.set("young_modulus", "210 GPa");
  steel.set("poisson_ratio", "0.3");

  std::ostringstream error;
  check(steel.validate(error), "a valid card is accepted");
  check(steel.has("density"), "a set property is present");
  check(!steel.has("specific_heat"), "an unset property is absent");
  check(steel.size() == 3, "the card counts its properties");
  check(steel.get("young_modulus").has_value() &&
            near(*steel.get("young_modulus"), 210e9),
        "the Young modulus is stored in Pa");
  check(!steel.get("specific_heat").has_value(), "an unset property has no value");

  check_throws([&] { steel.set("hardness", "10"); }, "an unknown property is rejected");
  check_throws([&] { steel.set("density", "10 furlongs"); },
               "an unknown unit is rejected by set");
  check_throws([&] { (void)steel.get("hardness"); }, "get rejects an unknown property");

  MaterialCard rubber("Rubber");
  rubber.set("poisson_ratio", "0.6");
  check_invalid(rubber, "a Poisson ratio above 0.5 is rejected");
  rubber.set("poisson_ratio", "0.5");
  check_invalid(rubber, "a Poisson ratio of exactly 0.5 is rejected");
  rubber.set("poisson_ratio", "-1");
  check_invalid(rubber, "a Poisson ratio of exactly -1 is rejected");
  rubber.set("poisson_ratio", "0.49");
  std::ostringstream ratio_error;
  check(rubber.validate(ratio_error), "a Poisson ratio in (-1, 0.5) is accepted");

  MaterialCard unnamed;
  check_invalid(unnamed, "an empty material name is rejected");

  MaterialCard heavy("Heavy");
  heavy.set("density", "-1 kg/m3");
  check_invalid(heavy, "a negative density is rejected");
  heavy.set("density", "0 kg/m3");
  check_invalid(heavy, "a zero density is rejected");

  MaterialCard conductor("Conductor");
  conductor.set("electric_conductivity", "-1 S/m");
  check_invalid(conductor, "a negative conductivity is rejected");

  // --- JSON ---------------------------------------------------------------
  const std::string json = steel.to_json();
  const MaterialCard restored = MaterialCard::from_json(json);
  check(restored.name() == "Steel", "the name round-trips");
  check(restored.size() == steel.size(), "all properties round-trip");
  for (const char *property : {"density", "young_modulus", "poisson_ratio"}) {
    check(restored.has(property), "a property is present after the round-trip");
    check(restored.get(property).has_value() && steel.get(property).has_value() &&
              near(*restored.get(property), *steel.get(property)),
          "a property value round-trips");
  }

  const MaterialCard aluminium = MaterialCard::from_json(
      R"({"name": "Aluminium", "properties": {"young_modulus": "70 GPa", "density": 2700}})");
  check(aluminium.get("young_modulus").has_value() &&
            near(*aluminium.get("young_modulus"), 70e9),
        "JSON string values are converted to SI");
  check(aluminium.get("density").has_value() && near(*aluminium.get("density"), 2700.0),
        "JSON numbers are taken as SI");

  check_throws([] { (void)MaterialCard::from_json(R"({"properties": {}})"); },
               "a missing material name is rejected");
  check_throws(
      [] {
        (void)MaterialCard::from_json(R"({"name": "X", "properties": {"hardness": 3}})");
      },
      "an unknown property in JSON is rejected");
  check_throws(
      [] {
        (void)MaterialCard::from_json(
            R"({"name": "X", "properties": {"density": "1 furlong"}})");
      },
      "an unknown unit in JSON is rejected");
  check_throws(
      [] {
        (void)MaterialCard::from_json(
            R"({"name": "X", "properties": {"poisson_ratio": 0.7}})");
      },
      "an invalid Poisson ratio in JSON is rejected");

  return failures == 0 ? 0 : 1;
}
