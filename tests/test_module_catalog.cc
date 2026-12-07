#include <fem/modules/module_catalog.h>

#include <iostream>
#include <set>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

} // namespace

int main() {
  const auto &catalog = fem::module_catalog();

  check(catalog.size() == 8, "catalogue has eight modules");

  std::set<std::string> names;
  std::set<std::string> ids;
  for (const auto &module : catalog) {
    check(!module.name.empty(), "module has a name");
    check(!module.category.empty(), "module has a category");
    check(module.steps.size() >= 5, "module has at least five steps");
    names.insert(module.name);
    ids.insert(fem::to_string(module.id));
    check(!fem::to_string(module.status).empty(), "module status has a label");
  }

  check(names.size() == catalog.size(), "module names are unique");
  check(ids.size() == catalog.size(), "module ids are unique");

  const auto &structural = fem::module_info(fem::ModuleId::static_structural);
  check(structural.name == "Static structural", "static structural is first");
  check(structural.status == fem::ModuleStatus::prototype,
        "static structural is the prototype");
  check(structural.steps.front().title == "Geometry", "workflow starts with geometry");
  check(structural.steps.back().title == "Results", "workflow ends with results");

  return failures == 0 ? 0 : 1;
}
