#include <fem/modules/module_catalog.h>

#include <stdexcept>

namespace fem {

namespace {

const std::vector<ModuleInfo> catalog = {
    {ModuleId::static_structural,
     "Static structural",
     "Structures",
     ModuleStatus::prototype,
     {
         {"Geometry", "CAD · STEP"},
         {"Mesh", "Gmsh · MSH 2.2"},
         {"Materials", "Elasticity"},
         {"Boundary conditions", "Fixed · Load"},
         {"Solver", "deal.II"},
         {"Results", "VTU · Stress"},
     }},
    {ModuleId::modal,
     "Modal",
     "Structures",
     ModuleStatus::planned,
     {
         {"Geometry", "CAD · STEP"},
         {"Mesh", "Gmsh · MSH 2.2"},
         {"Materials", "Elasticity"},
         {"Supports", "Fixed boundaries"},
         {"Modes", "Eigenvalue solver"},
         {"Results", "Frequencies · Mode shapes"},
     }},
    {ModuleId::thermal,
     "Thermal",
     "Thermal",
     ModuleStatus::planned,
     {
         {"Geometry", "CAD · STEP"},
         {"Mesh", "Gmsh · MSH 2.2"},
         {"Materials", "Conductivity"},
         {"Thermal BCs", "Temperature · Flux · Convection"},
         {"Solver", "Steady · Transient"},
         {"Results", "Temperature field"},
     }},
    {ModuleId::cfd,
     "Fluid dynamics",
     "Fluids",
     ModuleStatus::planned,
     {
         {"Geometry", "CAD · STEP"},
         {"Mesh", "Boundary layers"},
         {"Fluid properties", "Density · Viscosity"},
         {"Boundary conditions", "Inlet · Outlet · Wall"},
         {"Solver", "Stokes · Navier-Stokes"},
         {"Results", "Velocity · Pressure"},
     }},
    {ModuleId::electromagnetics,
     "Electromagnetics",
     "Electromagnetics",
     ModuleStatus::planned,
     {
         {"Geometry", "CAD · STEP"},
         {"Mesh", "Gmsh · MSH 2.2"},
         {"Materials", "Conductivity · Permeability"},
         {"Excitation", "Current · Port"},
         {"Solver", "Maxwell"},
         {"Results", "Field · Impedance"},
     }},
    {ModuleId::acoustics,
     "Acoustics",
     "Acoustics",
     ModuleStatus::planned,
     {
         {"Geometry", "CAD · STEP"},
         {"Mesh", "Gmsh · MSH 2.2"},
         {"Medium", "Density · Speed of sound"},
         {"Boundary conditions", "Impedance · Radiation"},
         {"Solver", "Helmholtz"},
         {"Results", "Pressure · SPL"},
     }},
    {ModuleId::multiphysics,
     "Multiphysics",
     "Multiphysics",
     ModuleStatus::planned,
     {
         {"Geometry", "CAD · STEP"},
         {"Mesh", "Gmsh · MSH 2.2"},
         {"Physics coupling", "Thermal-structural · FSI"},
         {"Solver", "Partitioned · Monolithic"},
         {"Results", "Coupled fields"},
     }},
    {ModuleId::optimization,
     "Optimization",
     "Optimization",
     ModuleStatus::planned,
     {
         {"Geometry", "CAD · STEP"},
         {"Mesh", "Gmsh · MSH 2.2"},
         {"Parameters", "Design variables"},
         {"Objective", "Compliance · Mass"},
         {"Optimizer", "SIMP · Gradient"},
         {"Results", "Optimized shape"},
     }},
};

} // namespace

const std::vector<ModuleInfo> &module_catalog() { return catalog; }

const ModuleInfo &module_info(ModuleId id) {
  for (const auto &module : catalog) {
    if (module.id == id) {
      return module;
    }
  }
  throw std::out_of_range("unknown module id");
}

std::string to_string(ModuleId id) {
  switch (id) {
  case ModuleId::static_structural:
    return "static_structural";
  case ModuleId::modal:
    return "modal";
  case ModuleId::thermal:
    return "thermal";
  case ModuleId::cfd:
    return "cfd";
  case ModuleId::electromagnetics:
    return "electromagnetics";
  case ModuleId::acoustics:
    return "acoustics";
  case ModuleId::multiphysics:
    return "multiphysics";
  case ModuleId::optimization:
    return "optimization";
  }
  return "unknown";
}

std::string to_string(ModuleStatus status) {
  switch (status) {
  case ModuleStatus::prototype:
    return "prototype";
  case ModuleStatus::planned:
    return "planned";
  }
  return "unknown";
}

ModuleId module_id_from_string(const std::string &id) {
  for (const auto &module : catalog) {
    if (to_string(module.id) == id) {
      return module.id;
    }
  }
  throw std::invalid_argument("unknown module id: " + id);
}

} // namespace fem
