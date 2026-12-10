#include <fem/solvers/conjugate_heat_transfer.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function.h>
#include <deal.II/base/function_lib.h>
#include <deal.II/base/point.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/component_mask.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/cell_data.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/solver_gmres.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace fem {
namespace {

constexpr const char *fluid_material = "fluid";
constexpr const char *solid_material = "solid";

constexpr unsigned int default_degree = 2;
constexpr unsigned int default_max_coupling_iterations = 50;
constexpr unsigned int default_max_linear_iterations = 1000;
constexpr double default_coupling_tolerance = 1e-8;
constexpr double default_aitken_start = 1.0;
constexpr double default_fixed_relaxation = 0.5;
constexpr double aitken_min = 0.05;
constexpr double aitken_max = 1.5;
constexpr double default_thermal_conductivity = 1.0; // W/m/K

std::string trim(std::string text) {
  const auto not_space = [](const unsigned char character) { return std::isspace(character) == 0; };
  text.erase(text.begin(), std::find_if(text.begin(), text.end(), not_space));
  text.erase(std::find_if(text.rbegin(), text.rend(), not_space).base(), text.end());
  return text;
}

double parse_double(const std::string &text, const std::string &what) {
  if (text.empty()) {
    throw std::runtime_error(what + " is empty");
  }
  std::size_t consumed = 0;
  double value = 0.0;
  try {
    value = std::stod(text, &consumed);
  } catch (const std::exception &) {
    throw std::runtime_error(what + " '" + text + "' is not a number");
  }
  if (consumed != text.size() || !std::isfinite(value)) {
    throw std::runtime_error(what + " '" + text + "' is not a finite number");
  }
  return value;
}

unsigned int parse_positive_integer(const std::string &text, const std::string &what) {
  const double value = parse_double(text, what);
  if (value < 1.0 || value != std::floor(value) || value > 1.0e6) {
    throw std::runtime_error(what + " '" + text + "' must be a positive integer");
  }
  return static_cast<unsigned int>(value);
}

/// Splits "key=value;key=value" material text into trimmed pairs.
std::vector<std::pair<std::string, std::string>> material_entries(const std::string &text) {
  std::vector<std::pair<std::string, std::string>> entries;
  std::istringstream stream(text);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::runtime_error("material entry '" + item + "' is not of the form key=value");
    }
    entries.emplace_back(trim(item.substr(0, equals)), trim(item.substr(equals + 1)));
  }
  return entries;
}

/// One material property in SI units, parsed by MaterialCard so the backend
/// shares the unit vocabulary of the material system: a value with a unit is
/// converted to SI, a bare number is taken as the SI value.
double parse_property(const QuantityKind kind, const std::string &property, const std::string &text,
                      const std::string &what) {
  try {
    const Quantity quantity = parse_quantity(text);
    std::string with_unit = text;
    if (quantity.unit.empty()) {
      with_unit += std::string(" ") + si_unit(kind);
    }
    MaterialCard card(fluid_material);
    card.set(property, with_unit);
    return *card.get(property);
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

/// Viscosity (Pa s) and thermal conductivity (W/m/K) of the fluid.
struct FluidMaterial {
  double viscosity = 0.0;
  double conductivity = default_thermal_conductivity;
};

FluidMaterial parse_fluid_material(const Study &study) {
  const auto entry = study.materials.find(fluid_material);
  if (entry == study.materials.end()) {
    throw std::runtime_error("cht needs a 'fluid' material with a dynamic viscosity, e.g. "
                             "dynamic_viscosity=0.001 Pa s");
  }

  FluidMaterial material;
  std::optional<double> viscosity;
  for (const auto &[key, value] : material_entries(entry->second)) {
    if (key == "dynamic_viscosity" || key == "mu") {
      viscosity = parse_property(QuantityKind::viscosity, "dynamic_viscosity", value,
                                 "material 'fluid' " + key);
    } else if (key == "thermal_conductivity" || key == "k") {
      material.conductivity =
          parse_property(QuantityKind::thermal_conductivity, "thermal_conductivity", value,
                         "material 'fluid' " + key);
    } else {
      throw std::runtime_error(std::string("material '") + fluid_material +
                               "' has unknown property '" + key +
                               "' (supported: dynamic_viscosity, mu, thermal_conductivity, k)");
    }
  }

  if (!viscosity) {
    throw std::runtime_error(
        "material 'fluid' needs a dynamic viscosity, e.g. dynamic_viscosity=0.001 Pa s");
  }
  if (!(*viscosity > 0.0)) {
    throw std::runtime_error("material 'fluid' needs a positive dynamic viscosity, got " +
                             std::to_string(*viscosity));
  }
  if (!(material.conductivity > 0.0)) {
    throw std::runtime_error("material 'fluid' needs a positive thermal conductivity, got " +
                             std::to_string(material.conductivity));
  }
  material.viscosity = *viscosity;
  return material;
}

/// Thermal conductivity (W/m/K) of the solid; defaults to 1 when the material
/// is absent, like the HeatTransfer backend.
double parse_solid_conductivity(const Study &study) {
  const auto entry = study.materials.find(solid_material);
  if (entry == study.materials.end()) {
    return default_thermal_conductivity;
  }

  double conductivity = default_thermal_conductivity;
  for (const auto &[key, value] : material_entries(entry->second)) {
    if (key == "thermal_conductivity" || key == "k") {
      conductivity = parse_property(QuantityKind::thermal_conductivity, "thermal_conductivity",
                                    value, "material 'solid' " + key);
    } else {
      throw std::runtime_error(std::string("material '") + solid_material +
                               "' has unknown property '" + key +
                               "' (supported: thermal_conductivity, k)");
    }
  }
  if (!(conductivity > 0.0)) {
    throw std::runtime_error("material 'solid' needs a positive thermal conductivity, got " +
                             std::to_string(conductivity));
  }
  return conductivity;
}

/// Which subdomain each boundary id belongs to, from the full mesh.
struct BoundarySides {
  std::set<dealii::types::boundary_id> fluid;
  std::set<dealii::types::boundary_id> solid;
};

template <int dim>
BoundarySides boundary_sides(const dealii::Triangulation<dim> &triangulation,
                             const dealii::types::material_id fluid,
                             const dealii::types::material_id solid) {
  BoundarySides sides;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary()) {
        continue;
      }
      const dealii::types::boundary_id id = cell->face(face)->boundary_id();
      if (cell->material_id() == fluid) {
        sides.fluid.insert(id);
      } else if (cell->material_id() == solid) {
        sides.solid.insert(id);
      }
    }
  }
  return sides;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  // Fluid flow.
  std::map<dealii::types::boundary_id, double> inlet_peaks;
  std::map<dealii::types::boundary_id, double> pressure;
  std::set<dealii::types::boundary_id> outlets;
  // Fluid energy.
  std::map<dealii::types::boundary_id, double> fluid_temperature;
  std::map<dealii::types::boundary_id, double> fluid_flux;
  // Solid energy.
  std::map<dealii::types::boundary_id, double> solid_temperature;
  std::map<dealii::types::boundary_id, double> solid_flux;
};

BoundaryConditions parse_boundary_conditions(const Study &study, const MeshMeta &meta,
                                             const BoundarySides &sides,
                                             const double default_inflow) {
  std::map<std::string, dealii::types::boundary_id> id_by_name;
  for (const auto &[id, name] : meta.boundary_names) {
    id_by_name.emplace(name, static_cast<dealii::types::boundary_id>(id));
  }

  BoundaryConditions conditions;
  for (const auto &[name, value] : study.boundary_conditions) {
    const auto found = id_by_name.find(name);
    if (found == id_by_name.end()) {
      std::string known;
      for (const auto &boundary : id_by_name) {
        if (!known.empty()) {
          known += ", ";
        }
        known += boundary.first;
      }
      throw std::runtime_error("unknown boundary name '" + name +
                               "' (known: " + (known.empty() ? "none" : known) + ")");
    }
    const dealii::types::boundary_id id = found->second;

    const bool is_fluid = sides.fluid.count(id) != 0;
    const bool is_solid = sides.solid.count(id) != 0;
    if (is_fluid && is_solid) {
      throw std::runtime_error("boundary '" + name +
                               "' touches both the fluid and the solid subdomain; split the "
                               "physical group");
    }
    if (!is_fluid && !is_solid) {
      throw std::runtime_error("boundary '" + name + "' does not belong to a known subdomain");
    }

    const std::string spec = trim(value);
    const auto value_of = [&](const std::string_view prefix, const char *what) {
      return parse_double(trim(spec.substr(prefix.size())), "boundary '" + name + "' " + what);
    };

    if (is_fluid) {
      if (spec == "wall" || spec == "no_slip" || spec == "fixed") {
        // No-slip and adiabatic: the defaults for unlisted boundaries.
      } else if (spec == "outlet") {
        conditions.pressure[id] = 0.0;
        conditions.outlets.insert(id);
      } else if (spec.starts_with("pressure=")) {
        conditions.pressure[id] = value_of("pressure=", "pressure");
      } else if (spec == "inlet") {
        conditions.inlet_peaks[id] = default_inflow;
      } else if (spec.starts_with("inlet=")) {
        const double peak = value_of("inlet=", "inlet peak velocity");
        if (!(peak > 0.0)) {
          throw std::runtime_error("boundary '" + name +
                                   "' inlet peak velocity must be positive, got " +
                                   std::to_string(peak));
        }
        conditions.inlet_peaks[id] = peak;
      } else if (spec.starts_with("temperature=") || spec.starts_with("heated=")) {
        const std::string_view prefix =
            spec.starts_with("temperature=") ? "temperature=" : "heated=";
        conditions.fluid_temperature[id] = value_of(prefix, "temperature");
      } else if (spec.starts_with("flux=")) {
        conditions.fluid_flux[id] = value_of("flux=", "flux");
      } else {
        throw std::runtime_error("fluid boundary '" + name + "' has unsupported condition '" +
                                 value +
                                 "' (expected 'wall', 'inlet[=<peak>]', 'outlet', "
                                 "'pressure=<value>', 'temperature=<value>' or 'flux=<value>')");
      }
      continue;
    }

    // Solid boundary.
    if (spec == "fixed") {
      conditions.solid_temperature[id] = 0.0;
    } else if (spec == "wall" || spec == "adiabatic") {
      // Insulated: the default.
    } else if (spec.starts_with("temperature=")) {
      conditions.solid_temperature[id] = value_of("temperature=", "temperature");
    } else if (spec.starts_with("flux=")) {
      conditions.solid_flux[id] = value_of("flux=", "flux");
    } else {
      throw std::runtime_error("solid boundary '" + name + "' has unsupported condition '" + value +
                               "' (expected 'fixed', 'temperature=<value>' or 'flux=<value>')");
    }
  }
  return conditions;
}

/// Coordinate of a point as a std::array, usable as an exact map key: the
/// interface vertices of both submeshes are copies of the same mesh vertices.
template <int dim> std::array<double, dim> point_key(const dealii::Point<dim> &point) {
  std::array<double, dim> key;
  for (unsigned int d = 0; d < dim; ++d) {
    key[d] = point[d];
  }
  return key;
}

/// One boundary id above every id of the mesh, used for the interface faces
/// of the extracted submeshes.
template <int dim>
dealii::types::boundary_id fresh_boundary_id(const dealii::Triangulation<dim> &tria) {
  dealii::types::boundary_id next = 0;
  for (const auto &cell : tria.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (cell->face(face)->at_boundary()) {
        next = std::max(next, cell->face(face)->boundary_id());
      }
    }
  }
  if (next == std::numeric_limits<dealii::types::boundary_id>::max()) {
    throw std::runtime_error("cht: cannot allocate an interface boundary id");
  }
  return static_cast<dealii::types::boundary_id>(next + 1);
}

/// Copies the cells of one material id of @p full into @p sub. Faces shared
/// with the other subdomain become boundary faces with @p interface_id.
template <int dim>
void extract_subdomain(const dealii::Triangulation<dim> &full,
                       const dealii::types::material_id material,
                       const dealii::types::boundary_id interface_id,
                       dealii::Triangulation<dim> &sub) {
  std::vector<dealii::Point<dim>> vertices;
  std::map<std::array<double, dim>, unsigned int> vertex_ids;
  std::vector<dealii::CellData<dim>> cells;
  dealii::SubCellData subcell;

  const auto vertex_index = [&](const dealii::Point<dim> &point) {
    const auto [entry, inserted] = vertex_ids.emplace(point_key(point), vertices.size());
    if (inserted) {
      vertices.push_back(point);
    }
    return entry->second;
  };

  for (const auto &cell : full.active_cell_iterators()) {
    if (cell->material_id() != material) {
      continue;
    }
    dealii::CellData<dim> data;
    data.vertices.resize(cell->n_vertices());
    for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
      data.vertices[v] = vertex_index(cell->vertex(v));
    }
    data.material_id = 0;
    cells.push_back(data);

    for (const unsigned int face : cell->face_indices()) {
      dealii::types::boundary_id id = 0;
      if (cell->face(face)->at_boundary()) {
        id = cell->face(face)->boundary_id();
      } else {
        const auto neighbor = cell->neighbor(face);
        if (!neighbor->is_active()) {
          throw std::runtime_error(
              "cht: refined meshes are not supported, the interface needs a matching mesh");
        }
        if (neighbor->material_id() == material) {
          continue;
        }
        id = interface_id;
      }
      if constexpr (dim == 2) {
        dealii::CellData<1> line;
        line.vertices.resize(cell->face(face)->n_vertices());
        for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
          line.vertices[v] = vertex_index(cell->face(face)->vertex(v));
        }
        line.boundary_id = id;
        subcell.boundary_lines.push_back(line);
      } else {
        throw std::runtime_error("cht: only 2d meshes are supported");
      }
    }
  }

  if (cells.empty()) {
    throw std::runtime_error("cht: subdomain " + std::to_string(material) + " has no cells");
  }
  sub.clear();
  sub.create_triangulation(vertices, cells, subcell);
}

/// Every boundary id that appears on the boundary of @p tria.
template <int dim>
std::set<dealii::types::boundary_id> boundary_ids(const dealii::Triangulation<dim> &tria) {
  std::set<dealii::types::boundary_id> ids;
  for (const auto &cell : tria.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (cell->face(face)->at_boundary()) {
        ids.insert(cell->face(face)->boundary_id());
      }
    }
  }
  return ids;
}

/// Axis-aligned extent of one boundary of the mesh.
template <int dim> struct BoundaryBox {
  dealii::Point<dim> lower;
  dealii::Point<dim> upper;
};

template <int dim>
BoundaryBox<dim> mesh_bounding_box(const dealii::Triangulation<dim> &triangulation) {
  BoundaryBox<dim> box;
  for (unsigned int d = 0; d < dim; ++d) {
    box.lower[d] = std::numeric_limits<double>::max();
    box.upper[d] = std::numeric_limits<double>::lowest();
  }
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
      const dealii::Point<dim> &vertex = cell->vertex(v);
      for (unsigned int d = 0; d < dim; ++d) {
        box.lower[d] = std::min(box.lower[d], vertex[d]);
        box.upper[d] = std::max(box.upper[d], vertex[d]);
      }
    }
  }
  return box;
}

template <int dim>
BoundaryBox<dim> boundary_box(const dealii::Triangulation<dim> &triangulation,
                              const dealii::types::boundary_id id) {
  BoundaryBox<dim> box;
  for (unsigned int d = 0; d < dim; ++d) {
    box.lower[d] = std::numeric_limits<double>::max();
    box.upper[d] = std::numeric_limits<double>::lowest();
  }
  bool found = false;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != id) {
        continue;
      }
      for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
        const dealii::Point<dim> &vertex = cell->face(face)->vertex(v);
        for (unsigned int d = 0; d < dim; ++d) {
          box.lower[d] = std::min(box.lower[d], vertex[d]);
          box.upper[d] = std::max(box.upper[d], vertex[d]);
        }
      }
      found = true;
    }
  }
  if (!found) {
    throw std::runtime_error("boundary id " + std::to_string(static_cast<unsigned int>(id)) +
                             " has no faces in the mesh");
  }
  return box;
}

/// Parabolic inflow on one boundary, as in the Stokes backend: the normal
/// component follows `peak * prod 4 s (1 - s)` over the transverse directions.
template <int dim> class ParabolicInflow : public dealii::Function<dim> {
public:
  ParabolicInflow(const dealii::Point<dim> &lower, const dealii::Point<dim> &upper,
                  const unsigned int direction, const double sign, const double peak)
      : dealii::Function<dim>(dim + 2), lower_(lower), upper_(upper), direction_(direction),
        sign_(sign), peak_(peak) {}

  double value(const dealii::Point<dim> &point, const unsigned int component) const override {
    if (component != direction_) {
      return 0.0;
    }
    double profile = peak_;
    for (unsigned int d = 0; d < dim; ++d) {
      if (d == direction_) {
        continue;
      }
      const double extent = upper_[d] - lower_[d];
      if (!(extent > 0.0)) {
        continue;
      }
      const double s = (point[d] - lower_[d]) / extent;
      profile *= 4.0 * s * (1.0 - s);
    }
    return sign_ * profile;
  }

private:
  dealii::Point<dim> lower_;
  dealii::Point<dim> upper_;
  unsigned int direction_;
  double sign_;
  double peak_;
};

/// Key of a boundary face: its sorted vertex coordinates.
template <int dim> std::vector<double> face_key(const auto &face) {
  std::vector<std::array<double, dim>> points(face->n_vertices());
  for (unsigned int v = 0; v < face->n_vertices(); ++v) {
    points[v] = point_key(face->vertex(v));
  }
  std::sort(points.begin(), points.end());
  std::vector<double> key;
  key.reserve(points.size() * dim);
  for (const auto &point : points) {
    for (unsigned int d = 0; d < dim; ++d) {
      key.push_back(point[d]);
    }
  }
  return key;
}

/// The same face quadrature with its reference points mapped through
/// `xi -> 1 - xi`, so that a face read from the other side of an interface is
/// evaluated at the physical points of the first side.
template <int dim>
dealii::Quadrature<dim - 1>
reversed_face_quadrature(const dealii::Quadrature<dim - 1> &quadrature) {
  if constexpr (dim == 2) {
    std::vector<dealii::Point<1>> points(quadrature.size());
    std::vector<double> weights(quadrature.size());
    for (unsigned int q = 0; q < quadrature.size(); ++q) {
      points[q][0] = 1.0 - quadrature.point(q)[0];
      weights[q] = quadrature.weight(q);
    }
    return dealii::Quadrature<1>(points, weights);
  } else {
    (void)quadrature;
    throw std::runtime_error("cht: only 2d meshes are supported");
  }
}

// Interface fields: one value per interface vertex, keyed by coordinate.

template <int dim> using InterfaceField = std::map<std::array<double, dim>, double>;

template <typename Field> double field_norm(const Field &field) {
  double square = 0.0;
  for (const auto &[key, value] : field) {
    square += value * value;
  }
  return std::sqrt(square);
}

template <typename Field> double field_max_norm(const Field &field) {
  double maximum = 0.0;
  for (const auto &[key, value] : field) {
    maximum = std::max(maximum, std::abs(value));
  }
  return maximum;
}

template <typename Field> Field field_difference(const Field &a, const Field &b) {
  Field difference;
  auto other = b.begin();
  for (const auto &[key, value] : a) {
    difference.emplace(key, value - other->second);
    ++other;
  }
  return difference;
}

template <typename Field> double field_dot(const Field &a, const Field &b) {
  double dot = 0.0;
  auto other = b.begin();
  for (const auto &[key, value] : a) {
    dot += value * other->second;
    ++other;
  }
  return dot;
}

template <typename Field> void field_add_scaled(Field &a, const Field &b, const double factor) {
  auto other = b.begin();
  for (auto &[key, value] : a) {
    value += factor * other->second;
    ++other;
  }
}

/// Fluid subproblem: Stokes flow and advective-diffusive energy on the fluid
/// subdomain, sharing one FESystem
/// `FESystem(FE_Q(degree)^dim, FE_Q(degree - 1), FE_Q(1))` so that the
/// velocity, the pressure and the temperature are written to one VTU.
template <int dim> struct FluidProblem {
  dealii::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  const double viscosity;
  const double conductivity;
  const unsigned int degree;
  const BoundaryConditions &boundary;
  const double inlet_temperature;
  const dealii::types::boundary_id interface_id;

  std::unique_ptr<dealii::FE_Q<dim>> velocity_fe;
  std::unique_ptr<dealii::FE_Q<dim>> pressure_fe;
  std::unique_ptr<dealii::FE_Q<dim>> temperature_fe;
  std::unique_ptr<dealii::FESystem<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  dealii::AffineConstraints<double> stokes_constraints;
  dealii::AffineConstraints<double> temperature_constraints;
  dealii::SparsityPattern stokes_sparsity;
  dealii::SparsityPattern temperature_sparsity;
  dealii::Vector<double> stokes_solution;
  dealii::Vector<double> temperature_solution;
  dealii::Vector<double> temperature_rhs;
  dealii::SparseMatrix<double> temperature_matrix;

  double velocity_l2 = 0.0;
  double pressure_l2 = 0.0;
  double outflow = 0.0;

  FluidProblem(dealii::Triangulation<dim> &tria_in, const dealii::Mapping<dim> &mapping_in,
               const unsigned int degree_in, const double viscosity_in,
               const double conductivity_in, const BoundaryConditions &boundary_in,
               const double inlet_temperature_in, const dealii::types::boundary_id interface_id_in)
      : triangulation(tria_in), mapping(mapping_in), viscosity(viscosity_in),
        conductivity(conductivity_in), degree(degree_in), boundary(boundary_in),
        inlet_temperature(inlet_temperature_in), interface_id(interface_id_in),
        dof_handler(tria_in) {
    velocity_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
    pressure_fe = std::make_unique<dealii::FE_Q<dim>>(degree - 1);
    temperature_fe = std::make_unique<dealii::FE_Q<dim>>(1);
    fe = std::make_unique<dealii::FESystem<dim>>(*velocity_fe, dim, *pressure_fe, 1,
                                                 *temperature_fe, 1);
    dof_handler.distribute_dofs(*fe);
    stokes_solution.reinit(dof_handler.n_dofs());
    temperature_solution.reinit(dof_handler.n_dofs());
    temperature_rhs.reinit(dof_handler.n_dofs());
    build_stokes_constraints();
    build_temperature_constraints();
    reinit_sparsity(stokes_sparsity, stokes_constraints);
    reinit_sparsity(temperature_sparsity, temperature_constraints);
    temperature_matrix.reinit(temperature_sparsity);
  }

  dealii::ComponentMask velocity_mask() const {
    std::vector<bool> components(fe->n_components(), false);
    for (unsigned int d = 0; d < dim; ++d) {
      components[d] = true;
    }
    return dealii::ComponentMask(components);
  }

  dealii::ComponentMask pressure_mask() const {
    std::vector<bool> components(fe->n_components(), false);
    components[dim] = true;
    return dealii::ComponentMask(components);
  }

  dealii::ComponentMask temperature_mask() const {
    std::vector<bool> components(fe->n_components(), false);
    components[dim + 1] = true;
    return dealii::ComponentMask(components);
  }

  dealii::ComponentMask stokes_mask() const {
    std::vector<bool> components(fe->n_components(), false);
    for (unsigned int d = 0; d <= dim; ++d) {
      components[d] = true;
    }
    return dealii::ComponentMask(components);
  }

  void reinit_sparsity(dealii::SparsityPattern &sparsity,
                       const dealii::AffineConstraints<double> &constraints) {
    dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
    dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                            /*keep_constrained_dofs=*/false);
    sparsity.copy_from(dsp);
  }

  void build_stokes_constraints() {
    const dealii::ComponentMask velocity_components = velocity_mask();
    const dealii::ComponentMask pressure_components = pressure_mask();
    const dealii::ComponentMask temperature_components = temperature_mask();

    const dealii::Functions::ZeroFunction<dim> zero_velocity(dim + 2);
    const BoundaryBox<dim> domain = mesh_bounding_box(triangulation);
    dealii::Point<dim> domain_center;
    for (unsigned int d = 0; d < dim; ++d) {
      domain_center[d] = 0.5 * (domain.lower[d] + domain.upper[d]);
    }

    bool has_velocity_condition = false;
    for (const dealii::types::boundary_id id : boundary_ids(triangulation)) {
      if (id == interface_id) {
        // No-slip on the (static) interface.
        dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, zero_velocity,
                                                         stokes_constraints, velocity_components);
        has_velocity_condition = true;
        continue;
      }
      if (const auto prescribed = boundary.pressure.find(id);
          prescribed != boundary.pressure.end()) {
        const dealii::Functions::ConstantFunction<dim> pressure_function(prescribed->second,
                                                                         dim + 2);
        dealii::VectorTools::interpolate_boundary_values(
            mapping, dof_handler, id, pressure_function, stokes_constraints, pressure_components);
        continue;
      }
      has_velocity_condition = true;
      const auto inflow = boundary.inlet_peaks.find(id);
      if (inflow == boundary.inlet_peaks.end()) {
        dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, zero_velocity,
                                                         stokes_constraints, velocity_components);
        continue;
      }
      const BoundaryBox<dim> box = boundary_box(triangulation, id);
      unsigned int direction = 0;
      for (unsigned int d = 1; d < dim; ++d) {
        if (box.upper[d] - box.lower[d] < box.upper[direction] - box.lower[direction]) {
          direction = d;
        }
      }
      const double sign =
          domain_center[direction] >= 0.5 * (box.lower[direction] + box.upper[direction]) ? 1.0
                                                                                          : -1.0;
      const ParabolicInflow<dim> inflow_profile(box.lower, box.upper, direction, sign,
                                                inflow->second);
      dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, inflow_profile,
                                                       stokes_constraints, velocity_components);
    }
    if (!has_velocity_condition) {
      throw std::runtime_error(
          "cht needs at least one velocity boundary condition (a wall or an inlet)");
    }

    // Without a pressure boundary condition the pressure is defined up to a
    // constant: pin one pressure degree of freedom.
    if (boundary.pressure.empty()) {
      const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
      std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
      dealii::types::global_dof_index pin = dealii::numbers::invalid_dof_index;
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        cell->get_dof_indices(local_dof_indices);
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          if (fe->system_to_component_index(i).first == dim) {
            pin = local_dof_indices[i];
            break;
          }
        }
        if (pin != dealii::numbers::invalid_dof_index) {
          break;
        }
      }
      if (pin == dealii::numbers::invalid_dof_index) {
        throw std::runtime_error("cht: the fluid mesh has no pressure degrees of freedom");
      }
      stokes_constraints.add_line(pin);
    }

    // The temperature block is inactive in the Stokes solve.
    const dealii::IndexSet temperature_dofs =
        dealii::DoFTools::extract_dofs(dof_handler, temperature_components);
    for (const auto dof : temperature_dofs) {
      stokes_constraints.add_line(dof);
    }
    stokes_constraints.close();
  }

  void build_temperature_constraints() {
    const dealii::ComponentMask temperature_components = temperature_mask();

    for (const dealii::types::boundary_id id : boundary_ids(triangulation)) {
      if (id == interface_id) {
        // Neumann heat flux from the solid: no constraint.
        continue;
      }
      std::optional<double> prescribed_temperature;
      if (boundary.inlet_peaks.count(id) != 0) {
        prescribed_temperature = inlet_temperature;
      } else if (const auto found = boundary.fluid_temperature.find(id);
                 found != boundary.fluid_temperature.end()) {
        prescribed_temperature = found->second;
      }
      if (prescribed_temperature) {
        const dealii::Functions::ConstantFunction<dim> prescribed(*prescribed_temperature, dim + 2);
        dealii::VectorTools::interpolate_boundary_values(
            mapping, dof_handler, id, prescribed, temperature_constraints, temperature_components);
      }
    }

    // The Stokes block is inactive in the energy solve.
    const dealii::IndexSet stokes_dofs = dealii::DoFTools::extract_dofs(dof_handler, stokes_mask());
    for (const auto dof : stokes_dofs) {
      temperature_constraints.add_line(dof);
    }
    temperature_constraints.close();
  }

  /// Stokes solve, once: velocity, pressure, and their norms.
  void solve_stokes() {
    dealii::SparseMatrix<double> system_matrix(stokes_sparsity);
    dealii::Vector<double> system_rhs(dof_handler.n_dofs());

    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const dealii::QGauss<dim> quadrature(degree + 1);
    dealii::FEValues<dim> fe_values(mapping, *fe, quadrature,
                                    dealii::update_values | dealii::update_gradients |
                                        dealii::update_JxW_values);
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    const dealii::FEValuesExtractors::Vector velocity(0);
    const dealii::FEValuesExtractors::Scalar pressure(dim);

    std::vector<dealii::Tensor<2, dim>> grad_phi_u(dofs_per_cell);
    std::vector<double> div_phi_u(dofs_per_cell);
    std::vector<double> phi_p(dofs_per_cell);

    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      cell_matrix = 0.0;
      cell_rhs = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          grad_phi_u[i] = fe_values[velocity].gradient(i, q);
          div_phi_u[i] = fe_values[velocity].divergence(i, q);
          phi_p[i] = fe_values[pressure].value(i, q);
        }
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_matrix(i, j) += (viscosity * scalar_product(grad_phi_u[i], grad_phi_u[j]) -
                                  div_phi_u[i] * phi_p[j] - phi_p[i] * div_phi_u[j]) *
                                 fe_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      stokes_constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                                    system_matrix, system_rhs);
    }

#ifdef DEAL_II_WITH_UMFPACK
    dealii::SparseDirectUMFPACK direct_solver;
    direct_solver.initialize(system_matrix);
    stokes_solution = system_rhs;
    direct_solver.vmult(stokes_solution, system_rhs);
#else
    throw std::runtime_error(
        "cht: this deal.II build has no UMFPACK; the fluid saddle point solve is unavailable");
#endif
    stokes_constraints.distribute(stokes_solution);

    // Norms and net outflow.
    std::vector<dealii::Tensor<1, dim>> velocity_values(n_q_points);
    std::vector<double> pressure_values(n_q_points);
    double velocity_square = 0.0;
    double pressure_square = 0.0;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      fe_values[velocity].get_function_values(stokes_solution, velocity_values);
      fe_values[pressure].get_function_values(stokes_solution, pressure_values);
      for (unsigned int q = 0; q < n_q_points; ++q) {
        velocity_square += velocity_values[q].norm_square() * fe_values.JxW(q);
        pressure_square += pressure_values[q] * pressure_values[q] * fe_values.JxW(q);
      }
    }

    double net_outflow = 0.0;
    if (!boundary.outlets.empty()) {
      const dealii::QGauss<dim - 1> face_quadrature(degree + 1);
      dealii::FEFaceValues<dim> fe_face_values(
          mapping, *fe, face_quadrature,
          dealii::update_values | dealii::update_normal_vectors | dealii::update_JxW_values);
      std::vector<dealii::Tensor<1, dim>> face_velocity_values(fe_face_values.n_quadrature_points);
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() ||
              boundary.outlets.count(cell->face(face)->boundary_id()) == 0) {
            continue;
          }
          fe_face_values.reinit(cell, face);
          fe_face_values[velocity].get_function_values(stokes_solution, face_velocity_values);
          for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
            net_outflow +=
                (face_velocity_values[q] * fe_face_values.normal_vector(q)) * fe_face_values.JxW(q);
          }
        }
      }
    }

    velocity_l2 = std::sqrt(velocity_square);
    pressure_l2 = std::sqrt(pressure_square);
    outflow = net_outflow;
  }

  /// Energy matrix and base right-hand side, from the Stokes velocity.
  /// Inhomogeneous temperature boundary values enter the base right-hand
  /// side; the interface Neumann load is added per coupling iteration.
  void assemble_temperature_system() {
    dealii::Vector<double> base_rhs(dof_handler.n_dofs());
    dealii::Vector<double> zero_rhs(dof_handler.n_dofs());
    temperature_rhs = zero_rhs;
    temperature_matrix = 0.0;

    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const dealii::QGauss<dim> quadrature(degree + 2);
    dealii::FEValues<dim> fe_values(mapping, *fe, quadrature,
                                    dealii::update_values | dealii::update_gradients |
                                        dealii::update_quadrature_points |
                                        dealii::update_JxW_values);
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    const dealii::FEValuesExtractors::Vector velocity(0);
    const dealii::FEValuesExtractors::Scalar temperature(dim + 1);

    std::vector<dealii::Tensor<1, dim>> velocity_values(n_q_points);
    std::vector<dealii::Tensor<1, dim>> grad_phi_T(dofs_per_cell);
    std::vector<double> phi_T(dofs_per_cell);
    std::vector<double> advection(dofs_per_cell);

    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      fe_values[velocity].get_function_values(stokes_solution, velocity_values);
      cell_matrix = 0.0;
      cell_rhs = 0.0;
      const double h = cell->diameter();
      for (unsigned int q = 0; q < n_q_points; ++q) {
        const double speed = velocity_values[q].norm();
        // SUPG parameter for advection-diffusion, vanishing without flow.
        double tau = 0.0;
        if (speed > 0.0) {
          const double inv_tau_square =
              std::pow(2.0 * speed / h, 2) + std::pow(4.0 * conductivity / (h * h), 2);
          tau = 1.0 / std::sqrt(inv_tau_square);
        }
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          grad_phi_T[i] = fe_values[temperature].gradient(i, q);
          phi_T[i] = fe_values[temperature].value(i, q);
          advection[i] = velocity_values[q] * grad_phi_T[i];
        }
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_matrix(i, j) += (conductivity * (grad_phi_T[i] * grad_phi_T[j]) +
                                  advection[j] * phi_T[i] + tau * advection[i] * advection[j]) *
                                 fe_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      temperature_constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                                         temperature_matrix, temperature_rhs);
    }
  }

  /// Energy solve with the given interface Neumann load. The advection term
  /// makes the matrix non-symmetric, so GMRES is used.
  void solve_temperature(const dealii::Vector<double> &interface_rhs,
                         const unsigned int max_linear_iterations) {
    dealii::Vector<double> rhs(temperature_rhs);
    rhs += interface_rhs;
    temperature_solution = 0.0;

    const double rhs_norm = rhs.l2_norm();
    dealii::SolverControl solver_control(max_linear_iterations,
                                         1e-10 * (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverGMRES<dealii::Vector<double>> solver(solver_control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(temperature_matrix, 1.2);
    solver.solve(temperature_matrix, temperature_solution, rhs, preconditioner);
    temperature_constraints.distribute(temperature_solution);
  }
};

/// Solid subproblem: steady conduction on the solid subdomain with Dirichlet
/// interface temperatures and the named boundary conditions.
template <int dim> struct SolidProblem {
  dealii::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  const double conductivity;
  const BoundaryConditions &boundary;
  const dealii::types::boundary_id interface_id;

  std::unique_ptr<dealii::FE_Q<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  dealii::Vector<double> solution;

  SolidProblem(dealii::Triangulation<dim> &tria_in, const dealii::Mapping<dim> &mapping_in,
               const double conductivity_in, const BoundaryConditions &boundary_in,
               const dealii::types::boundary_id interface_id_in)
      : triangulation(tria_in), mapping(mapping_in), conductivity(conductivity_in),
        boundary(boundary_in), interface_id(interface_id_in), dof_handler(tria_in) {
    fe = std::make_unique<dealii::FE_Q<dim>>(1);
    dof_handler.distribute_dofs(*fe);
    solution.reinit(dof_handler.n_dofs());
  }

  void solve(const InterfaceField<dim> &interface_temperature,
             const unsigned int max_linear_iterations) {
    solution = 0.0;
    dealii::AffineConstraints<double> constraints;

    for (const auto &[id, value] : boundary.solid_temperature) {
      const dealii::Functions::ConstantFunction<dim> prescribed(value);
      dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, prescribed,
                                                       constraints);
    }

    // Interface Dirichlet values, collected per DoF (Q1: interface DoFs are
    // the interface vertices) and added in ascending order.
    std::map<dealii::types::global_dof_index, double> interface_values;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
          continue;
        }
        for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
          const auto key = point_key(cell->face(face)->vertex(v));
          const auto found = interface_temperature.find(key);
          if (found == interface_temperature.end()) {
            throw std::runtime_error("cht: interface vertex without a temperature");
          }
          unsigned int local_vertex = dealii::numbers::invalid_unsigned_int;
          for (unsigned int lv = 0; lv < cell->n_vertices(); ++lv) {
            if (cell->vertex_index(lv) == cell->face(face)->vertex_index(v)) {
              local_vertex = lv;
              break;
            }
          }
          if (local_vertex == dealii::numbers::invalid_unsigned_int) {
            throw std::runtime_error("cht: interface face vertex not found in its cell");
          }
          interface_values[cell->vertex_dof_index(local_vertex, 0)] = found->second;
        }
      }
    }
    for (const auto &[dof, value] : interface_values) {
      constraints.add_line(dof);
      constraints.set_inhomogeneity(dof, value);
    }
    constraints.close();

    dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
    dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                            /*keep_constrained_dofs=*/false);
    dealii::SparsityPattern sparsity;
    sparsity.copy_from(dsp);
    dealii::SparseMatrix<double> matrix(sparsity);
    dealii::Vector<double> rhs(dof_handler.n_dofs());

    const dealii::QGauss<dim> quadrature(2);
    dealii::FEValues<dim> fe_values(mapping, *fe, quadrature,
                                    dealii::update_gradients | dealii::update_JxW_values);
    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      cell_matrix = 0.0;
      cell_rhs = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_matrix(i, j) += conductivity *
                                 (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) *
                                 fe_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices, matrix, rhs);
    }

    // Neumann heat flux into the solid on the named boundaries.
    if (!boundary.solid_flux.empty()) {
      const dealii::QGauss<dim - 1> face_quadrature(2);
      dealii::FEFaceValues<dim> fe_face_values(mapping, *fe, face_quadrature,
                                               dealii::update_values | dealii::update_JxW_values);
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary()) {
            continue;
          }
          const auto found = boundary.solid_flux.find(cell->face(face)->boundary_id());
          if (found == boundary.solid_flux.end()) {
            continue;
          }
          fe_face_values.reinit(cell, face);
          cell_rhs = 0.0;
          for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
            for (unsigned int i = 0; i < dofs_per_cell; ++i) {
              cell_rhs(i) +=
                  found->second * fe_face_values.shape_value(i, q) * fe_face_values.JxW(q);
            }
          }
          cell->get_dof_indices(local_dof_indices);
          constraints.distribute_local_to_global(cell_rhs, local_dof_indices, rhs);
        }
      }
    }

    const double rhs_norm = rhs.l2_norm();
    dealii::SolverControl solver_control(max_linear_iterations,
                                         1e-12 * (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(matrix, 1.2);
    solver.solve(matrix, solution, rhs, preconditioner);
    constraints.distribute(solution);
  }
};

} // namespace

template <int dim> const BackendInfo &ConjugateHeatTransfer<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-cht";
    info.name = "deal.II Conjugate Heat Transfer";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void ConjugateHeatTransfer<dim>::prepare(const Study &study) {
  std::ostringstream error;
  if (!study.validate(error)) {
    std::string reason = error.str();
    while (!reason.empty() && (reason.back() == '\n' || reason.back() == ' ')) {
      reason.pop_back();
    }
    throw std::invalid_argument("invalid study: " + reason);
  }
  if (!info().supports(study.module)) {
    throw std::invalid_argument("backend '" + info().id + "' does not support module '" +
                                to_string(study.module) + "'");
  }
  study_ = study;
  status_ = "prepared";
}

template <int dim> void ConjugateHeatTransfer<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ConjugateHeatTransfer::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  coupling_iterations_ = 0;
  coupling_residual_ = 0.0;
  interface_temperature_jump_ = 0.0;
  mean_interface_temperature_ = 0.0;
  interface_heat_flow_ = 0.0;
  fluid_interface_heat_flow_ = 0.0;
  interface_flux_residual_ = 0.0;
  inlet_heat_flow_ = 0.0;
  outlet_heat_flow_ = 0.0;
  temperature_l2_norm_ = 0.0;
  energy_imbalance_ = 0.0;
  velocity_l2_norm_ = 0.0;
  pressure_l2_norm_ = 0.0;
  outflow_ = 0.0;
  output_path_.clear();
  solid_output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void ConjugateHeatTransfer<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ConjugateHeatTransfer<dim>::status() const { return status_; }

template <int dim> void ConjugateHeatTransfer<dim>::solve() {
  if constexpr (dim != 2) {
    throw std::runtime_error("cht: only 2d meshes are supported");
  } else {
    // ---- Mesh and subdomains ------------------------------------------------
    dealii::Triangulation<dim> full;
    MeshReader<dim> reader(full);
    const MeshMeta meta = reader.read(study_.mesh_path);

    std::set<dealii::types::material_id> material_ids;
    for (const auto &cell : full.active_cell_iterators()) {
      material_ids.insert(cell->material_id());
    }
    if (material_ids.size() != 2) {
      throw std::runtime_error("cht: the mesh needs exactly two subdomains (fluid and solid), "
                               "found " +
                               std::to_string(material_ids.size()));
    }

    dealii::types::material_id fluid_id = *material_ids.begin();
    dealii::types::material_id solid_id = *material_ids.rbegin();
    if (const auto found = study_.solver_parameters.find("fluid_subdomain");
        found != study_.solver_parameters.end()) {
      fluid_id = static_cast<dealii::types::material_id>(
          parse_positive_integer(found->second, "solver parameter 'fluid_subdomain'"));
    }
    if (const auto found = study_.solver_parameters.find("solid_subdomain");
        found != study_.solver_parameters.end()) {
      solid_id = static_cast<dealii::types::material_id>(
          parse_positive_integer(found->second, "solver parameter 'solid_subdomain'"));
    }
    if (fluid_id == solid_id || material_ids.count(fluid_id) == 0 ||
        material_ids.count(solid_id) == 0) {
      throw std::runtime_error("cht: fluid_subdomain and solid_subdomain must be the two "
                               "distinct material ids of the mesh");
    }

    // ---- Materials and boundary conditions ---------------------------------
    const FluidMaterial fluid_material = parse_fluid_material(study_);
    const double solid_conductivity = parse_solid_conductivity(study_);

    double inflow = 1.0;
    if (const auto found = study_.solver_parameters.find("inflow");
        found != study_.solver_parameters.end()) {
      inflow = parse_double(found->second, "solver parameter 'inflow'");
      if (!(inflow > 0.0)) {
        throw std::runtime_error("solver parameter 'inflow' must be positive, got " +
                                 found->second);
      }
    }
    double inlet_temperature = 0.0;
    if (const auto found = study_.solver_parameters.find("inlet_temperature");
        found != study_.solver_parameters.end()) {
      inlet_temperature = parse_double(found->second, "solver parameter 'inlet_temperature'");
    }

    const BoundarySides sides = boundary_sides(full, fluid_id, solid_id);
    const BoundaryConditions boundary = parse_boundary_conditions(study_, meta, sides, inflow);

    unsigned int degree = default_degree;
    if (const auto found = study_.solver_parameters.find("degree");
        found != study_.solver_parameters.end()) {
      degree = parse_positive_integer(found->second, "solver parameter 'degree'");
    }
    if (degree < 2) {
      throw std::runtime_error("solver parameter 'degree' must be at least 2: Taylor-Hood uses "
                               "a velocity degree of 2 or more");
    }

    unsigned int max_coupling_iterations = default_max_coupling_iterations;
    if (const auto found = study_.solver_parameters.find("max_coupling_iterations");
        found != study_.solver_parameters.end()) {
      max_coupling_iterations =
          parse_positive_integer(found->second, "solver parameter 'max_coupling_iterations'");
    }
    double tolerance = default_coupling_tolerance;
    if (const auto found = study_.solver_parameters.find("tolerance");
        found != study_.solver_parameters.end()) {
      tolerance = parse_double(found->second, "solver parameter 'tolerance'");
      if (!(tolerance > 0.0 && tolerance < 1.0)) {
        throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1), got " +
                                 found->second);
      }
    }
    unsigned int max_linear_iterations = default_max_linear_iterations;
    if (const auto found = study_.solver_parameters.find("max_linear_iterations");
        found != study_.solver_parameters.end()) {
      max_linear_iterations =
          parse_positive_integer(found->second, "solver parameter 'max_linear_iterations'");
    }
    std::string relaxation = "aitken";
    if (const auto found = study_.solver_parameters.find("relaxation");
        found != study_.solver_parameters.end()) {
      relaxation = trim(found->second);
      if (relaxation != "aitken" && relaxation != "fixed") {
        throw std::runtime_error("solver parameter 'relaxation' must be 'aitken' or 'fixed', "
                                 "got '" +
                                 found->second + "'");
      }
    }
    double relaxation_factor =
        relaxation == "fixed" ? default_fixed_relaxation : default_aitken_start;
    if (const auto found = study_.solver_parameters.find("relaxation_factor");
        found != study_.solver_parameters.end()) {
      relaxation_factor = parse_double(found->second, "solver parameter 'relaxation_factor'");
      if (!(relaxation_factor > 0.0 && relaxation_factor <= 2.0)) {
        throw std::runtime_error("solver parameter 'relaxation_factor' must be in (0, 2], got " +
                                 found->second);
      }
    }

    std::filesystem::path output_file(study_.mesh_path);
    output_file.replace_extension(".vtu");
    if (const auto found = study_.solver_parameters.find("output");
        found != study_.solver_parameters.end()) {
      if (trim(found->second).empty()) {
        throw std::runtime_error("solver parameter 'output' is empty");
      }
      output_file = found->second;
    }
    output_path_ = output_file.string();
    std::filesystem::path solid_output_file(output_file);
    solid_output_file.replace_filename(output_file.stem().string() + "_solid" +
                                       output_file.extension().string());
    solid_output_path_ = solid_output_file.string();

    // ---- Submeshes ----------------------------------------------------------
    const dealii::types::boundary_id interface_id = fresh_boundary_id(full);
    dealii::Triangulation<dim> fluid_mesh;
    dealii::Triangulation<dim> solid_mesh;
    extract_subdomain(full, fluid_id, interface_id, fluid_mesh);
    extract_subdomain(full, solid_id, interface_id, solid_mesh);

    dealii::MappingQ<dim> fluid_mapping(1);
    dealii::MappingQ<dim> solid_mapping(1);

    // ---- Subproblems --------------------------------------------------------
    FluidProblem<dim> fluid(fluid_mesh, fluid_mapping, degree, fluid_material.viscosity,
                            fluid_material.conductivity, boundary, inlet_temperature, interface_id);
    SolidProblem<dim> solid(solid_mesh, solid_mapping, solid_conductivity, boundary, interface_id);

    fluid.solve_stokes();
    fluid.assemble_temperature_system();

    const dealii::FEValuesExtractors::Vector velocity(0);
    const dealii::FEValuesExtractors::Scalar temperature(dim + 1);

    // ---- Interface pairing (matching meshes) --------------------------------
    using FluidCell = typename dealii::DoFHandler<dim>::active_cell_iterator;
    using SolidCell = typename dealii::DoFHandler<dim>::active_cell_iterator;
    std::vector<std::pair<FluidCell, unsigned int>> fluid_faces;
    std::vector<std::pair<SolidCell, unsigned int>> solid_faces;
    const auto collect_faces = [interface_id](auto &dof_handler, auto &faces) {
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        for (const unsigned int face : cell->face_indices()) {
          if (cell->face(face)->at_boundary() && cell->face(face)->boundary_id() == interface_id) {
            faces.emplace_back(cell, face);
          }
        }
      }
    };
    collect_faces(fluid.dof_handler, fluid_faces);
    collect_faces(solid.dof_handler, solid_faces);
    if (fluid_faces.empty() || solid_faces.empty()) {
      throw std::runtime_error("cht: the mesh has no interface between the fluid and the solid");
    }

    std::map<std::vector<double>, unsigned int> solid_face_by_key;
    for (unsigned int i = 0; i < solid_faces.size(); ++i) {
      const auto key = face_key<dim>(solid_faces[i].first->face(solid_faces[i].second));
      if (!solid_face_by_key.emplace(key, i).second) {
        throw std::runtime_error("cht: duplicate interface face on the solid side");
      }
    }
    if (fluid_faces.size() != solid_faces.size()) {
      throw std::runtime_error("cht: the fluid and solid interface faces do not match (" +
                               std::to_string(fluid_faces.size()) + " vs " +
                               std::to_string(solid_faces.size()) +
                               "); the meshes must match node to node");
    }
    std::vector<unsigned int> fluid_to_solid(fluid_faces.size());
    for (unsigned int i = 0; i < fluid_faces.size(); ++i) {
      const auto key = face_key<dim>(fluid_faces[i].first->face(fluid_faces[i].second));
      const auto found = solid_face_by_key.find(key);
      if (found == solid_face_by_key.end()) {
        throw std::runtime_error("cht: the fluid and solid interface faces do not match; the "
                                 "meshes must match node to node");
      }
      fluid_to_solid[i] = found->second;
    }

    // Interface temperature, one entry per interface vertex.
    InterfaceField<dim> interface_temperature;
    for (const auto &[cell, face] : fluid_faces) {
      for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
        interface_temperature.emplace(point_key(cell->face(face)->vertex(v)), inlet_temperature);
      }
    }

    // ---- Coupling loop ------------------------------------------------------
    const dealii::QGauss<dim - 1> face_quadrature(2);
    const dealii::QGaussLobatto<dim - 1> vertex_quadrature(2);

    dealii::FEFaceValues<dim> fluid_face_flux(fluid_mapping, *fluid.fe, face_quadrature,
                                              dealii::update_values | dealii::update_gradients |
                                                  dealii::update_JxW_values);
    dealii::FEFaceValues<dim> fluid_face_values(fluid_mapping, *fluid.fe, face_quadrature,
                                                dealii::update_values | dealii::update_gradients |
                                                    dealii::update_normal_vectors |
                                                    dealii::update_JxW_values);
    dealii::FEFaceValues<dim> fluid_face_trace(fluid_mapping, *fluid.fe, vertex_quadrature,
                                               dealii::update_values |
                                                   dealii::update_quadrature_points);
    dealii::FEFaceValues<dim> solid_face_flux(
        solid_mapping, *solid.fe, face_quadrature,
        dealii::update_gradients | dealii::update_normal_vectors | dealii::update_JxW_values);
    dealii::FEFaceValues<dim> solid_face_flux_reversed(
        solid_mapping, *solid.fe, reversed_face_quadrature<dim>(face_quadrature),
        dealii::update_gradients | dealii::update_normal_vectors | dealii::update_JxW_values);

    const unsigned int face_n_q_points = face_quadrature.size();
    const unsigned int fluid_dofs_per_cell = fluid.fe->n_dofs_per_cell();
    std::vector<dealii::types::global_dof_index> fluid_local_dof_indices(fluid_dofs_per_cell);
    std::vector<dealii::Tensor<1, dim>> solid_gradients(face_n_q_points);
    std::vector<double> fluid_trace(vertex_quadrature.size());

    double omega = relaxation_factor;
    double previous_omega = omega;
    InterfaceField<dim> previous_increment;
    bool converged = false;
    double residual = 1.0;
    unsigned int iteration = 0;
    double interface_heat_flow = 0.0;
    InterfaceField<dim> increment;

    for (iteration = 1; iteration <= max_coupling_iterations; ++iteration) {
      if (cancelled_.load()) {
        throw std::runtime_error("cht solve cancelled");
      }

      // Solid solve with the interface temperature as Dirichlet data.
      solid.solve(interface_temperature, max_linear_iterations);

      // Solid normal heat flux on the interface, transferred to the fluid
      // energy equation as a Neumann load.
      dealii::Vector<double> interface_rhs(fluid.dof_handler.n_dofs());
      interface_heat_flow = 0.0;
      for (unsigned int i = 0; i < fluid_faces.size(); ++i) {
        const auto &[fluid_cell, fluid_face] = fluid_faces[i];
        const auto &[solid_cell, solid_face] = solid_faces[fluid_to_solid[i]];

        const auto &fluid_vertex_0 = fluid_cell->face(fluid_face)->vertex(0);
        const auto &solid_vertex_0 = solid_cell->face(solid_face)->vertex(0);
        const bool reversed = !(fluid_vertex_0 == solid_vertex_0);

        fluid_face_flux.reinit(fluid_cell, fluid_face);
        if (reversed) {
          solid_face_flux_reversed.reinit(solid_cell, solid_face);
        } else {
          solid_face_flux.reinit(solid_cell, solid_face);
        }
        const auto &solid_values =
            reversed ? static_cast<const dealii::FEFaceValues<dim> &>(solid_face_flux_reversed)
                     : static_cast<const dealii::FEFaceValues<dim> &>(solid_face_flux);
        solid_values.get_function_gradients(solid.solution, solid_gradients);

        dealii::Vector<double> face_rhs(fluid_dofs_per_cell);
        for (unsigned int q = 0; q < face_n_q_points; ++q) {
          // Heat flux from the solid into the fluid: -k_s grad(T_s) . n_s.
          const double heat_flux =
              -solid_conductivity * (solid_gradients[q] * solid_values.normal_vector(q));
          interface_heat_flow += heat_flux * fluid_face_flux.JxW(q);
          for (unsigned int k = 0; k < fluid_dofs_per_cell; ++k) {
            face_rhs(k) +=
                heat_flux * fluid_face_flux[temperature].value(k, q) * fluid_face_flux.JxW(q);
          }
        }
        fluid_cell->get_dof_indices(fluid_local_dof_indices);
        fluid.temperature_constraints.distribute_local_to_global(face_rhs, fluid_local_dof_indices,
                                                                 interface_rhs);
      }

      // Fluid energy solve with the transferred flux.
      fluid.solve_temperature(interface_rhs, max_linear_iterations);

      // Fluid interface temperature at the interface vertices.
      InterfaceField<dim> fluid_temperature;
      for (const auto &[cell, face] : fluid_faces) {
        fluid_face_trace.reinit(cell, face);
        fluid_face_trace[temperature].get_function_values(fluid.temperature_solution, fluid_trace);
        for (unsigned int q = 0; q < vertex_quadrature.size(); ++q) {
          const dealii::Point<dim> &point = fluid_face_trace.quadrature_point(q);
          unsigned int closest = dealii::numbers::invalid_unsigned_int;
          double closest_distance = std::numeric_limits<double>::max();
          for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
            const double distance = point.distance_square(cell->face(face)->vertex(v));
            if (distance < closest_distance) {
              closest_distance = distance;
              closest = v;
            }
          }
          if (closest == dealii::numbers::invalid_unsigned_int || closest_distance > 1e-20) {
            throw std::runtime_error("cht: cannot match an interface quadrature point to a vertex");
          }
          fluid_temperature[point_key(cell->face(face)->vertex(closest))] = fluid_trace[q];
        }
      }
      if (fluid_temperature.size() != interface_temperature.size()) {
        throw std::runtime_error("cht: interface vertex mismatch between fluid and solid");
      }

      increment = field_difference(fluid_temperature, interface_temperature);
      const double increment_norm = field_norm(increment);
      const double fluid_norm = field_norm(fluid_temperature);
      residual = increment_norm / std::max(fluid_norm, 1e-30);

      if (residual <= tolerance) {
        converged = true;
        break;
      }

      if (relaxation == "aitken" && iteration > 1) {
        const InterfaceField<dim> change = field_difference(increment, previous_increment);
        const double denominator = field_dot(change, change);
        if (denominator > 0.0) {
          omega = -previous_omega * field_dot(previous_increment, change) / denominator;
          omega = std::clamp(omega, aitken_min, aitken_max);
        }
      }
      previous_increment = increment;
      previous_omega = omega;
      field_add_scaled(interface_temperature, increment, omega);
    }

    if (!converged) {
      throw std::runtime_error(
          "cht: coupling did not converge in " + std::to_string(max_coupling_iterations) +
          " iterations (relative interface residual " + std::to_string(residual) + ")");
    }

    coupling_iterations_ = iteration;
    coupling_residual_ = residual;
    interface_temperature_jump_ = field_max_norm(increment);
    interface_heat_flow_ = interface_heat_flow;
    temperature_l2_norm_ = fluid.temperature_solution.l2_norm();
    velocity_l2_norm_ = fluid.velocity_l2;
    pressure_l2_norm_ = fluid.pressure_l2;
    outflow_ = fluid.outflow;

    // Length-weighted mean interface temperature.
    double weighted_temperature = 0.0;
    double total_length = 0.0;
    for (const auto &[cell, face] : fluid_faces) {
      const double length = cell->face(face)->diameter();
      total_length += length;
      for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
        weighted_temperature += length *
                                interface_temperature.at(point_key(cell->face(face)->vertex(v))) /
                                cell->face(face)->n_vertices();
      }
    }
    mean_interface_temperature_ = total_length > 0.0 ? weighted_temperature / total_length : 0.0;

    // ---- Energy diagnostics -------------------------------------------------
    // Every flux is positive when energy leaves the system. The interface is
    // internal and is excluded: the outer boundary of the coupled problem is
    // made of the fluid boundaries and the solid outer boundaries.
    double inlet_flow = 0.0;
    double outlet_flow = 0.0;
    double fluid_outer_flow = 0.0;
    std::vector<dealii::Tensor<1, dim>> face_velocity(face_n_q_points);
    std::vector<double> face_temperature(face_n_q_points);
    std::vector<dealii::Tensor<1, dim>> face_temperature_gradient(face_n_q_points);

    for (const auto &cell : fluid.dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() == interface_id) {
          continue;
        }
        const dealii::types::boundary_id id = cell->face(face)->boundary_id();
        fluid_face_values.reinit(cell, face);
        fluid_face_values[temperature].get_function_values(fluid.temperature_solution,
                                                           face_temperature);
        fluid_face_values[temperature].get_function_gradients(fluid.temperature_solution,
                                                              face_temperature_gradient);
        fluid_face_values[velocity].get_function_values(fluid.stokes_solution, face_velocity);
        for (unsigned int q = 0; q < face_n_q_points; ++q) {
          const dealii::Tensor<1, dim> &normal = fluid_face_values.normal_vector(q);
          const double advective = (face_velocity[q] * normal) * face_temperature[q];
          const double conductive =
              -fluid_material.conductivity * (face_temperature_gradient[q] * normal);
          fluid_outer_flow += (advective + conductive) * fluid_face_values.JxW(q);
          if (boundary.inlet_peaks.count(id) != 0) {
            inlet_flow += (advective + conductive) * fluid_face_values.JxW(q);
          } else if (boundary.outlets.count(id) != 0) {
            outlet_flow += (advective + conductive) * fluid_face_values.JxW(q);
          }
        }
      }
    }
    inlet_heat_flow_ = inlet_flow;
    outlet_heat_flow_ = outlet_flow;

    // Solid outer boundaries: conductive flux leaving the solid.
    double solid_outer_flow = 0.0;
    {
      dealii::FEFaceValues<dim> solid_face_values(
          solid_mapping, *solid.fe, face_quadrature,
          dealii::update_gradients | dealii::update_normal_vectors | dealii::update_JxW_values);
      std::vector<dealii::Tensor<1, dim>> gradients(face_n_q_points);
      for (const auto &cell : solid.dof_handler.active_cell_iterators()) {
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() == interface_id) {
            continue;
          }
          solid_face_values.reinit(cell, face);
          solid_face_values.get_function_gradients(solid.solution, gradients);
          for (unsigned int q = 0; q < face_n_q_points; ++q) {
            solid_outer_flow -= solid_conductivity *
                                (gradients[q] * solid_face_values.normal_vector(q)) *
                                solid_face_values.JxW(q);
          }
        }
      }
    }
    energy_imbalance_ = fluid_outer_flow + solid_outer_flow;

    // Fluid-side interface heat flow, for the flux balance.
    double fluid_interface_flow = 0.0;
    {
      dealii::FEFaceValues<dim> fluid_interface_values(
          fluid_mapping, *fluid.fe, face_quadrature,
          dealii::update_gradients | dealii::update_normal_vectors | dealii::update_JxW_values);
      std::vector<dealii::Tensor<1, dim>> gradients(face_n_q_points);
      for (const auto &[cell, face] : fluid_faces) {
        fluid_interface_values.reinit(cell, face);
        fluid_interface_values[temperature].get_function_gradients(fluid.temperature_solution,
                                                                   gradients);
        for (unsigned int q = 0; q < face_n_q_points; ++q) {
          // Into the fluid: k_f grad(T) . n_fluid.
          fluid_interface_flow += fluid_material.conductivity *
                                  (gradients[q] * fluid_interface_values.normal_vector(q)) *
                                  fluid_interface_values.JxW(q);
        }
      }
    }
    fluid_interface_heat_flow_ = fluid_interface_flow;
    interface_flux_residual_ = std::abs(fluid_interface_flow - interface_heat_flow_) /
                               std::max(std::abs(interface_heat_flow_), 1e-30);

    // ---- Output -------------------------------------------------------------
    if (const std::filesystem::path parent = std::filesystem::path(output_path_).parent_path();
        !parent.empty()) {
      std::filesystem::create_directories(parent);
    }

    {
      dealii::Vector<double> combined(fluid.stokes_solution);
      combined += fluid.temperature_solution;

      dealii::DataOut<dim> data_out;
      data_out.attach_dof_handler(fluid.dof_handler);
      std::vector<std::string> solution_names(dim, "velocity");
      solution_names.emplace_back("pressure");
      solution_names.emplace_back("temperature");
      std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretation(
          dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
      interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);
      interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);
      data_out.add_data_vector(combined, solution_names, dealii::DataOut<dim>::type_dof_data,
                               interpretation);
      data_out.build_patches(fluid_mapping, degree);

      dealii::DataOutBase::VtkFlags vtk_flags;
      vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
      data_out.set_flags(vtk_flags);

      std::ofstream output{std::filesystem::path(output_path_)};
      if (!output) {
        throw std::runtime_error("cannot open output file '" + output_path_ + "'");
      }
      data_out.write_vtu(output);
      if (!output) {
        throw std::runtime_error("failed to write output file '" + output_path_ + "'");
      }
    }

    {
      dealii::DataOut<dim> data_out;
      data_out.attach_dof_handler(solid.dof_handler);
      data_out.add_data_vector(solid.solution, std::vector<std::string>{"temperature"});
      data_out.build_patches(solid_mapping, 1);

      dealii::DataOutBase::VtkFlags vtk_flags;
      vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
      data_out.set_flags(vtk_flags);

      std::ofstream output{std::filesystem::path(solid_output_path_)};
      if (!output) {
        throw std::runtime_error("cannot open output file '" + solid_output_path_ + "'");
      }
      data_out.write_vtu(output);
      if (!output) {
        throw std::runtime_error("failed to write output file '" + solid_output_path_ + "'");
      }
    }
  }
}

template class ConjugateHeatTransfer<2>;
template class ConjugateHeatTransfer<3>;

} // namespace fem
