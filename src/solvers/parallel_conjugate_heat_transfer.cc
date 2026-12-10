#include <fem/solvers/parallel_conjugate_heat_transfer.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function.h>
#include <deal.II/base/function_lib.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/point.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/distributed/fully_distributed_tria.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/component_mask.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria_description.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/petsc_solver.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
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

// The study parsing below mirrors the serial ConjugateHeatTransfer backend so
// that both accept exactly the same study vocabulary. Keep the two in sync.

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

BoundaryConditions parse_boundary_conditions(
    const Study &study, const std::map<std::string, dealii::types::boundary_id> &id_by_name,
    const std::set<dealii::types::boundary_id> &fluid_sides,
    const std::set<dealii::types::boundary_id> &solid_sides, const double default_inflow) {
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

    const bool is_fluid = fluid_sides.count(id) != 0;
    const bool is_solid = solid_sides.count(id) != 0;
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

/// Broadcasts every field of @p study from rank 0.
Study broadcast_study(const Study &study, const MPI_Comm comm) {
  Study result;
  result.module = static_cast<ModuleId>(
      dealii::Utilities::MPI::broadcast(comm, static_cast<int>(study.module), 0));
  result.mesh_path = dealii::Utilities::MPI::broadcast(comm, study.mesh_path, 0);
  result.materials = dealii::Utilities::MPI::broadcast(comm, study.materials, 0);
  result.boundary_conditions =
      dealii::Utilities::MPI::broadcast(comm, study.boundary_conditions, 0);
  result.solver_parameters = dealii::Utilities::MPI::broadcast(comm, study.solver_parameters, 0);
  return result;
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
    throw std::runtime_error("parallel cht: cannot allocate an interface boundary id");
  }
  return static_cast<dealii::types::boundary_id>(next + 1);
}

/// Copies the cells of one material id of @p full into @p sub. Faces shared
/// with the other subdomain become boundary faces with @p interface_id.
///
/// This is the serial extraction of the ConjugateHeatTransfer backend, reused
/// on rank 0 before the submesh is distributed.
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
              "parallel cht: refined meshes are not supported, the interface needs a matching "
              "mesh");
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
        throw std::runtime_error("parallel cht: only 2d meshes are supported");
      }
    }
  }

  if (cells.empty()) {
    throw std::runtime_error("parallel cht: subdomain " + std::to_string(material) +
                             " has no cells");
  }
  sub.clear();
  sub.create_triangulation(vertices, cells, subcell);
}

/// Parabolic inflow on one boundary, as in the serial backend: the normal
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

/// Canonical index of the face quadrature point @p q: faces are oriented by
/// their sorted vertices, so the two cells sharing a face agree on the index
/// even when their local vertex order is reversed. The quadrature is
/// symmetric, so the mirrored point of a reversed face has index
/// `n_q_points - 1 - q` (tensor-product Gauss points, a line in 2d).
template <int dim>
unsigned int canonical_face_quadrature_index(const auto &face, const unsigned int q,
                                             const unsigned int n_q_points) {
  if (face->n_vertices() != 2) {
    throw std::runtime_error("parallel cht: only 2d meshes are supported");
  }
  const bool reversed = point_key(face->vertex(0)) > point_key(face->vertex(1));
  return reversed ? n_q_points - 1 - q : q;
}

/// Axis-aligned extent of one boundary or of the whole mesh.
template <int dim> struct BoundaryBox {
  dealii::Point<dim> lower;
  dealii::Point<dim> upper;
};

template <int dim> BoundaryBox<dim> empty_box() {
  BoundaryBox<dim> box;
  for (unsigned int d = 0; d < dim; ++d) {
    box.lower[d] = std::numeric_limits<double>::max();
    box.upper[d] = std::numeric_limits<double>::lowest();
  }
  return box;
}

/// Bounding box of the whole mesh, from the vertices of the locally owned
/// active cells, reduced over ranks.
template <int dim>
BoundaryBox<dim> mesh_bounding_box(const dealii::DoFHandler<dim> &dof_handler,
                                   const MPI_Comm comm) {
  BoundaryBox<dim> box = empty_box<dim>();
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (!cell->is_locally_owned()) {
      continue;
    }
    for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
      const dealii::Point<dim> &vertex = cell->vertex(v);
      for (unsigned int d = 0; d < dim; ++d) {
        box.lower[d] = std::min(box.lower[d], vertex[d]);
        box.upper[d] = std::max(box.upper[d], vertex[d]);
      }
    }
  }
  for (unsigned int d = 0; d < dim; ++d) {
    box.lower[d] = dealii::Utilities::MPI::min(box.lower[d], comm);
    box.upper[d] = dealii::Utilities::MPI::max(box.upper[d], comm);
  }
  return box;
}

/// Bounding box of one boundary, from the faces of the locally owned active
/// cells, reduced over ranks.
template <int dim>
BoundaryBox<dim> boundary_box(const dealii::DoFHandler<dim> &dof_handler, const MPI_Comm comm,
                              const dealii::types::boundary_id id) {
  BoundaryBox<dim> box = empty_box<dim>();
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (!cell->is_locally_owned()) {
      continue;
    }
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
    }
  }
  for (unsigned int d = 0; d < dim; ++d) {
    box.lower[d] = dealii::Utilities::MPI::min(box.lower[d], comm);
    box.upper[d] = dealii::Utilities::MPI::max(box.upper[d], comm);
  }
  if (!(box.lower[0] <= box.upper[0])) {
    throw std::runtime_error("boundary id " + std::to_string(static_cast<unsigned int>(id)) +
                             " has no faces in the mesh");
  }
  return box;
}

/// Every boundary id of @p triangulation, gathered over ranks.
template <int dim>
std::set<dealii::types::boundary_id>
gather_boundary_ids(const dealii::Triangulation<dim> &triangulation, const MPI_Comm comm) {
  std::vector<unsigned int> local_ids;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    if (!cell->is_locally_owned()) {
      continue;
    }
    for (const unsigned int face : cell->face_indices()) {
      if (cell->face(face)->at_boundary()) {
        local_ids.push_back(static_cast<unsigned int>(cell->face(face)->boundary_id()));
      }
    }
  }
  std::sort(local_ids.begin(), local_ids.end());
  local_ids.erase(std::unique(local_ids.begin(), local_ids.end()), local_ids.end());

  std::set<dealii::types::boundary_id> ids;
  for (const auto &part : dealii::Utilities::MPI::all_gather(comm, local_ids)) {
    for (const unsigned int id : part) {
      ids.insert(static_cast<dealii::types::boundary_id>(id));
    }
  }
  return ids;
}

/// Sorted, unique interface vertex keys from a flat list of coordinates,
/// gathered over ranks.
template <int dim>
std::vector<std::array<double, dim>> gather_interface_vertices(const MPI_Comm comm,
                                                               const std::vector<double> &local) {
  std::vector<double> gathered;
  for (const auto &part : dealii::Utilities::MPI::all_gather(comm, local)) {
    gathered.insert(gathered.end(), part.begin(), part.end());
  }
  std::vector<std::array<double, dim>> vertices;
  for (std::size_t i = 0; i + dim <= gathered.size(); i += dim) {
    std::array<double, dim> key;
    for (unsigned int d = 0; d < dim; ++d) {
      key[d] = gathered[i + d];
    }
    vertices.push_back(key);
  }
  std::sort(vertices.begin(), vertices.end());
  vertices.erase(std::unique(vertices.begin(), vertices.end()), vertices.end());
  return vertices;
}

/// Index of @p key in the sorted interface vertex list.
template <int dim>
unsigned int find_interface_vertex(const std::vector<std::array<double, dim>> &vertices,
                                   const std::array<double, dim> &key) {
  const auto found = std::lower_bound(vertices.begin(), vertices.end(), key);
  if (found == vertices.end() || !(*found == key)) {
    throw std::runtime_error("parallel cht: interface vertex without matching entry; the "
                             "fluid and solid meshes must match node to node");
  }
  return static_cast<unsigned int>(found - vertices.begin());
}

// Interface fields are replicated vectors over the global interface vertices.

double field_max_norm(const std::vector<double> &field) {
  double maximum = 0.0;
  for (const double value : field) {
    maximum = std::max(maximum, std::abs(value));
  }
  return maximum;
}

double field_dot(const std::vector<double> &a, const std::vector<double> &b) {
  double dot = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    dot += a[i] * b[i];
  }
  return dot;
}

std::vector<double> field_difference(const std::vector<double> &a, const std::vector<double> &b) {
  std::vector<double> difference(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) {
    difference[i] = a[i] - b[i];
  }
  return difference;
}

void field_add_scaled(std::vector<double> &a, const std::vector<double> &b, const double factor) {
  for (std::size_t i = 0; i < a.size(); ++i) {
    a[i] += factor * b[i];
  }
}

/// Fluid subproblem of the parallel CHT: Stokes flow and advective-diffusive
/// energy on the distributed fluid submesh, sharing one FESystem
/// `FESystem(FE_Q(degree)^dim, FE_Q(degree - 1), FE_Q(1))` so that the
/// velocity, the pressure and the temperature are written to one PVTU.
template <int dim> struct ParallelFluidProblem {
  MPI_Comm comm;
  dealii::parallel::fullydistributed::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  const double viscosity;
  const double conductivity;
  const unsigned int degree;
  const BoundaryConditions &boundary;
  const double inlet_temperature;
  const dealii::types::boundary_id interface_id;
  const std::set<dealii::types::boundary_id> &boundary_ids;

  std::unique_ptr<dealii::FE_Q<dim>> velocity_fe;
  std::unique_ptr<dealii::FE_Q<dim>> pressure_fe;
  std::unique_ptr<dealii::FE_Q<dim>> temperature_fe;
  std::unique_ptr<dealii::FESystem<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  dealii::IndexSet locally_owned_dofs;
  dealii::IndexSet locally_relevant_dofs;
  dealii::AffineConstraints<double> stokes_constraints;
  dealii::AffineConstraints<double> temperature_constraints;
  dealii::PETScWrappers::MPI::SparseMatrix stokes_matrix;
  dealii::PETScWrappers::MPI::SparseMatrix temperature_matrix;
  dealii::PETScWrappers::MPI::Vector stokes_solution;
  dealii::PETScWrappers::MPI::Vector stokes_solution_relevant;
  dealii::PETScWrappers::MPI::Vector temperature_solution;
  dealii::PETScWrappers::MPI::Vector temperature_solution_relevant;
  dealii::PETScWrappers::MPI::Vector temperature_rhs;

  double velocity_l2 = 0.0;
  double pressure_l2 = 0.0;
  double outflow = 0.0;

  ParallelFluidProblem(MPI_Comm comm_in,
                       dealii::parallel::fullydistributed::Triangulation<dim> &tria_in,
                       const dealii::Mapping<dim> &mapping_in, const unsigned int degree_in,
                       const double viscosity_in, const double conductivity_in,
                       const BoundaryConditions &boundary_in, const double inlet_temperature_in,
                       const dealii::types::boundary_id interface_id_in,
                       const std::set<dealii::types::boundary_id> &boundary_ids_in)
      : comm(comm_in), triangulation(tria_in), mapping(mapping_in), viscosity(viscosity_in),
        conductivity(conductivity_in), degree(degree_in), boundary(boundary_in),
        inlet_temperature(inlet_temperature_in), interface_id(interface_id_in),
        boundary_ids(boundary_ids_in), dof_handler(tria_in) {
    velocity_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
    pressure_fe = std::make_unique<dealii::FE_Q<dim>>(degree - 1);
    temperature_fe = std::make_unique<dealii::FE_Q<dim>>(1);
    fe = std::make_unique<dealii::FESystem<dim>>(*velocity_fe, dim, *pressure_fe, 1,
                                                 *temperature_fe, 1);
    dof_handler.distribute_dofs(*fe);
    locally_owned_dofs = dof_handler.locally_owned_dofs();
    locally_relevant_dofs = dealii::DoFTools::extract_locally_relevant_dofs(dof_handler);
    build_stokes_constraints();
    build_temperature_constraints();
    reinit_matrices();
    stokes_solution.reinit(locally_owned_dofs, comm);
    stokes_solution_relevant.reinit(locally_owned_dofs, locally_relevant_dofs, comm);
    temperature_solution.reinit(locally_owned_dofs, comm);
    temperature_solution_relevant.reinit(locally_owned_dofs, locally_relevant_dofs, comm);
    temperature_rhs.reinit(locally_owned_dofs, comm);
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

  void reinit_matrix(dealii::PETScWrappers::MPI::SparseMatrix &matrix,
                     const dealii::AffineConstraints<double> &constraints) {
    dealii::DynamicSparsityPattern dsp(locally_relevant_dofs);
    dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                            /*keep_constrained_dofs=*/false);
    dealii::SparsityTools::distribute_sparsity_pattern(dsp, locally_owned_dofs, comm,
                                                       locally_relevant_dofs);
    matrix.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
  }

  void reinit_matrices() {
    reinit_matrix(stokes_matrix, stokes_constraints);
    reinit_matrix(temperature_matrix, temperature_constraints);
  }

  void build_stokes_constraints() {
    stokes_constraints.reinit(locally_owned_dofs, locally_relevant_dofs);

    const dealii::ComponentMask velocity_components = velocity_mask();
    const dealii::ComponentMask pressure_components = pressure_mask();

    const dealii::Functions::ZeroFunction<dim> zero_velocity(dim + 2);
    const BoundaryBox<dim> domain = mesh_bounding_box(dof_handler, comm);
    dealii::Point<dim> domain_center;
    for (unsigned int d = 0; d < dim; ++d) {
      domain_center[d] = 0.5 * (domain.lower[d] + domain.upper[d]);
    }

    bool has_velocity_condition = false;
    for (const dealii::types::boundary_id id : boundary_ids) {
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
      const BoundaryBox<dim> box = boundary_box(dof_handler, comm, id);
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
    // constant: pin one pressure degree of freedom. The pinned dof is the
    // smallest pressure dof of the locally owned cells, reduced over ranks so
    // every rank agrees on it; every rank that holds it (owned or ghost) adds
    // the same identity line, which keeps the constraints consistent.
    if (boundary.pressure.empty()) {
      const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
      std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
      dealii::types::global_dof_index local_pin = dealii::numbers::invalid_dof_index;
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        if (!cell->is_locally_owned()) {
          continue;
        }
        cell->get_dof_indices(local_dof_indices);
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          if (fe->system_to_component_index(i).first == dim) {
            local_pin = std::min(local_pin, local_dof_indices[i]);
          }
        }
      }
      const dealii::types::global_dof_index pin = dealii::Utilities::MPI::min(local_pin, comm);
      if (pin == dealii::numbers::invalid_dof_index) {
        throw std::runtime_error("parallel cht: the fluid mesh has no pressure degrees of freedom");
      }
      if (locally_relevant_dofs.is_element(pin)) {
        stokes_constraints.add_line(pin);
      }
    }

    // The temperature block is inactive in the Stokes solve.
    const dealii::IndexSet temperature_dofs =
        dealii::DoFTools::extract_dofs(dof_handler, temperature_mask());
    for (const auto dof : temperature_dofs) {
      stokes_constraints.add_line(dof);
    }
    stokes_constraints.close();
  }

  void build_temperature_constraints() {
    temperature_constraints.reinit(locally_owned_dofs, locally_relevant_dofs);

    const dealii::ComponentMask temperature_components = temperature_mask();
    for (const dealii::types::boundary_id id : boundary_ids) {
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
    stokes_matrix = 0.0;
    stokes_solution = 0.0;
    dealii::PETScWrappers::MPI::Vector system_rhs(locally_owned_dofs, comm);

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
      if (!cell->is_locally_owned()) {
        continue;
      }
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
                                                    stokes_matrix, system_rhs);
    }

    stokes_matrix.compress(dealii::VectorOperation::add);
    system_rhs.compress(dealii::VectorOperation::add);

    // Direct parallel factorization: the saddle point matrix is symmetric but
    // indefinite, so MUMPS uses its unsymmetric (LU) path with pivoting.
    dealii::SolverControl solver_control(1, 0.0);
    dealii::PETScWrappers::SparseDirectMUMPS direct_solver(solver_control);
    direct_solver.set_symmetric_mode(false);
    direct_solver.solve(stokes_matrix, stokes_solution, system_rhs);
    stokes_constraints.distribute(stokes_solution);
    stokes_solution_relevant = stokes_solution;

    // Norms and net outflow.
    std::vector<dealii::Tensor<1, dim>> velocity_values(n_q_points);
    std::vector<double> pressure_values(n_q_points);
    double velocity_square = 0.0;
    double pressure_square = 0.0;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      fe_values.reinit(cell);
      fe_values[velocity].get_function_values(stokes_solution_relevant, velocity_values);
      fe_values[pressure].get_function_values(stokes_solution_relevant, pressure_values);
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
        if (!cell->is_locally_owned()) {
          continue;
        }
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() ||
              boundary.outlets.count(cell->face(face)->boundary_id()) == 0) {
            continue;
          }
          fe_face_values.reinit(cell, face);
          fe_face_values[velocity].get_function_values(stokes_solution_relevant,
                                                       face_velocity_values);
          for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
            net_outflow +=
                (face_velocity_values[q] * fe_face_values.normal_vector(q)) * fe_face_values.JxW(q);
          }
        }
      }
    }

    velocity_l2 = std::sqrt(dealii::Utilities::MPI::sum(velocity_square, comm));
    pressure_l2 = std::sqrt(dealii::Utilities::MPI::sum(pressure_square, comm));
    outflow = dealii::Utilities::MPI::sum(net_outflow, comm);
  }

  /// Energy matrix and base right-hand side, from the Stokes velocity.
  /// Inhomogeneous temperature boundary values enter the base right-hand
  /// side; the interface Neumann load is added per coupling iteration.
  void assemble_temperature_system() {
    temperature_matrix = 0.0;
    temperature_rhs = 0.0;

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
      if (!cell->is_locally_owned()) {
        continue;
      }
      fe_values.reinit(cell);
      fe_values[velocity].get_function_values(stokes_solution_relevant, velocity_values);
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
    temperature_matrix.compress(dealii::VectorOperation::add);
    temperature_rhs.compress(dealii::VectorOperation::add);
  }

  /// Energy solve with the given interface Neumann load. The advection term
  /// makes the matrix non-symmetric: MUMPS uses its unsymmetric (LU) path.
  void solve_temperature(const dealii::PETScWrappers::MPI::Vector &interface_rhs) {
    dealii::PETScWrappers::MPI::Vector rhs(locally_owned_dofs, comm);
    rhs = temperature_rhs;
    rhs += interface_rhs;
    temperature_solution = 0.0;

    dealii::SolverControl solver_control(1, 0.0);
    dealii::PETScWrappers::SparseDirectMUMPS direct_solver(solver_control);
    direct_solver.set_symmetric_mode(false);
    direct_solver.solve(temperature_matrix, temperature_solution, rhs);
    temperature_constraints.distribute(temperature_solution);
    temperature_solution_relevant = temperature_solution;
  }
};

/// Solid subproblem of the parallel CHT: steady conduction on the distributed
/// solid submesh with Dirichlet interface temperatures and the named boundary
/// conditions.
template <int dim> struct ParallelSolidProblem {
  MPI_Comm comm;
  dealii::parallel::fullydistributed::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  const double conductivity;
  const BoundaryConditions &boundary;
  const dealii::types::boundary_id interface_id;
  const std::vector<std::array<double, dim>> &interface_vertices;

  std::unique_ptr<dealii::FE_Q<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  dealii::IndexSet locally_owned_dofs;
  dealii::IndexSet locally_relevant_dofs;
  dealii::PETScWrappers::MPI::Vector solution;
  dealii::PETScWrappers::MPI::Vector solution_relevant;

  ParallelSolidProblem(MPI_Comm comm_in,
                       dealii::parallel::fullydistributed::Triangulation<dim> &tria_in,
                       const dealii::Mapping<dim> &mapping_in, const double conductivity_in,
                       const BoundaryConditions &boundary_in,
                       const dealii::types::boundary_id interface_id_in,
                       const std::vector<std::array<double, dim>> &interface_vertices_in)
      : comm(comm_in), triangulation(tria_in), mapping(mapping_in), conductivity(conductivity_in),
        boundary(boundary_in), interface_id(interface_id_in),
        interface_vertices(interface_vertices_in), dof_handler(tria_in) {
    fe = std::make_unique<dealii::FE_Q<dim>>(1);
    dof_handler.distribute_dofs(*fe);
    locally_owned_dofs = dof_handler.locally_owned_dofs();
    locally_relevant_dofs = dealii::DoFTools::extract_locally_relevant_dofs(dof_handler);
    solution.reinit(locally_owned_dofs, comm);
    solution_relevant.reinit(locally_owned_dofs, locally_relevant_dofs, comm);
  }

  void solve(const std::vector<double> &interface_temperature) {
    solution = 0.0;
    dealii::AffineConstraints<double> constraints;
    constraints.reinit(locally_owned_dofs, locally_relevant_dofs);

    for (const auto &[id, value] : boundary.solid_temperature) {
      const dealii::Functions::ConstantFunction<dim> prescribed(value);
      dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, prescribed,
                                                       constraints);
    }

    // Interface Dirichlet values, collected per DoF (Q1: interface DoFs are
    // the interface vertices). Every rank visits its owned and ghost cells so
    // that all ranks assembling a cell agree on the constraints of its dofs;
    // the interface temperature is replicated, so the values agree too.
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
          continue;
        }
        for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
          const auto key = point_key(cell->face(face)->vertex(v));
          const unsigned int index = find_interface_vertex<dim>(interface_vertices, key);
          unsigned int local_vertex = dealii::numbers::invalid_unsigned_int;
          for (unsigned int lv = 0; lv < cell->n_vertices(); ++lv) {
            if (cell->vertex_index(lv) == cell->face(face)->vertex_index(v)) {
              local_vertex = lv;
              break;
            }
          }
          if (local_vertex == dealii::numbers::invalid_unsigned_int) {
            throw std::runtime_error("parallel cht: interface face vertex not found in its cell");
          }
          const dealii::types::global_dof_index dof = cell->vertex_dof_index(local_vertex, 0);
          if (!locally_relevant_dofs.is_element(dof)) {
            continue;
          }
          constraints.add_line(dof);
          constraints.set_inhomogeneity(dof, interface_temperature[index]);
        }
      }
    }
    constraints.close();

    dealii::DynamicSparsityPattern dsp(locally_relevant_dofs);
    dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                            /*keep_constrained_dofs=*/false);
    dealii::SparsityTools::distribute_sparsity_pattern(dsp, locally_owned_dofs, comm,
                                                       locally_relevant_dofs);
    dealii::PETScWrappers::MPI::SparseMatrix matrix;
    matrix.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
    dealii::PETScWrappers::MPI::Vector rhs(locally_owned_dofs, comm);

    const dealii::QGauss<dim> quadrature(2);
    dealii::FEValues<dim> fe_values(mapping, *fe, quadrature,
                                    dealii::update_gradients | dealii::update_JxW_values);
    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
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
        if (!cell->is_locally_owned()) {
          continue;
        }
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

    matrix.compress(dealii::VectorOperation::add);
    rhs.compress(dealii::VectorOperation::add);

    dealii::SolverControl solver_control(1, 0.0);
    dealii::PETScWrappers::SparseDirectMUMPS direct_solver(solver_control);
    direct_solver.set_symmetric_mode(false);
    direct_solver.solve(matrix, solution, rhs);
    constraints.distribute(solution);
    solution_relevant = solution;
  }
};

} // namespace

template <int dim>
ParallelConjugateHeatTransfer<dim>::ParallelConjugateHeatTransfer(MPI_Comm communicator)
    : communicator_(communicator) {}

template <int dim> const BackendInfo &ParallelConjugateHeatTransfer<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-parallel-cht";
    info.name = "deal.II MPI Conjugate Heat Transfer";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void ParallelConjugateHeatTransfer<dim>::prepare(const Study &study) {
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

template <int dim> void ParallelConjugateHeatTransfer<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ParallelConjugateHeatTransfer::run() called before prepare()");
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
  temperature_l2_norm_ = 0.0;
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

template <int dim> void ParallelConjugateHeatTransfer<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ParallelConjugateHeatTransfer<dim>::status() const {
  return status_;
}

template <int dim> void ParallelConjugateHeatTransfer<dim>::solve() {
  if constexpr (dim != 2) {
    throw std::runtime_error("parallel cht: only 2d meshes are supported");
  } else {
    const MPI_Comm comm = communicator_;
    const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
    const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

    // All ranks work on the same study; broadcasting makes rank 0 authoritative
    // even when only the root process was given a complete study.
    const Study study = broadcast_study(study_, comm);

    // ---- Parameters (same vocabulary as the serial CHT backend) -----------
    double inflow = 1.0;
    if (const auto found = study.solver_parameters.find("inflow");
        found != study.solver_parameters.end()) {
      inflow = parse_double(found->second, "solver parameter 'inflow'");
      if (!(inflow > 0.0)) {
        throw std::runtime_error("solver parameter 'inflow' must be positive, got " +
                                 found->second);
      }
    }
    double inlet_temperature = 0.0;
    if (const auto found = study.solver_parameters.find("inlet_temperature");
        found != study.solver_parameters.end()) {
      inlet_temperature = parse_double(found->second, "solver parameter 'inlet_temperature'");
    }

    unsigned int degree = default_degree;
    if (const auto found = study.solver_parameters.find("degree");
        found != study.solver_parameters.end()) {
      degree = parse_positive_integer(found->second, "solver parameter 'degree'");
    }
    if (degree < 2) {
      throw std::runtime_error("solver parameter 'degree' must be at least 2: Taylor-Hood uses "
                               "a velocity degree of 2 or more");
    }

    unsigned int max_coupling_iterations = default_max_coupling_iterations;
    if (const auto found = study.solver_parameters.find("max_coupling_iterations");
        found != study.solver_parameters.end()) {
      max_coupling_iterations =
          parse_positive_integer(found->second, "solver parameter 'max_coupling_iterations'");
    }
    double tolerance = default_coupling_tolerance;
    if (const auto found = study.solver_parameters.find("tolerance");
        found != study.solver_parameters.end()) {
      tolerance = parse_double(found->second, "solver parameter 'tolerance'");
      if (!(tolerance > 0.0 && tolerance < 1.0)) {
        throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1), got " +
                                 found->second);
      }
    }
    // Accepted for vocabulary compatibility with the serial backend; the
    // direct MUMPS solves do not iterate.
    if (const auto found = study.solver_parameters.find("max_linear_iterations");
        found != study.solver_parameters.end()) {
      (void)parse_positive_integer(found->second, "solver parameter 'max_linear_iterations'");
    }
    std::string relaxation = "aitken";
    if (const auto found = study.solver_parameters.find("relaxation");
        found != study.solver_parameters.end()) {
      relaxation = trim(found->second);
      if (relaxation != "aitken" && relaxation != "fixed") {
        throw std::runtime_error("solver parameter 'relaxation' must be 'aitken' or 'fixed', "
                                 "got '" +
                                 found->second + "'");
      }
    }
    double relaxation_factor =
        relaxation == "fixed" ? default_fixed_relaxation : default_aitken_start;
    if (const auto found = study.solver_parameters.find("relaxation_factor");
        found != study.solver_parameters.end()) {
      relaxation_factor = parse_double(found->second, "solver parameter 'relaxation_factor'");
      if (!(relaxation_factor > 0.0 && relaxation_factor <= 2.0)) {
        throw std::runtime_error("solver parameter 'relaxation_factor' must be in (0, 2], got " +
                                 found->second);
      }
    }

    // The parallel writer emits a PVTU master record, so the default extension
    // differs from the serial backend's `.vtu`.
    std::filesystem::path output_file(study.mesh_path);
    output_file.replace_extension(".pvtu");
    if (const auto found = study.solver_parameters.find("output");
        found != study.solver_parameters.end()) {
      if (trim(found->second).empty()) {
        throw std::runtime_error("solver parameter 'output' is empty");
      }
      output_file = found->second;
      output_file.replace_extension(".pvtu");
    }
    output_path_ = output_file.string();
    std::filesystem::path solid_output_file(output_file);
    solid_output_file.replace_filename(output_file.stem().string() + "_solid" +
                                       output_file.extension().string());
    solid_output_path_ = solid_output_file.string();

    // ---- Subdomain ids and interface boundary id --------------------------
    // The full mesh lives on rank 0 only. Validation errors are broadcast so
    // that every rank throws instead of waiting in a collective.
    std::string preparation_error;
    dealii::types::material_id fluid_id = 0;
    dealii::types::material_id solid_id = 0;
    dealii::types::boundary_id interface_id = 0;
    std::unique_ptr<dealii::Triangulation<dim>> full;
    if (rank == 0) {
      try {
        full = std::make_unique<dealii::Triangulation<dim>>();
        MeshReader<dim> reader(*full);
        reader.read(study.mesh_path);

        std::set<dealii::types::material_id> material_ids;
        for (const auto &cell : full->active_cell_iterators()) {
          material_ids.insert(cell->material_id());
        }
        if (material_ids.size() != 2) {
          throw std::runtime_error(
              "parallel cht: the mesh needs exactly two subdomains (fluid and solid), found " +
              std::to_string(material_ids.size()));
        }
        fluid_id = *material_ids.begin();
        solid_id = *material_ids.rbegin();
        if (const auto found = study.solver_parameters.find("fluid_subdomain");
            found != study.solver_parameters.end()) {
          fluid_id = static_cast<dealii::types::material_id>(
              parse_positive_integer(found->second, "solver parameter 'fluid_subdomain'"));
        }
        if (const auto found = study.solver_parameters.find("solid_subdomain");
            found != study.solver_parameters.end()) {
          solid_id = static_cast<dealii::types::material_id>(
              parse_positive_integer(found->second, "solver parameter 'solid_subdomain'"));
        }
        if (fluid_id == solid_id || material_ids.count(fluid_id) == 0 ||
            material_ids.count(solid_id) == 0) {
          throw std::runtime_error(
              "parallel cht: fluid_subdomain and solid_subdomain must be the two distinct "
              "material ids of the mesh");
        }
        interface_id = fresh_boundary_id(*full);
      } catch (const std::exception &error) {
        preparation_error = error.what();
      }
    }
    preparation_error = dealii::Utilities::MPI::broadcast(comm, preparation_error, 0);
    if (!preparation_error.empty()) {
      throw std::runtime_error(preparation_error);
    }
    fluid_id = dealii::Utilities::MPI::broadcast(comm, fluid_id, 0);
    solid_id = dealii::Utilities::MPI::broadcast(comm, solid_id, 0);
    interface_id = dealii::Utilities::MPI::broadcast(comm, interface_id, 0);

    // Materials and boundary conditions, validated on every rank.
    const FluidMaterial fluid_material = parse_fluid_material(study);
    const double solid_conductivity = parse_solid_conductivity(study);

    // ---- Distributed submeshes -------------------------------------------
    // Rank 0 reads the MSH file (once, above), extracts the fluid and the
    // solid subdomain and partitions each submesh with METIS; every rank then
    // receives only its share. fullydistributed (not p4est) is required
    // because the extracted meshes carry arbitrary material layouts and the
    // fixtures can be simplex meshes.
    dealii::parallel::fullydistributed::Triangulation<dim> fluid_triangulation(comm);
    dealii::parallel::fullydistributed::Triangulation<dim> solid_triangulation(comm);
    {
      const auto fluid_description = dealii::TriangulationDescription::Utilities::
          create_description_from_triangulation_in_groups<dim, dim>(
              [&full, fluid_id, interface_id](dealii::Triangulation<dim> &serial) {
                extract_subdomain(*full, fluid_id, interface_id, serial);
              },
              [](dealii::Triangulation<dim> &serial, const MPI_Comm group_comm,
                 const unsigned int /*group_size*/) {
                dealii::GridTools::partition_triangulation(
                    dealii::Utilities::MPI::n_mpi_processes(group_comm), serial);
              },
              comm, static_cast<int>(n_ranks));
      fluid_triangulation.create_triangulation(fluid_description);
    }
    {
      const auto solid_description = dealii::TriangulationDescription::Utilities::
          create_description_from_triangulation_in_groups<dim, dim>(
              [&full, solid_id, interface_id](dealii::Triangulation<dim> &serial) {
                extract_subdomain(*full, solid_id, interface_id, serial);
              },
              [](dealii::Triangulation<dim> &serial, const MPI_Comm group_comm,
                 const unsigned int /*group_size*/) {
                dealii::GridTools::partition_triangulation(
                    dealii::Utilities::MPI::n_mpi_processes(group_comm), serial);
              },
              comm, static_cast<int>(n_ranks));
      solid_triangulation.create_triangulation(solid_description);
    }
    full.reset();

    dealii::MappingQ<dim> fluid_mapping(1);
    dealii::MappingQ<dim> solid_mapping(1);

    // Boundary ids of both submeshes, gathered over ranks. The interface id is
    // internal to the coupled problem and is not a user-facing boundary name.
    const std::set<dealii::types::boundary_id> fluid_boundary_ids =
        gather_boundary_ids(fluid_triangulation, comm);
    const std::set<dealii::types::boundary_id> solid_boundary_ids =
        gather_boundary_ids(solid_triangulation, comm);

    std::set<dealii::types::boundary_id> fluid_sides = fluid_boundary_ids;
    fluid_sides.erase(interface_id);
    std::set<dealii::types::boundary_id> solid_sides = solid_boundary_ids;
    solid_sides.erase(interface_id);

    std::map<std::string, dealii::types::boundary_id> id_by_name;
    for (const dealii::types::boundary_id id : fluid_sides) {
      id_by_name.emplace("boundary_" + std::to_string(static_cast<unsigned int>(id)), id);
    }
    for (const dealii::types::boundary_id id : solid_sides) {
      id_by_name.emplace("boundary_" + std::to_string(static_cast<unsigned int>(id)), id);
    }

    const BoundaryConditions boundary =
        parse_boundary_conditions(study, id_by_name, fluid_sides, solid_sides, inflow);

    // ---- Interface vertex list -------------------------------------------
    // Every interface face is owned by exactly one rank, so gathering the
    // owned faces covers the interface once. Both submeshes must describe the
    // same vertices, node to node, like in the serial backend.
    std::vector<double> local_fluid_keys;
    std::vector<double> local_solid_keys;
    unsigned int local_fluid_faces = 0;
    unsigned int local_solid_faces = 0;
    for (const auto &cell : fluid_triangulation.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
          continue;
        }
        ++local_fluid_faces;
        for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
          const auto key = point_key(cell->face(face)->vertex(v));
          local_fluid_keys.insert(local_fluid_keys.end(), key.begin(), key.end());
        }
      }
    }
    for (const auto &cell : solid_triangulation.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
          continue;
        }
        ++local_solid_faces;
        for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
          const auto key = point_key(cell->face(face)->vertex(v));
          local_solid_keys.insert(local_solid_keys.end(), key.begin(), key.end());
        }
      }
    }

    const unsigned int total_fluid_faces = dealii::Utilities::MPI::sum(local_fluid_faces, comm);
    const unsigned int total_solid_faces = dealii::Utilities::MPI::sum(local_solid_faces, comm);
    if (total_fluid_faces == 0 || total_solid_faces == 0) {
      throw std::runtime_error("parallel cht: the mesh has no interface between the fluid and "
                               "the solid");
    }
    if (total_fluid_faces != total_solid_faces) {
      throw std::runtime_error("parallel cht: the fluid and solid interface faces do not match (" +
                               std::to_string(total_fluid_faces) + " vs " +
                               std::to_string(total_solid_faces) +
                               "); the meshes must match node to node");
    }

    const std::vector<std::array<double, dim>> fluid_vertices =
        gather_interface_vertices<dim>(comm, local_fluid_keys);
    const std::vector<std::array<double, dim>> solid_vertices =
        gather_interface_vertices<dim>(comm, local_solid_keys);
    if (fluid_vertices != solid_vertices) {
      throw std::runtime_error("parallel cht: the fluid and solid interface vertices do not "
                               "match; the meshes must match node to node");
    }
    const std::vector<std::array<double, dim>> &interface_vertices = fluid_vertices;
    const std::size_t interface_size = interface_vertices.size();

    // Interface temperature, one entry per interface vertex, replicated on
    // every rank like the serial field.
    std::vector<double> interface_temperature(interface_size, inlet_temperature);

    // ---- Subproblems ------------------------------------------------------
    ParallelFluidProblem<dim> fluid(comm, fluid_triangulation, fluid_mapping, degree,
                                    fluid_material.viscosity, fluid_material.conductivity, boundary,
                                    inlet_temperature, interface_id, fluid_boundary_ids);
    ParallelSolidProblem<dim> solid(comm, solid_triangulation, solid_mapping, solid_conductivity,
                                    boundary, interface_id, interface_vertices);

    const auto throw_if_cancelled = [&] {
      if (dealii::Utilities::MPI::max(cancelled_.load() ? 1u : 0u, comm) != 0) {
        throw std::runtime_error("cht solve cancelled");
      }
    };
    throw_if_cancelled();

    fluid.solve_stokes();
    fluid.assemble_temperature_system();

    const dealii::FEValuesExtractors::Scalar temperature(dim + 1);

    // ---- Coupling loop ----------------------------------------------------
    const dealii::QGauss<dim - 1> face_quadrature(2);
    const dealii::QGaussLobatto<dim - 1> vertex_quadrature(2);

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

    const unsigned int face_n_q_points = face_quadrature.size();
    const unsigned int fluid_dofs_per_cell = fluid.fe->n_dofs_per_cell();
    std::vector<dealii::types::global_dof_index> fluid_local_dof_indices(fluid_dofs_per_cell);
    std::vector<dealii::Tensor<1, dim>> solid_gradients(face_n_q_points);
    std::vector<dealii::Tensor<1, dim>> fluid_temperature_gradients(face_n_q_points);
    std::vector<double> fluid_trace(vertex_quadrature.size());

    double omega = relaxation_factor;
    double previous_omega = omega;
    std::vector<double> previous_increment(interface_size, 0.0);
    std::vector<double> increment(interface_size, 0.0);
    bool converged = false;
    double residual = 1.0;
    unsigned int iteration = 0;
    double interface_heat_flow = 0.0;

    for (iteration = 1; iteration <= max_coupling_iterations; ++iteration) {
      throw_if_cancelled();

      // Solid solve with the interface temperature as Dirichlet data.
      solid.solve(interface_temperature);

      // Solid normal heat flux on the interface, per face and quadrature
      // point. A Q1 gradient varies along the face, so every quadrature value
      // is transferred; points are keyed by the sorted face vertices plus a
      // canonical quadrature index so the fluid side can match them even when
      // the two cells order their vertices differently. The map is gathered on
      // every rank because the fluid cell may live elsewhere.
      std::map<std::vector<double>, double> local_face_flux;
      double local_interface_heat_flow = 0.0;
      for (const auto &cell : solid.dof_handler.active_cell_iterators()) {
        if (!cell->is_locally_owned()) {
          continue;
        }
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
            continue;
          }
          solid_face_flux.reinit(cell, face);
          solid_face_flux.get_function_gradients(solid.solution_relevant, solid_gradients);
          const std::vector<double> face_vertices = face_key<dim>(cell->face(face));
          for (unsigned int q = 0; q < face_n_q_points; ++q) {
            // Heat flux from the solid into the fluid: -k_s grad(T_s) . n_s.
            const double heat_flux =
                -solid_conductivity * (solid_gradients[q] * solid_face_flux.normal_vector(q));
            std::vector<double> key = face_vertices;
            key.push_back(static_cast<double>(
                canonical_face_quadrature_index<dim>(cell->face(face), q, face_n_q_points)));
            local_face_flux[key] = heat_flux;
            local_interface_heat_flow += heat_flux * solid_face_flux.JxW(q);
          }
        }
      }
      interface_heat_flow = dealii::Utilities::MPI::sum(local_interface_heat_flow, comm);

      std::vector<double> packed_flux;
      for (const auto &[key, value] : local_face_flux) {
        packed_flux.push_back(static_cast<double>(key.size()));
        packed_flux.insert(packed_flux.end(), key.begin(), key.end());
        packed_flux.push_back(value);
      }
      std::vector<double> gathered_flux;
      for (const auto &part : dealii::Utilities::MPI::all_gather(comm, packed_flux)) {
        gathered_flux.insert(gathered_flux.end(), part.begin(), part.end());
      }
      std::map<std::vector<double>, double> face_flux;
      for (std::size_t i = 0; i < gathered_flux.size();) {
        const std::size_t n = static_cast<std::size_t>(gathered_flux[i++]);
        std::vector<double> key(gathered_flux.begin() + static_cast<std::ptrdiff_t>(i),
                                gathered_flux.begin() + static_cast<std::ptrdiff_t>(i + n));
        i += n;
        const double value = gathered_flux[i++];
        if (!face_flux.emplace(std::move(key), value).second) {
          throw std::runtime_error("parallel cht: duplicate interface face");
        }
      }

      // Fluid Neumann load from the solid flux.
      dealii::PETScWrappers::MPI::Vector interface_rhs(fluid.locally_owned_dofs, comm);
      for (const auto &cell : fluid.dof_handler.active_cell_iterators()) {
        if (!cell->is_locally_owned()) {
          continue;
        }
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
            continue;
          }
          fluid_face_values.reinit(cell, face);
          const std::vector<double> face_vertices = face_key<dim>(cell->face(face));
          dealii::Vector<double> face_rhs(fluid_dofs_per_cell);
          for (unsigned int q = 0; q < face_n_q_points; ++q) {
            std::vector<double> flux_key = face_vertices;
            flux_key.push_back(static_cast<double>(
                canonical_face_quadrature_index<dim>(cell->face(face), q, face_n_q_points)));
            const auto flux_value = face_flux.find(flux_key);
            if (flux_value == face_flux.end()) {
              throw std::runtime_error("parallel cht: interface quadrature point without a solid "
                                       "flux; the meshes must match node to node");
            }
            for (unsigned int k = 0; k < fluid_dofs_per_cell; ++k) {
              face_rhs(k) += flux_value->second * fluid_face_values[temperature].value(k, q) *
                             fluid_face_values.JxW(q);
            }
          }
          cell->get_dof_indices(fluid_local_dof_indices);
          fluid.temperature_constraints.distribute_local_to_global(
              face_rhs, fluid_local_dof_indices, interface_rhs);
        }
      }
      interface_rhs.compress(dealii::VectorOperation::add);

      // Fluid energy solve with the transferred flux.
      fluid.solve_temperature(interface_rhs);

      // Fluid interface temperature at the interface vertices, for the
      // coupling residual and the relaxation.
      std::vector<double> value_sum(interface_size, 0.0);
      std::vector<unsigned int> value_count(interface_size, 0);
      std::vector<double> local_increment_square(interface_size, 0.0);
      std::vector<double> local_fluid_square(interface_size, 0.0);
      for (const auto &cell : fluid.dof_handler.active_cell_iterators()) {
        if (!cell->is_locally_owned()) {
          continue;
        }
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
            continue;
          }
          fluid_face_trace.reinit(cell, face);
          fluid_face_trace[temperature].get_function_values(fluid.temperature_solution_relevant,
                                                            fluid_trace);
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
              throw std::runtime_error(
                  "parallel cht: cannot match an interface quadrature point to a vertex");
            }
            const auto vertex_key = point_key(cell->face(face)->vertex(closest));
            const unsigned int index = find_interface_vertex<dim>(interface_vertices, vertex_key);
            value_sum[index] += fluid_trace[q];
            ++value_count[index];
            const double difference = fluid_trace[q] - interface_temperature[index];
            local_increment_square[index] += difference * difference;
            local_fluid_square[index] += fluid_trace[q] * fluid_trace[q];
          }
        }
      }

      // Global reductions of the interface trace: summed values and counts,
      // then the residual contributions weighted by the final count so that a
      // vertex shared by several ranks is counted exactly once.
      MPI_Allreduce(MPI_IN_PLACE, value_sum.data(), static_cast<int>(value_sum.size()), MPI_DOUBLE,
                    MPI_SUM, comm);
      MPI_Allreduce(MPI_IN_PLACE, value_count.data(), static_cast<int>(value_count.size()),
                    MPI_UNSIGNED, MPI_SUM, comm);

      std::vector<double> fluid_temperature(interface_size, 0.0);
      double local_increment_sum = 0.0;
      double local_fluid_sum = 0.0;
      for (std::size_t i = 0; i < interface_size; ++i) {
        if (value_count[i] == 0) {
          throw std::runtime_error("parallel cht: interface vertex without a fluid trace");
        }
        fluid_temperature[i] = value_sum[i] / static_cast<double>(value_count[i]);
        local_increment_sum += local_increment_square[i] / static_cast<double>(value_count[i]);
        local_fluid_sum += local_fluid_square[i] / static_cast<double>(value_count[i]);
      }
      const double increment_norm =
          std::sqrt(dealii::Utilities::MPI::sum(local_increment_sum, comm));
      const double fluid_norm = std::sqrt(dealii::Utilities::MPI::sum(local_fluid_sum, comm));
      residual = increment_norm / std::max(fluid_norm, 1e-30);

      increment = field_difference(fluid_temperature, interface_temperature);

      if (residual <= tolerance) {
        converged = true;
        break;
      }

      if (relaxation == "aitken" && iteration > 1) {
        const std::vector<double> change = field_difference(increment, previous_increment);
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
          "parallel cht: coupling did not converge in " + std::to_string(max_coupling_iterations) +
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

    // Length-weighted mean interface temperature, summed over the owned fluid
    // faces: every interface face is owned by exactly one rank, so the sum
    // reproduces the serial integral.
    double weighted_temperature = 0.0;
    double total_length = 0.0;
    for (const auto &cell : fluid.dof_handler.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
          continue;
        }
        const double length = cell->face(face)->diameter();
        total_length += length;
        for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
          const unsigned int index = find_interface_vertex<dim>(
              interface_vertices, point_key(cell->face(face)->vertex(v)));
          weighted_temperature +=
              length * interface_temperature[index] / cell->face(face)->n_vertices();
        }
      }
    }
    weighted_temperature = dealii::Utilities::MPI::sum(weighted_temperature, comm);
    total_length = dealii::Utilities::MPI::sum(total_length, comm);
    mean_interface_temperature_ = total_length > 0.0 ? weighted_temperature / total_length : 0.0;

    // Fluid-side interface heat flow, for the flux balance.
    double local_fluid_interface_flow = 0.0;
    for (const auto &cell : fluid.dof_handler.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
          continue;
        }
        fluid_face_values.reinit(cell, face);
        fluid_face_values[temperature].get_function_gradients(fluid.temperature_solution_relevant,
                                                              fluid_temperature_gradients);
        for (unsigned int q = 0; q < face_n_q_points; ++q) {
          // Into the fluid: k_f grad(T) . n_fluid.
          local_fluid_interface_flow +=
              fluid_material.conductivity *
              (fluid_temperature_gradients[q] * fluid_face_values.normal_vector(q)) *
              fluid_face_values.JxW(q);
        }
      }
    }
    fluid_interface_heat_flow_ = dealii::Utilities::MPI::sum(local_fluid_interface_flow, comm);
    interface_flux_residual_ = std::abs(fluid_interface_heat_flow_ - interface_heat_flow_) /
                               std::max(std::abs(interface_heat_flow_), 1e-30);

    // ---- Output -----------------------------------------------------------
    const std::filesystem::path pvtu_path(output_path_);
    const std::filesystem::path directory = pvtu_path.parent_path();
    if (!directory.empty()) {
      std::filesystem::create_directories(directory);
    }

    const unsigned int n_pieces = n_ranks;
    const auto write_pieces_and_master = [&](dealii::DataOut<dim> &data_out,
                                             const std::filesystem::path &master_path) {
      const std::filesystem::path master_directory = master_path.parent_path();
      const std::string stem = master_path.stem().string();
      std::vector<std::string> piece_names;
      for (unsigned int process = 0; process < n_pieces; ++process) {
        piece_names.push_back(stem + "_rank" + std::to_string(process) + ".vtu");
      }
      const std::filesystem::path piece_path = master_directory / piece_names[rank];
      std::ofstream piece(piece_path);
      if (!piece) {
        throw std::runtime_error("cannot open output file '" + piece_path.string() + "'");
      }
      data_out.write_vtu(piece);
      if (!piece) {
        throw std::runtime_error("failed to write output file '" + piece_path.string() + "'");
      }
      if (rank == 0) {
        std::ofstream master(master_path);
        if (!master) {
          throw std::runtime_error("cannot open output file '" + master_path.string() + "'");
        }
        data_out.write_pvtu_record(master, piece_names);
        if (!master) {
          throw std::runtime_error("failed to write output file '" + master_path.string() + "'");
        }
      }
    };

    {
      dealii::PETScWrappers::MPI::Vector combined(fluid.locally_owned_dofs,
                                                  fluid.locally_relevant_dofs, comm);
      combined = fluid.stokes_solution_relevant;
      combined += fluid.temperature_solution_relevant;

      dealii::DataOut<dim> data_out;
      data_out.attach_dof_handler(fluid.dof_handler);
      std::vector<std::string> solution_names(dim, "velocity");
      solution_names.emplace_back("pressure");
      solution_names.emplace_back("temperature");
      std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretation(
          dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
      interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);
      interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);
      data_out.add_data_vector(fluid.dof_handler, combined, solution_names, interpretation);
      data_out.build_patches(fluid_mapping, degree);

      dealii::DataOutBase::VtkFlags vtk_flags;
      vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
      data_out.set_flags(vtk_flags);

      write_pieces_and_master(data_out, pvtu_path);
    }

    {
      dealii::DataOut<dim> data_out;
      data_out.attach_dof_handler(solid.dof_handler);
      data_out.add_data_vector(solid.dof_handler, solid.solution_relevant,
                               std::vector<std::string>{"temperature"});
      data_out.build_patches(solid_mapping, 1);

      dealii::DataOutBase::VtkFlags vtk_flags;
      vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
      data_out.set_flags(vtk_flags);

      write_pieces_and_master(data_out, solid_output_path_);
    }
  }
}

template class ParallelConjugateHeatTransfer<2>;
template class ParallelConjugateHeatTransfer<3>;

} // namespace fem
