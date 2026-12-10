#include <fem/solvers/parallel_fsi.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/point.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/symmetric_tensor.h>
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
#include <deal.II/grid/reference_cell.h>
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
#include <deal.II/numerics/data_postprocessor.h>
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

// The study parsing below mirrors the serial FSI backend so that both accept
// exactly the same study vocabulary. Keep the two in sync.

constexpr const char *fluid_material = "fluid";
constexpr const char *solid_material = "solid";

constexpr unsigned int default_degree = 2;
constexpr unsigned int default_max_coupling_iterations = 50;
constexpr double default_coupling_tolerance = 1e-6;
constexpr double default_aitken_start = 1.0;
constexpr double default_fixed_relaxation = 0.5;
constexpr double aitken_min = 0.05;
constexpr double aitken_max = 1.5;

constexpr double default_youngs_modulus = 2.1e11; // Pa
constexpr double default_poisson_ratio = 0.3;
constexpr double default_density = 7850.0; // kg/m3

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

/// Dynamic viscosity of the fluid, in Pa s (SI), through MaterialCard so the
/// unit vocabulary is the same as the Stokes backend.
struct FluidMaterial {
  double viscosity = 0.0;
};

FluidMaterial parse_fluid_material(const Study &study) {
  const auto entry = study.materials.find(fluid_material);
  if (entry == study.materials.end()) {
    throw std::runtime_error("fsi needs a 'fluid' material with a dynamic viscosity, e.g. "
                             "dynamic_viscosity=0.001 Pa s");
  }

  FluidMaterial material;
  std::optional<double> viscosity;
  for (const auto &[key, value] : material_entries(entry->second)) {
    if (key != "dynamic_viscosity" && key != "mu") {
      throw std::runtime_error(std::string("material '") + fluid_material +
                               "' has unknown property '" + key +
                               "' (supported: dynamic_viscosity, mu)");
    }
    try {
      const Quantity quantity = parse_quantity(value);
      std::string with_unit = value;
      if (quantity.unit.empty()) {
        with_unit += std::string(" ") + si_unit(QuantityKind::viscosity);
      }
      MaterialCard card(fluid_material);
      card.set("dynamic_viscosity", with_unit);
      viscosity = *card.get("dynamic_viscosity");
    } catch (const std::exception &error) {
      throw std::runtime_error(std::string("material '") + fluid_material + "' " + key + ": " +
                               error.what());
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
  material.viscosity = *viscosity;
  return material;
}

/// Isotropic linear-elastic solid, SI units (Pa, -, kg/m3).
struct SolidMaterial {
  double youngs_modulus = default_youngs_modulus;
  double poisson_ratio = default_poisson_ratio;
  double density = default_density;

  double lambda() const {
    return youngs_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
  }

  double mu() const { return youngs_modulus / (2.0 * (1.0 + poisson_ratio)); }
};

SolidMaterial parse_solid_material(const Study &study) {
  const auto entry = study.materials.find(solid_material);
  if (entry == study.materials.end()) {
    throw std::runtime_error("fsi needs a 'solid' material, e.g. E=210 GPa;nu=0.3;rho=7850 kg/m3");
  }

  MaterialCard card(solid_material);
  for (const auto &[key, value] : material_entries(entry->second)) {
    std::string property;
    if (key == "E" || key == "young_modulus" || key == "youngs_modulus") {
      property = "young_modulus";
    } else if (key == "nu" || key == "poisson_ratio") {
      property = "poisson_ratio";
    } else if (key == "rho" || key == "density") {
      property = "density";
    } else {
      throw std::runtime_error(std::string("material '") + solid_material +
                               "' has unknown property '" + key + "' (supported: E, nu, rho)");
    }
    try {
      card.set(property, value);
    } catch (const std::exception &error) {
      throw std::runtime_error(std::string("material '") + solid_material + "' " + key + ": " +
                               error.what());
    }
  }

  SolidMaterial material;
  if (const auto value = card.get("young_modulus")) {
    material.youngs_modulus = *value;
  }
  if (const auto value = card.get("poisson_ratio")) {
    material.poisson_ratio = *value;
  }
  if (const auto value = card.get("density")) {
    material.density = *value;
  }

  std::ostringstream error;
  if (!card.validate(error)) {
    throw std::runtime_error(std::string("material '") + solid_material + "': " + error.str());
  }
  if (!(material.youngs_modulus > 0.0)) {
    throw std::runtime_error("material 'solid' needs a positive Young's modulus E, got " +
                             std::to_string(material.youngs_modulus));
  }
  if (!(material.poisson_ratio > -1.0 && material.poisson_ratio < 0.5)) {
    throw std::runtime_error("material 'solid' needs a Poisson ratio in (-1, 0.5), got " +
                             std::to_string(material.poisson_ratio));
  }
  return material;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Parabolic inflow peak velocity per boundary.
  std::map<dealii::types::boundary_id, double> inlet_peaks;
  /// Dirichlet pressure per boundary.
  std::map<dealii::types::boundary_id, double> pressure;
  /// Boundaries marked `outlet`, summed into the net outflow.
  std::set<dealii::types::boundary_id> outlets;
  /// Zero displacement on these boundaries, restricted to the listed
  /// components; an empty component list fixes all of them.
  std::map<dealii::types::boundary_id, std::set<unsigned int>> fixed;
};

BoundaryConditions
parse_boundary_conditions(const Study &study,
                          const std::map<std::string, dealii::types::boundary_id> &id_by_name,
                          const std::set<dealii::types::boundary_id> &fluid_sides,
                          const std::set<dealii::types::boundary_id> &solid_sides,
                          const unsigned int dim, const double default_inflow) {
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
    if (is_fluid) {
      if (spec == "wall" || spec == "no_slip" || spec == "fixed") {
        // The default for boundaries without a condition is no-slip too.
      } else if (spec == "outlet") {
        conditions.pressure[id] = 0.0;
        conditions.outlets.insert(id);
      } else if (spec.starts_with("pressure=")) {
        conditions.pressure[id] =
            parse_double(trim(spec.substr(std::string_view("pressure=").size())),
                         "boundary '" + name + "' pressure");
      } else if (spec == "inlet") {
        conditions.inlet_peaks[id] = default_inflow;
      } else if (spec.starts_with("inlet=")) {
        const double peak = parse_double(trim(spec.substr(std::string_view("inlet=").size())),
                                         "boundary '" + name + "' inlet peak velocity");
        if (!(peak > 0.0)) {
          throw std::runtime_error("boundary '" + name +
                                   "' inlet peak velocity must be positive, got " +
                                   std::to_string(peak));
        }
        conditions.inlet_peaks[id] = peak;
      } else {
        throw std::runtime_error("fluid boundary '" + name + "' has unsupported condition '" +
                                 value +
                                 "' (expected 'wall', 'inlet[=<peak>]', 'outlet' or "
                                 "'pressure=<value>')");
      }
      continue;
    }

    // Solid boundary.
    if (spec == "fixed") {
      conditions.fixed[id]; // empty component set: fix every component
    } else if (spec.starts_with("fixed-")) {
      if (spec.size() != std::string_view("fixed-").size() + 1) {
        throw std::runtime_error("solid boundary '" + name + "' has unsupported condition '" +
                                 value + "' (expected 'fixed', 'fixed-x' or 'fixed-y')");
      }
      const char component_name = spec.back();
      if (component_name < 'x' || component_name > 'z') {
        throw std::runtime_error("solid boundary '" + name + "' has unknown component '" +
                                 std::string(1, component_name) + "' (expected x, y or z)");
      }
      const unsigned int component = static_cast<unsigned int>(component_name - 'x');
      if (component >= dim) {
        throw std::runtime_error("solid boundary '" + name + "' fixes component '" +
                                 std::string(1, component_name) + "' but the mesh is " +
                                 std::to_string(dim) + "d");
      }
      conditions.fixed[id].insert(component);
    } else {
      throw std::runtime_error("solid boundary '" + name + "' has unsupported condition '" + value +
                               "' (expected 'fixed', 'fixed-x' or 'fixed-y')");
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
    throw std::runtime_error("parallel fsi: cannot allocate an interface boundary id");
  }
  return static_cast<dealii::types::boundary_id>(next + 1);
}

/// Copies the cells of one material id of @p full into @p sub. Faces shared
/// with the other subdomain become boundary faces with @p interface_id.
///
/// This is the serial extraction of the FluidStructureInteraction backend,
/// reused on rank 0 before the submesh is distributed.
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
              "parallel fsi: refined meshes are not supported, the interface needs a matching "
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
        throw std::runtime_error("parallel fsi: only 2d meshes are supported");
      }
    }
  }

  if (cells.empty()) {
    throw std::runtime_error("parallel fsi: subdomain " + std::to_string(material) +
                             " has no cells");
  }
  sub.clear();
  sub.create_triangulation(vertices, cells, subcell);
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

/// Parabolic inflow on one boundary, as in the serial backend: the normal
/// component follows `peak * prod 4 s (1 - s)` over the transverse directions.
template <int dim> class ParabolicInflow : public dealii::Function<dim> {
public:
  ParabolicInflow(const dealii::Point<dim> &lower, const dealii::Point<dim> &upper,
                  const unsigned int direction, const double sign, const double peak)
      : dealii::Function<dim>(dim + 1), lower_(lower), upper_(upper), direction_(direction),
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

/// Velocity magnitude at the output points, for the PVTU pieces.
template <int dim> class VelocityMagnitude : public dealii::DataPostprocessorScalar<dim> {
public:
  VelocityMagnitude()
      : dealii::DataPostprocessorScalar<dim>("velocity_magnitude", dealii::update_values) {}

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &inputs,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (unsigned int q = 0; q < inputs.solution_values.size(); ++q) {
      double square = 0.0;
      for (unsigned int d = 0; d < dim; ++d) {
        square += inputs.solution_values[q][d] * inputs.solution_values[q][d];
      }
      computed_quantities[q][0] = std::sqrt(square);
    }
  }
};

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
    throw std::runtime_error("parallel fsi: interface vertex without matching entry; the "
                             "fluid and solid meshes must match node to node");
  }
  return static_cast<unsigned int>(found - vertices.begin());
}

/// Key of a line face: its sorted vertex coordinates. Both sides of the
/// interface describe the same segment, possibly with reversed vertex order.
template <int dim>
std::vector<double> line_face_key(const dealii::Point<dim> &a, const dealii::Point<dim> &b) {
  std::array<double, dim> first = point_key(a);
  std::array<double, dim> second = point_key(b);
  if (second < first) {
    std::swap(first, second);
  }
  std::vector<double> key;
  key.reserve(2 * dim);
  for (unsigned int d = 0; d < dim; ++d) {
    key.push_back(first[d]);
  }
  for (unsigned int d = 0; d < dim; ++d) {
    key.push_back(second[d]);
  }
  return key;
}

/// Canonical index of the face quadrature point @p q: faces are oriented by
/// their sorted vertices, so both sides of the interface agree on the index
/// even when their local vertex order is reversed. The quadrature is
/// symmetric, so the mirrored point of a reversed face has index
/// `n_q_points - 1 - q`.
template <int dim>
unsigned int canonical_quadrature_index(const dealii::Point<dim> &a, const dealii::Point<dim> &b,
                                        const unsigned int q, const unsigned int n_q_points) {
  return point_key(a) > point_key(b) ? n_q_points - 1 - q : q;
}

/// Interface displacement, keyed by the reference coordinate of the vertex.
template <int dim>
using DisplacementField = std::map<std::array<double, dim>, dealii::Tensor<1, dim>>;

/// Global squared norm of a replicated interface field. The sum is
/// partitioned over the ranks (entry i belongs to rank i % n_ranks) and
/// reduced, so every rank reproduces the serial total exactly.
template <int dim>
double field_norm_square(const DisplacementField<dim> &field, const unsigned int rank,
                         const unsigned int n_ranks, const MPI_Comm comm) {
  double local = 0.0;
  std::size_t index = 0;
  for (const auto &[key, value] : field) {
    (void)key;
    if (index % n_ranks == rank) {
      local += value.norm_square();
    }
    ++index;
  }
  return dealii::Utilities::MPI::sum(local, comm);
}

/// Global dot product of two replicated interface fields, partitioned and
/// reduced like field_norm_square().
template <int dim>
double field_dot(const DisplacementField<dim> &a, const DisplacementField<dim> &b,
                 const unsigned int rank, const unsigned int n_ranks, const MPI_Comm comm) {
  if (a.size() != b.size()) {
    throw std::runtime_error("parallel fsi: interface fields of different sizes");
  }
  double local = 0.0;
  std::size_t index = 0;
  auto other = b.begin();
  for (const auto &[key, value] : a) {
    (void)key;
    if (index % n_ranks == rank) {
      local += value * other->second;
    }
    ++other;
    ++index;
  }
  return dealii::Utilities::MPI::sum(local, comm);
}

template <int dim>
DisplacementField<dim> field_difference(const DisplacementField<dim> &a,
                                        const DisplacementField<dim> &b) {
  if (a.size() != b.size()) {
    throw std::runtime_error("parallel fsi: interface fields of different sizes");
  }
  DisplacementField<dim> difference;
  auto other = b.begin();
  for (const auto &[key, value] : a) {
    difference.emplace(key, value - other->second);
    ++other;
  }
  return difference;
}

template <int dim>
void field_add_scaled(DisplacementField<dim> &a, const DisplacementField<dim> &b,
                      const double factor) {
  if (a.size() != b.size()) {
    throw std::runtime_error("parallel fsi: interface fields of different sizes");
  }
  auto other = b.begin();
  for (auto &[key, value] : a) {
    (void)key;
    value += factor * other->second;
    ++other;
  }
}

/// Fluid subproblem: distributed Stokes with Taylor-Hood elements on the
/// distributed fluid submesh.
///
/// The mesh may move between solves; the DoFHandler, the constraints and the
/// sparsity pattern are built once because the topology and the boundary ids
/// do not change.
template <int dim> struct ParallelFluidProblem {
  MPI_Comm comm;
  dealii::parallel::fullydistributed::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  const double viscosity;
  const BoundaryConditions &boundary;
  const std::set<dealii::types::boundary_id> &boundary_ids;
  const dealii::types::boundary_id interface_id;
  const unsigned int degree;

  std::unique_ptr<dealii::FE_Q<dim>> velocity_fe;
  std::unique_ptr<dealii::FE_Q<dim>> pressure_fe;
  std::unique_ptr<dealii::FESystem<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  dealii::IndexSet locally_owned_dofs;
  dealii::IndexSet locally_relevant_dofs;
  dealii::AffineConstraints<double> constraints;
  dealii::DynamicSparsityPattern sparsity;
  dealii::PETScWrappers::MPI::Vector solution;
  dealii::PETScWrappers::MPI::Vector solution_relevant;

  double velocity_l2 = 0.0;
  double pressure_l2 = 0.0;
  double outflow = 0.0;

  ParallelFluidProblem(MPI_Comm comm_in,
                       dealii::parallel::fullydistributed::Triangulation<dim> &tria_in,
                       const dealii::Mapping<dim> &mapping_in, const unsigned int degree_in,
                       const double viscosity_in, const BoundaryConditions &boundary_in,
                       const std::set<dealii::types::boundary_id> &boundary_ids_in,
                       const dealii::types::boundary_id interface_id_in)
      : comm(comm_in), triangulation(tria_in), mapping(mapping_in), viscosity(viscosity_in),
        boundary(boundary_in), boundary_ids(boundary_ids_in), interface_id(interface_id_in),
        degree(degree_in), dof_handler(tria_in) {
    velocity_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
    pressure_fe = std::make_unique<dealii::FE_Q<dim>>(degree - 1);
    fe = std::make_unique<dealii::FESystem<dim>>(*velocity_fe, dim, *pressure_fe, 1);
    dof_handler.distribute_dofs(*fe);
    locally_owned_dofs = dof_handler.locally_owned_dofs();
    locally_relevant_dofs = dealii::DoFTools::extract_locally_relevant_dofs(dof_handler);
    build_constraints();
    sparsity.reinit(dof_handler.n_dofs(), dof_handler.n_dofs(), locally_relevant_dofs);
    dealii::DoFTools::make_sparsity_pattern(dof_handler, sparsity, constraints,
                                            /*keep_constrained_dofs=*/false);
    dealii::SparsityTools::distribute_sparsity_pattern(sparsity, locally_owned_dofs, comm,
                                                       locally_relevant_dofs);
    solution.reinit(locally_owned_dofs, comm);
    solution_relevant.reinit(locally_owned_dofs, locally_relevant_dofs, comm);
  }

  void build_constraints() {
    constraints.reinit(locally_owned_dofs, locally_relevant_dofs);

    std::vector<bool> velocity_components(fe->n_components(), false);
    for (unsigned int d = 0; d < dim; ++d) {
      velocity_components[d] = true;
    }
    std::vector<bool> pressure_components(fe->n_components(), false);
    pressure_components[dim] = true;
    const dealii::ComponentMask velocity_mask(velocity_components);
    const dealii::ComponentMask pressure_mask(pressure_components);

    const dealii::Functions::ZeroFunction<dim> zero_velocity(dim + 1);
    const BoundaryBox<dim> domain = mesh_bounding_box(dof_handler, comm);
    dealii::Point<dim> domain_center;
    for (unsigned int d = 0; d < dim; ++d) {
      domain_center[d] = 0.5 * (domain.lower[d] + domain.upper[d]);
    }

    for (const dealii::types::boundary_id id : boundary_ids) {
      if (id == interface_id) {
        // No-slip on the (slowly moving) interface: the steady kinematic
        // condition of a static solid.
        dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, zero_velocity,
                                                         constraints, velocity_mask);
        continue;
      }
      if (const auto prescribed = boundary.pressure.find(id);
          prescribed != boundary.pressure.end()) {
        const dealii::Functions::ConstantFunction<dim> pressure_function(prescribed->second,
                                                                         dim + 1);
        dealii::VectorTools::interpolate_boundary_values(
            mapping, dof_handler, id, pressure_function, constraints, pressure_mask);
        continue;
      }
      const auto inflow = boundary.inlet_peaks.find(id);
      if (inflow == boundary.inlet_peaks.end()) {
        dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, zero_velocity,
                                                         constraints, velocity_mask);
        continue;
      }
      // Parabolic inflow along the inward normal of the boundary.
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
      const ParabolicInflow<dim> profile(box.lower, box.upper, direction, sign, inflow->second);
      dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, profile,
                                                       constraints, velocity_mask);
    }

    // Without a pressure boundary condition the pressure is defined up to a
    // constant: pin one pressure degree of freedom. The pinned dof is the
    // smallest pressure dof of the locally owned cells, reduced over ranks so
    // every rank agrees on it.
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
        throw std::runtime_error("parallel fsi: the fluid mesh has no pressure degrees of freedom");
      }
      if (locally_relevant_dofs.is_element(pin)) {
        constraints.add_line(pin);
      }
    }
    constraints.close();
  }

  void solve() {
    dealii::PETScWrappers::MPI::SparseMatrix system_matrix;
    system_matrix.reinit(locally_owned_dofs, locally_owned_dofs, sparsity, comm);
    dealii::PETScWrappers::MPI::Vector system_rhs(locally_owned_dofs, comm);

    const dealii::QGauss<dim> quadrature(fe->degree + 1);
    dealii::FEValues<dim> fe_values(mapping, *fe, quadrature,
                                    dealii::update_values | dealii::update_gradients |
                                        dealii::update_JxW_values);
    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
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
      constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                             system_matrix, system_rhs);
    }
    system_matrix.compress(dealii::VectorOperation::add);
    system_rhs.compress(dealii::VectorOperation::add);

    // Direct parallel factorization: the saddle point matrix is symmetric but
    // indefinite, so MUMPS uses its unsymmetric (LU) path with pivoting.
    solution = 0.0;
    dealii::SolverControl solver_control(1, 0.0);
    dealii::PETScWrappers::SparseDirectMUMPS direct_solver(solver_control);
    direct_solver.set_symmetric_mode(false);
    direct_solver.solve(system_matrix, solution, system_rhs);
    constraints.distribute(solution);
    solution_relevant = solution;

    // Post-processing: velocity/pressure norms and net outflow.
    std::vector<dealii::Tensor<1, dim>> velocity_values(n_q_points);
    std::vector<double> pressure_values(n_q_points);
    double velocity_square = 0.0;
    double pressure_square = 0.0;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      fe_values.reinit(cell);
      fe_values[velocity].get_function_values(solution_relevant, velocity_values);
      fe_values[pressure].get_function_values(solution_relevant, pressure_values);
      for (unsigned int q = 0; q < n_q_points; ++q) {
        velocity_square += velocity_values[q].norm_square() * fe_values.JxW(q);
        pressure_square += pressure_values[q] * pressure_values[q] * fe_values.JxW(q);
      }
    }

    double net_outflow = 0.0;
    if (!boundary.outlets.empty()) {
      const dealii::QGauss<dim - 1> face_quadrature(fe->degree + 1);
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
          fe_face_values[velocity].get_function_values(solution_relevant, face_velocity_values);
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

  /// Fluid traction `sigma_f . n` at one point, `n` the outward normal of the
  /// solid (the traction the fluid exerts on the solid).
  dealii::Tensor<1, dim> traction(const dealii::Tensor<2, dim> &gradient,
                                  const double pressure_value,
                                  const dealii::Tensor<1, dim> &normal) const {
    dealii::Tensor<2, dim> stress = viscosity * (gradient + transpose(gradient));
    for (unsigned int d = 0; d < dim; ++d) {
      stress[d][d] -= pressure_value;
    }
    return stress * normal;
  }
};

/// Solid subproblem: distributed linear elasticity on the distributed solid
/// submesh, plane strain in 2d. The solid does not move, so the stiffness
/// matrix is assembled once and only the right-hand side changes.
template <int dim> struct ParallelSolidProblem {
  MPI_Comm comm;
  dealii::parallel::fullydistributed::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  const double lambda;
  const double mu;
  const BoundaryConditions &boundary;

  std::unique_ptr<dealii::FE_Q<dim>> fe_base;
  std::unique_ptr<dealii::FESystem<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  dealii::IndexSet locally_owned_dofs;
  dealii::IndexSet locally_relevant_dofs;
  dealii::AffineConstraints<double> constraints;
  dealii::PETScWrappers::MPI::SparseMatrix matrix;
  dealii::PETScWrappers::MPI::Vector solution;
  dealii::PETScWrappers::MPI::Vector solution_relevant;

  ParallelSolidProblem(MPI_Comm comm_in,
                       dealii::parallel::fullydistributed::Triangulation<dim> &tria_in,
                       const dealii::Mapping<dim> &mapping_in, const SolidMaterial &material,
                       const BoundaryConditions &boundary_in)
      : comm(comm_in), triangulation(tria_in), mapping(mapping_in), lambda(material.lambda()),
        mu(material.mu()), boundary(boundary_in), dof_handler(tria_in) {
    fe_base = std::make_unique<dealii::FE_Q<dim>>(1);
    fe = std::make_unique<dealii::FESystem<dim>>(*fe_base, dim);
    dof_handler.distribute_dofs(*fe);
    locally_owned_dofs = dof_handler.locally_owned_dofs();
    locally_relevant_dofs = dealii::DoFTools::extract_locally_relevant_dofs(dof_handler);

    if (boundary.fixed.empty()) {
      throw std::runtime_error("parallel fsi: the solid needs at least one fixed boundary to "
                               "remove the rigid-body modes");
    }
    constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
    const dealii::Functions::ZeroFunction<dim> zero_displacement(dim);
    for (const auto &[id, components] : boundary.fixed) {
      dealii::ComponentMask mask;
      if (!components.empty()) {
        mask = dealii::ComponentMask(dim, false);
        for (const unsigned int component : components) {
          mask.set(component, true);
        }
      }
      dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, zero_displacement,
                                                       constraints, mask);
    }
    constraints.close();

    dealii::DynamicSparsityPattern dsp(locally_relevant_dofs);
    dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                            /*keep_constrained_dofs=*/false);
    dealii::SparsityTools::distribute_sparsity_pattern(dsp, locally_owned_dofs, comm,
                                                       locally_relevant_dofs);
    matrix.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
    solution.reinit(locally_owned_dofs, comm);
    solution_relevant.reinit(locally_owned_dofs, locally_relevant_dofs, comm);
    assemble_matrix();
  }

  void assemble_matrix() {
    const dealii::QGauss<dim> quadrature(fe->degree + 1);
    dealii::FEValues<dim> fe_values(mapping, *fe, quadrature,
                                    dealii::update_values | dealii::update_gradients |
                                        dealii::update_JxW_values);
    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
    std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);
    const dealii::FEValuesExtractors::Vector displacements(0);

    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      fe_values.reinit(cell);
      cell_matrix = 0.0;
      cell_rhs = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        for (unsigned int k = 0; k < dofs_per_cell; ++k) {
          symgrad_phi[k] = fe_values[displacements].symmetric_gradient(k, q);
        }
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_matrix(i, j) +=
                (lambda * dealii::trace(symgrad_phi[i]) * dealii::trace(symgrad_phi[j]) +
                 2.0 * mu * (symgrad_phi[i] * symgrad_phi[j])) *
                fe_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_matrix, local_dof_indices, matrix);
    }
    matrix.compress(dealii::VectorOperation::add);
  }

  void solve(const dealii::PETScWrappers::MPI::Vector &rhs) {
    solution = 0.0;
    dealii::SolverControl solver_control(1, 0.0);
    dealii::PETScWrappers::SparseDirectMUMPS direct_solver(solver_control);
    direct_solver.set_symmetric_mode(false);
    direct_solver.solve(matrix, solution, rhs);
    constraints.distribute(solution);
    solution_relevant = solution;
  }
};

/// Laplace-smoothed motion of the distributed fluid mesh driven by the
/// interface displacement; boundary vertices not on the interface stay fixed.
/// The vertices of the locally owned cells are updated and shared vertices are
/// made consistent with TriangulationBase::communicate_locally_moved_vertices().
template <int dim> struct ParallelMeshMotion {
  MPI_Comm comm;
  dealii::parallel::fullydistributed::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  const dealii::types::boundary_id interface_id;
  std::unique_ptr<dealii::FE_Q<dim>> fe_base;
  std::unique_ptr<dealii::FESystem<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  dealii::IndexSet locally_owned_dofs;
  dealii::IndexSet locally_relevant_dofs;
  std::vector<dealii::Point<dim>> reference_vertices;

  ParallelMeshMotion(MPI_Comm comm_in,
                     dealii::parallel::fullydistributed::Triangulation<dim> &tria_in,
                     const dealii::Mapping<dim> &mapping_in,
                     const dealii::types::boundary_id interface_id_in)
      : comm(comm_in), triangulation(tria_in), mapping(mapping_in), interface_id(interface_id_in),
        dof_handler(tria_in) {
    fe_base = std::make_unique<dealii::FE_Q<dim>>(1);
    fe = std::make_unique<dealii::FESystem<dim>>(*fe_base, dim);
    dof_handler.distribute_dofs(*fe);
    locally_owned_dofs = dof_handler.locally_owned_dofs();
    locally_relevant_dofs = dealii::DoFTools::extract_locally_relevant_dofs(dof_handler);
    reference_vertices.resize(triangulation.n_vertices());
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        reference_vertices[cell->vertex_index(v)] = cell->vertex(v);
      }
    }
  }

  void apply(const DisplacementField<dim> &displacement) {
    dealii::AffineConstraints<double> constraints;
    constraints.reinit(locally_owned_dofs, locally_relevant_dofs);

    std::set<unsigned int> interface_vertices;
    std::set<unsigned int> boundary_vertices;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary()) {
          continue;
        }
        for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
          const unsigned int vertex = cell->face(face)->vertex_index(v);
          boundary_vertices.insert(vertex);
          if (cell->face(face)->boundary_id() == interface_id) {
            interface_vertices.insert(vertex);
          }
        }
      }
    }

    // First the boundaries that stay fixed, then the interface: a corner
    // vertex shared by both must follow the solid. Every rank visits its
    // stored cells, so a dof on a ghost cell is constrained identically on
    // all ranks that see it.
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        const unsigned int vertex = cell->vertex_index(v);
        if (boundary_vertices.count(vertex) == 0 || interface_vertices.count(vertex) != 0) {
          continue;
        }
        for (unsigned int component = 0; component < dim; ++component) {
          const dealii::types::global_dof_index dof = cell->vertex_dof_index(v, component);
          if (!locally_relevant_dofs.is_element(dof) || constraints.is_constrained(dof)) {
            continue;
          }
          constraints.add_line(dof);
        }
      }
    }
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        const unsigned int vertex = cell->vertex_index(v);
        if (interface_vertices.count(vertex) == 0) {
          continue;
        }
        const auto found = displacement.find(point_key(reference_vertices[vertex]));
        if (found == displacement.end()) {
          std::ostringstream message;
          message << "parallel fsi: interface vertex (" << reference_vertices[vertex][0];
          for (unsigned int d = 1; d < dim; ++d) {
            message << ", " << reference_vertices[vertex][d];
          }
          message << ") without a displacement";
          throw std::runtime_error(message.str());
        }
        for (unsigned int component = 0; component < dim; ++component) {
          const dealii::types::global_dof_index dof = cell->vertex_dof_index(v, component);
          if (!locally_relevant_dofs.is_element(dof)) {
            continue;
          }
          if (!constraints.is_constrained(dof)) {
            constraints.add_line(dof);
          }
          constraints.set_inhomogeneity(dof, found->second[component]);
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
    dealii::PETScWrappers::MPI::Vector solution(locally_owned_dofs, comm);
    dealii::PETScWrappers::MPI::Vector solution_relevant(locally_owned_dofs, locally_relevant_dofs,
                                                         comm);

    const dealii::QGauss<dim> quadrature(2);
    dealii::FEValues<dim> fe_values(mapping, *fe, quadrature,
                                    dealii::update_gradients | dealii::update_JxW_values);
    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
    std::vector<dealii::Tensor<2, dim>> grad_phi(dofs_per_cell);
    const dealii::FEValuesExtractors::Vector displacements(0);

    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      fe_values.reinit(cell);
      cell_matrix = 0.0;
      cell_rhs = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          grad_phi[i] = fe_values[displacements].gradient(i, q);
        }
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_matrix(i, j) += scalar_product(grad_phi[i], grad_phi[j]) * fe_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices, matrix, rhs);
    }
    matrix.compress(dealii::VectorOperation::add);
    rhs.compress(dealii::VectorOperation::add);

    dealii::SolverControl solver_control(1, 0.0);
    dealii::PETScWrappers::SparseDirectMUMPS direct_solver(solver_control);
    direct_solver.set_symmetric_mode(true);
    direct_solver.solve(matrix, solution, rhs);
    constraints.distribute(solution);
    solution_relevant = solution;

    // Move the vertices of the locally owned cells and let the triangulation
    // make the shared vertices consistent.
    std::vector<bool> vertex_locally_moved(triangulation.n_vertices(), false);
    std::vector<bool> touched(triangulation.n_vertices(), false);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        const unsigned int vertex = cell->vertex_index(v);
        if (touched[vertex]) {
          continue;
        }
        touched[vertex] = true;
        dealii::Tensor<1, dim> offset;
        for (unsigned int component = 0; component < dim; ++component) {
          offset[component] = solution_relevant[cell->vertex_dof_index(v, component)];
        }
        cell->vertex(v) = reference_vertices[vertex] + offset;
        vertex_locally_moved[vertex] = true;
      }
    }
    triangulation.communicate_locally_moved_vertices(vertex_locally_moved);
  }
};

/// Writes @p data_out as one VTU piece per rank plus the PVTU master record on
/// rank 0, in the naming scheme of the other parallel backends.
template <int dim>
void write_pvtu(dealii::DataOut<dim> &data_out, const std::filesystem::path &master_path,
                const unsigned int rank, const unsigned int n_ranks) {
  const std::filesystem::path directory = master_path.parent_path();
  const std::string stem = master_path.stem().string();
  std::vector<std::string> piece_names;
  for (unsigned int process = 0; process < n_ranks; ++process) {
    piece_names.push_back(stem + "_rank" + std::to_string(process) + ".vtu");
  }

  const std::filesystem::path piece_path = directory / piece_names[rank];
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
}

} // namespace

template <int dim>
ParallelFSI<dim>::ParallelFSI(MPI_Comm communicator) : communicator_(communicator) {}

template <int dim> const BackendInfo &ParallelFSI<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-parallel-fsi";
    info.name = "deal.II MPI Fluid-Structure Interaction";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void ParallelFSI<dim>::prepare(const Study &study) {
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

template <int dim> void ParallelFSI<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ParallelFSI::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  coupling_iterations_ = 0;
  coupling_residual_ = 0.0;
  interface_displacement_ = 0.0;
  velocity_l2_norm_ = 0.0;
  pressure_l2_norm_ = 0.0;
  outflow_ = 0.0;
  strain_energy_ = 0.0;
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

template <int dim> void ParallelFSI<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ParallelFSI<dim>::status() const { return status_; }

template <int dim> void ParallelFSI<dim>::solve() {
  if constexpr (dim != 2) {
    throw std::runtime_error("parallel fsi: only 2d meshes are supported");
  } else {
    const MPI_Comm comm = communicator_;
    const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
    const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

    // All ranks work on the same study; broadcasting makes rank 0 authoritative
    // even when only the root process was given a complete study.
    const Study study = broadcast_study(study_, comm);

    // ---- Parameters (same vocabulary as the serial FSI backend) ------------
    double inflow = 1.0;
    if (const auto found = study.solver_parameters.find("inflow");
        found != study.solver_parameters.end()) {
      inflow = parse_double(found->second, "solver parameter 'inflow'");
      if (!(inflow > 0.0)) {
        throw std::runtime_error("solver parameter 'inflow' must be positive, got " +
                                 found->second);
      }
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

    // The parallel writer emits PVTU master records, so the default extension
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
          throw std::runtime_error("parallel fsi: the mesh needs exactly two subdomains (fluid "
                                   "and solid), found " +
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
              "parallel fsi: fluid_subdomain and solid_subdomain must be the two distinct "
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

    // Materials, validated on every rank.
    const FluidMaterial fluid_material = parse_fluid_material(study);
    const SolidMaterial solid_material = parse_solid_material(study);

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
        parse_boundary_conditions(study, id_by_name, fluid_sides, solid_sides, dim, inflow);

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
      throw std::runtime_error("parallel fsi: the mesh has no interface between the fluid and "
                               "the solid");
    }
    if (total_fluid_faces != total_solid_faces) {
      throw std::runtime_error("parallel fsi: the fluid and solid interface faces do not match (" +
                               std::to_string(total_fluid_faces) + " vs " +
                               std::to_string(total_solid_faces) +
                               "); the meshes must match node to node");
    }

    const std::vector<std::array<double, dim>> fluid_vertices =
        gather_interface_vertices<dim>(comm, local_fluid_keys);
    const std::vector<std::array<double, dim>> solid_vertices =
        gather_interface_vertices<dim>(comm, local_solid_keys);
    if (fluid_vertices != solid_vertices) {
      throw std::runtime_error("parallel fsi: the fluid and solid interface vertices do not "
                               "match; the meshes must match node to node");
    }
    const std::vector<std::array<double, dim>> &interface_vertices = fluid_vertices;
    const std::size_t interface_size = interface_vertices.size();

    // Interface displacement field keyed by reference coordinate, replicated
    // on every rank like the serial field.
    DisplacementField<dim> displacement;
    for (const auto &vertex : interface_vertices) {
      displacement.emplace(vertex, dealii::Tensor<1, dim>());
    }

    // ---- Subproblems ------------------------------------------------------
    ParallelFluidProblem<dim> fluid(comm, fluid_triangulation, fluid_mapping, degree,
                                    fluid_material.viscosity, boundary, fluid_boundary_ids,
                                    interface_id);
    ParallelSolidProblem<dim> solid(comm, solid_triangulation, solid_mapping, solid_material,
                                    boundary);
    ParallelMeshMotion<dim> mesh_motion(comm, fluid_triangulation, fluid_mapping, interface_id);

    const auto throw_if_cancelled = [&] {
      if (dealii::Utilities::MPI::max(cancelled_.load() ? 1u : 0u, comm) != 0) {
        throw std::runtime_error("fsi solve cancelled");
      }
    };
    throw_if_cancelled();

    // ---- Coupling loop ----------------------------------------------------
    const dealii::QGauss<dim - 1> face_quadrature(degree + 1);
    dealii::FEFaceValues<dim> fluid_face_values(fluid_mapping, *fluid.fe, face_quadrature,
                                                dealii::update_values | dealii::update_gradients |
                                                    dealii::update_normal_vectors |
                                                    dealii::update_JxW_values);
    dealii::FEFaceValues<dim> solid_face_values(solid_mapping, *solid.fe, face_quadrature,
                                                dealii::update_values | dealii::update_JxW_values);

    const dealii::FEValuesExtractors::Vector fluid_velocity(0);
    const dealii::FEValuesExtractors::Scalar fluid_pressure(dim);
    const dealii::FEValuesExtractors::Vector solid_displacement(0);
    const unsigned int face_n_q_points = fluid_face_values.n_quadrature_points;
    const unsigned int solid_dofs_per_cell = solid.fe->n_dofs_per_cell();
    std::vector<dealii::Tensor<2, dim>> fluid_gradients(face_n_q_points);
    std::vector<double> fluid_pressures(face_n_q_points);
    std::vector<dealii::types::global_dof_index> solid_local_dof_indices(solid_dofs_per_cell);

    double omega = relaxation_factor;
    double previous_omega = omega;
    DisplacementField<dim> previous_increment;
    bool converged = false;
    double residual = 1.0;
    unsigned int iteration = 0;

    for (iteration = 1; iteration <= max_coupling_iterations; ++iteration) {
      throw_if_cancelled();

      mesh_motion.apply(displacement);
      fluid.solve();

      // ---- Fluid traction on the solid interface ------------------------
      // Evaluated on the ranks that own the fluid interface faces, keyed by
      // the reference face vertices plus a canonical quadrature index so the
      // solid side can match them after the fluid mesh has moved.
      std::map<std::vector<double>, dealii::Tensor<1, dim>> local_traction;
      for (const auto &cell : fluid.dof_handler.active_cell_iterators()) {
        if (!cell->is_locally_owned()) {
          continue;
        }
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
            continue;
          }
          fluid_face_values.reinit(cell, face);
          fluid_face_values[fluid_velocity].get_function_gradients(fluid.solution_relevant,
                                                                   fluid_gradients);
          fluid_face_values[fluid_pressure].get_function_values(fluid.solution_relevant,
                                                                fluid_pressures);
          const dealii::Point<dim> vertex0 =
              mesh_motion.reference_vertices[cell->face(face)->vertex_index(0)];
          const dealii::Point<dim> vertex1 =
              mesh_motion.reference_vertices[cell->face(face)->vertex_index(1)];
          const std::vector<double> face_vertices = line_face_key(vertex0, vertex1);
          for (unsigned int q = 0; q < face_n_q_points; ++q) {
            // The fluid outward normal is the opposite of the solid one.
            const dealii::Tensor<1, dim> traction = -fluid.traction(
                fluid_gradients[q], fluid_pressures[q], fluid_face_values.normal_vector(q));
            std::vector<double> key = face_vertices;
            key.push_back(static_cast<double>(
                canonical_quadrature_index(vertex0, vertex1, q, face_n_q_points)));
            if (!local_traction.emplace(std::move(key), traction).second) {
              throw std::runtime_error("parallel fsi: duplicate interface quadrature point");
            }
          }
        }
      }

      // Gather the tractions: [key size, key..., components...] per entry.
      std::vector<double> packed;
      for (const auto &[key, value] : local_traction) {
        packed.push_back(static_cast<double>(key.size()));
        packed.insert(packed.end(), key.begin(), key.end());
        for (unsigned int d = 0; d < dim; ++d) {
          packed.push_back(value[d]);
        }
      }
      std::vector<double> gathered;
      for (const auto &part : dealii::Utilities::MPI::all_gather(comm, packed)) {
        gathered.insert(gathered.end(), part.begin(), part.end());
      }
      std::map<std::vector<double>, dealii::Tensor<1, dim>> traction;
      for (std::size_t i = 0; i < gathered.size();) {
        const std::size_t n = static_cast<std::size_t>(gathered[i++]);
        std::vector<double> key(gathered.begin() + static_cast<std::ptrdiff_t>(i),
                                gathered.begin() + static_cast<std::ptrdiff_t>(i + n));
        i += n;
        dealii::Tensor<1, dim> value;
        for (unsigned int d = 0; d < dim; ++d) {
          value[d] = gathered[i++];
        }
        if (!traction.emplace(std::move(key), value).second) {
          throw std::runtime_error("parallel fsi: duplicate interface quadrature point");
        }
      }

      // ---- Solid right-hand side from the traction ----------------------
      dealii::PETScWrappers::MPI::Vector solid_rhs(solid.locally_owned_dofs, comm);
      for (const auto &cell : solid.dof_handler.active_cell_iterators()) {
        if (!cell->is_locally_owned()) {
          continue;
        }
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
            continue;
          }
          solid_face_values.reinit(cell, face);
          const dealii::Point<dim> vertex0 = cell->face(face)->vertex(0);
          const dealii::Point<dim> vertex1 = cell->face(face)->vertex(1);
          const std::vector<double> face_vertices = line_face_key(vertex0, vertex1);
          dealii::Vector<double> cell_rhs(solid_dofs_per_cell);
          for (unsigned int q = 0; q < face_n_q_points; ++q) {
            std::vector<double> key = face_vertices;
            key.push_back(static_cast<double>(
                canonical_quadrature_index(vertex0, vertex1, q, face_n_q_points)));
            const auto found = traction.find(key);
            if (found == traction.end()) {
              throw std::runtime_error("parallel fsi: interface quadrature point without a "
                                       "fluid traction; the meshes must match node to node");
            }
            for (unsigned int k = 0; k < solid_dofs_per_cell; ++k) {
              cell_rhs(k) += (solid_face_values[solid_displacement].value(k, q) * found->second) *
                             solid_face_values.JxW(q);
            }
          }
          cell->get_dof_indices(solid_local_dof_indices);
          solid.constraints.distribute_local_to_global(cell_rhs, solid_local_dof_indices,
                                                       solid_rhs);
        }
      }
      solid_rhs.compress(dealii::VectorOperation::add);

      solid.solve(solid_rhs);

      // ---- Solid interface displacement, reduced over ranks ------------
      // For each interface face the face-local vertex index is mapped to the
      // corresponding cell vertex before the vertex DoF is read, exactly like
      // the serial backend.
      std::vector<double> value_sum(interface_size * dim, 0.0);
      std::vector<unsigned int> value_count(interface_size, 0);
      for (const auto &cell : solid.dof_handler.active_cell_iterators()) {
        if (!cell->is_locally_owned()) {
          continue;
        }
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != interface_id) {
            continue;
          }
          const dealii::ReferenceCell reference_cell = cell->reference_cell();
          const dealii::types::geometric_orientation orientation =
              cell->combined_face_orientation(face);
          for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
            const unsigned int cell_vertex =
                reference_cell.face_to_cell_vertices(face, v, orientation);
            const unsigned int index = find_interface_vertex<dim>(
                interface_vertices, point_key(cell->face(face)->vertex(v)));
            for (unsigned int component = 0; component < dim; ++component) {
              value_sum[index * dim + component] +=
                  solid.solution_relevant[cell->vertex_dof_index(cell_vertex, component)];
            }
            ++value_count[index];
          }
        }
      }
      MPI_Allreduce(MPI_IN_PLACE, value_sum.data(), static_cast<int>(value_sum.size()), MPI_DOUBLE,
                    MPI_SUM, comm);
      MPI_Allreduce(MPI_IN_PLACE, value_count.data(), static_cast<int>(value_count.size()),
                    MPI_UNSIGNED, MPI_SUM, comm);

      DisplacementField<dim> solid_displacement_field;
      for (std::size_t i = 0; i < interface_size; ++i) {
        if (value_count[i] == 0) {
          throw std::runtime_error("parallel fsi: interface vertex without a solid "
                                   "displacement");
        }
        dealii::Tensor<1, dim> value;
        for (unsigned int component = 0; component < dim; ++component) {
          value[component] = value_sum[i * dim + component] / static_cast<double>(value_count[i]);
        }
        solid_displacement_field.emplace(interface_vertices[i], value);
      }

      const DisplacementField<dim> increment =
          field_difference<dim>(solid_displacement_field, displacement);
      const double increment_norm =
          std::sqrt(field_norm_square<dim>(increment, rank, n_ranks, comm));
      const double solid_norm =
          std::sqrt(field_norm_square<dim>(solid_displacement_field, rank, n_ranks, comm));
      residual = increment_norm / std::max(solid_norm, 1e-30);

      if (residual <= tolerance) {
        displacement = solid_displacement_field;
        converged = true;
        break;
      }

      if (relaxation == "aitken" && iteration > 1) {
        const DisplacementField<dim> change = field_difference<dim>(increment, previous_increment);
        const double denominator = field_dot<dim>(change, change, rank, n_ranks, comm);
        if (denominator > 0.0) {
          omega = -previous_omega *
                  field_dot<dim>(previous_increment, change, rank, n_ranks, comm) / denominator;
          omega = std::clamp(omega, aitken_min, aitken_max);
        }
      }
      previous_increment = increment;
      previous_omega = omega;
      field_add_scaled<dim>(displacement, increment, omega);
    }

    if (!converged) {
      throw std::runtime_error(
          "parallel fsi: coupling did not converge in " + std::to_string(max_coupling_iterations) +
          " iterations (relative interface residual " + std::to_string(residual) + ")");
    }

    // One final fluid solve on the converged interface so that the fluid and
    // solid output fields are consistent.
    mesh_motion.apply(displacement);
    fluid.solve();

    coupling_iterations_ = iteration;
    coupling_residual_ = residual;
    double max_displacement = 0.0;
    for (const auto &[key, value] : displacement) {
      (void)key;
      max_displacement = std::max(max_displacement, value.norm());
    }
    interface_displacement_ = max_displacement;
    velocity_l2_norm_ = fluid.velocity_l2;
    pressure_l2_norm_ = fluid.pressure_l2;
    outflow_ = fluid.outflow;

    dealii::PETScWrappers::MPI::Vector matrix_times_solution(solid.locally_owned_dofs, comm);
    solid.matrix.vmult(matrix_times_solution, solid.solution);
    strain_energy_ = 0.5 * (solid.solution * matrix_times_solution);

    // ---- Output -----------------------------------------------------------
    const std::filesystem::path pvtu_path(output_path_);
    const std::filesystem::path directory = pvtu_path.parent_path();
    if (!directory.empty()) {
      std::filesystem::create_directories(directory);
    }

    {
      const VelocityMagnitude<dim> velocity_magnitude;
      dealii::DataOut<dim> data_out;
      data_out.attach_dof_handler(fluid.dof_handler);
      std::vector<std::string> solution_names(dim, "velocity");
      solution_names.emplace_back("pressure");
      std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretation(
          dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
      interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);
      data_out.add_data_vector(fluid.dof_handler, fluid.solution_relevant, solution_names,
                               interpretation);
      data_out.add_data_vector(fluid.dof_handler, fluid.solution_relevant, velocity_magnitude);
      data_out.build_patches(fluid_mapping, degree);

      dealii::DataOutBase::VtkFlags vtk_flags;
      vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
      data_out.set_flags(vtk_flags);

      write_pvtu(data_out, pvtu_path, rank, n_ranks);
    }

    {
      dealii::DataOut<dim> data_out;
      data_out.attach_dof_handler(solid.dof_handler);
      std::vector<std::string> names(dim, "displacement");
      std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretation(
          dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
      data_out.add_data_vector(solid.dof_handler, solid.solution_relevant, names, interpretation);
      data_out.build_patches(solid_mapping, 1);

      dealii::DataOutBase::VtkFlags vtk_flags;
      vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
      data_out.set_flags(vtk_flags);

      write_pvtu(data_out, std::filesystem::path(solid_output_path_), rank, n_ranks);
    }
  }
}

template class ParallelFSI<2>;
template class ParallelFSI<3>;

} // namespace fem
