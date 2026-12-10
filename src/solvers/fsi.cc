#include <fem/solvers/fsi.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function.h>
#include <deal.II/base/point.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/symmetric_tensor.h>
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
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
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
    return youngs_modulus * poisson_ratio /
           ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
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
                               "' has unknown property '" + key +
                               "' (supported: E, nu, rho)");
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

BoundaryConditions parse_boundary_conditions(const Study &study, const MeshMeta &meta,
                                             const BoundarySides &sides, const unsigned int dim,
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
      throw std::runtime_error("solid boundary '" + name + "' has unsupported condition '" +
                               value + "' (expected 'fixed', 'fixed-x' or 'fixed-y')");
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
template <int dim> dealii::types::boundary_id fresh_boundary_id(const dealii::Triangulation<dim> &tria) {
  dealii::types::boundary_id next = 0;
  for (const auto &cell : tria.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (cell->face(face)->at_boundary()) {
        next = std::max(next, cell->face(face)->boundary_id());
      }
    }
  }
  if (next == std::numeric_limits<dealii::types::boundary_id>::max()) {
    throw std::runtime_error("fsi: cannot allocate an interface boundary id");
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
              "fsi: refined meshes are not supported, the interface needs a matching mesh");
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
        throw std::runtime_error("fsi: only 2d meshes are supported");
      }
    }
  }

  if (cells.empty()) {
    throw std::runtime_error("fsi: subdomain " + std::to_string(material) + " has no cells");
  }
  sub.clear();
  sub.create_triangulation(vertices, cells, subcell);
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

/// Velocity magnitude at the output points, for the VTU file.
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

/// Fluid subproblem: Stokes with Taylor-Hood elements on the fluid subdomain.
///
/// The mesh may move between solves; the DoFHandler, the constraints and the
/// sparsity pattern are built once because the topology and the boundary ids
/// do not change.
template <int dim> struct FluidSubproblem {
  dealii::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  const double viscosity;
  const BoundaryConditions &boundary;

  std::unique_ptr<dealii::FE_Q<dim>> velocity_fe;
  std::unique_ptr<dealii::FE_Q<dim>> pressure_fe;
  std::unique_ptr<dealii::FESystem<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  dealii::AffineConstraints<double> constraints;
  dealii::SparsityPattern sparsity;
  dealii::Vector<double> solution;

  double velocity_l2 = 0.0;
  double pressure_l2 = 0.0;
  double outflow = 0.0;

  FluidSubproblem(dealii::Triangulation<dim> &tria_in, const dealii::Mapping<dim> &mapping_in,
                  const unsigned int degree, const double viscosity_in,
                  const BoundaryConditions &boundary_in,
                  const dealii::types::boundary_id interface_id)
      : triangulation(tria_in), mapping(mapping_in), viscosity(viscosity_in),
        boundary(boundary_in), dof_handler(tria_in) {
    velocity_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
    pressure_fe = std::make_unique<dealii::FE_Q<dim>>(degree - 1);
    fe = std::make_unique<dealii::FESystem<dim>>(*velocity_fe, dim, *pressure_fe, 1);
    dof_handler.distribute_dofs(*fe);
    build_constraints(interface_id);
    dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
    dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                            /*keep_constrained_dofs=*/false);
    sparsity.copy_from(dsp);
    solution.reinit(dof_handler.n_dofs());
  }

  void build_constraints(const dealii::types::boundary_id interface_id) {
    std::vector<bool> velocity_components(fe->n_components(), false);
    for (unsigned int d = 0; d < dim; ++d) {
      velocity_components[d] = true;
    }
    std::vector<bool> pressure_components(fe->n_components(), false);
    pressure_components[dim] = true;
    const dealii::ComponentMask velocity_mask(velocity_components);
    const dealii::ComponentMask pressure_mask(pressure_components);

    const dealii::Functions::ZeroFunction<dim> zero_velocity(dim + 1);
    const BoundaryBox<dim> domain = mesh_bounding_box(triangulation);
    dealii::Point<dim> domain_center;
    for (unsigned int d = 0; d < dim; ++d) {
      domain_center[d] = 0.5 * (domain.lower[d] + domain.upper[d]);
    }

    std::set<dealii::types::boundary_id> boundary_ids;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (cell->face(face)->at_boundary()) {
          boundary_ids.insert(cell->face(face)->boundary_id());
        }
      }
    }

    for (const dealii::types::boundary_id id : boundary_ids) {
      if (id == interface_id) {
        // No-slip on the (slowly moving) interface: the steady kinematic
        // condition of a static solid.
        dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id,
                                                         zero_velocity, constraints,
                                                         velocity_mask);
        continue;
      }
      if (const auto prescribed = boundary.pressure.find(id);
          prescribed != boundary.pressure.end()) {
        const dealii::Functions::ConstantFunction<dim> pressure_function(prescribed->second,
                                                                         dim + 1);
        dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id,
                                                         pressure_function, constraints,
                                                         pressure_mask);
        continue;
      }
      const auto inflow = boundary.inlet_peaks.find(id);
      if (inflow == boundary.inlet_peaks.end()) {
        dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id,
                                                         zero_velocity, constraints,
                                                         velocity_mask);
        continue;
      }
      // Parabolic inflow along the inward normal of the boundary.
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
      const ParabolicInflow<dim> profile(box.lower, box.upper, direction, sign, inflow->second);
      dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id, profile,
                                                       constraints, velocity_mask);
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
        throw std::runtime_error("fsi: the fluid mesh has no pressure degrees of freedom");
      }
      constraints.add_line(pin);
    }
    constraints.close();
  }

  void solve() {
    dealii::SparseMatrix<double> system_matrix(sparsity);
    dealii::Vector<double> system_rhs(dof_handler.n_dofs());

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
            cell_matrix(i, j) +=
                (viscosity * scalar_product(grad_phi_u[i], grad_phi_u[j]) -
                 div_phi_u[i] * phi_p[j] - phi_p[i] * div_phi_u[j]) *
                fe_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                             system_matrix, system_rhs);
    }

#ifdef DEAL_II_WITH_UMFPACK
    dealii::SparseDirectUMFPACK direct_solver;
    direct_solver.initialize(system_matrix);
    solution = system_rhs;
    direct_solver.vmult(solution, system_rhs);
#else
    throw std::runtime_error(
        "fsi: this deal.II build has no UMFPACK; the fluid saddle point solve is unavailable");
#endif
    constraints.distribute(solution);

    // Post-processing: velocity/pressure norms and net outflow.
    std::vector<dealii::Tensor<1, dim>> velocity_values(n_q_points);
    std::vector<double> pressure_values(n_q_points);
    double velocity_square = 0.0;
    double pressure_square = 0.0;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      fe_values[velocity].get_function_values(solution, velocity_values);
      fe_values[pressure].get_function_values(solution, pressure_values);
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
      std::vector<dealii::Tensor<1, dim>> face_velocity_values(
          fe_face_values.n_quadrature_points);
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary() ||
              boundary.outlets.count(cell->face(face)->boundary_id()) == 0) {
            continue;
          }
          fe_face_values.reinit(cell, face);
          fe_face_values[velocity].get_function_values(solution, face_velocity_values);
          for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
            net_outflow += (face_velocity_values[q] * fe_face_values.normal_vector(q)) *
                           fe_face_values.JxW(q);
          }
        }
      }
    }

    velocity_l2 = std::sqrt(velocity_square);
    pressure_l2 = std::sqrt(pressure_square);
    outflow = net_outflow;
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

/// Solid subproblem: linear elasticity on the solid subdomain, plane strain.
template <int dim> struct SolidSubproblem {
  dealii::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  std::unique_ptr<dealii::FE_Q<dim>> fe_base;
  std::unique_ptr<dealii::FESystem<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  dealii::AffineConstraints<double> constraints;
  dealii::SparsityPattern sparsity;
  dealii::SparseMatrix<double> matrix;
  dealii::Vector<double> solution;
  double lambda = 0.0;
  double mu = 0.0;

  SolidSubproblem(dealii::Triangulation<dim> &tria_in, const dealii::Mapping<dim> &mapping_in,
                  const SolidMaterial &material, const BoundaryConditions &boundary)
      : triangulation(tria_in), mapping(mapping_in), dof_handler(tria_in),
        lambda(material.lambda()), mu(material.mu()) {
    fe_base = std::make_unique<dealii::FE_Q<dim>>(1);
    fe = std::make_unique<dealii::FESystem<dim>>(*fe_base, dim);
    dof_handler.distribute_dofs(*fe);

    if (boundary.fixed.empty()) {
      throw std::runtime_error("fsi: the solid needs at least one fixed boundary to remove the "
                               "rigid-body modes");
    }
    const dealii::Functions::ZeroFunction<dim> zero_displacement(dim);
    for (const auto &[id, components] : boundary.fixed) {
      dealii::ComponentMask mask;
      if (!components.empty()) {
        mask = dealii::ComponentMask(dim, false);
        for (const unsigned int component : components) {
          mask.set(component, true);
        }
      }
      dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, id,
                                                       zero_displacement, constraints, mask);
    }
    constraints.close();

    dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
    dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                            /*keep_constrained_dofs=*/false);
    sparsity.copy_from(dsp);
    matrix.reinit(sparsity);
    solution.reinit(dof_handler.n_dofs());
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
  }

  void solve(const dealii::Vector<double> &rhs) {
    dealii::Vector<double> right_hand_side(rhs);
    const double rhs_norm = right_hand_side.l2_norm();
    dealii::SolverControl control(1000, 1e-12 * (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(matrix, 1.2);
    solver.solve(matrix, solution, right_hand_side, preconditioner);
    constraints.distribute(solution);
  }
};

/// Laplace-smoothed motion of the fluid mesh driven by the interface
/// displacement; boundary vertices not on the interface stay fixed.
template <int dim> struct MeshMotion {
  dealii::Triangulation<dim> &triangulation;
  const dealii::Mapping<dim> &mapping;
  std::unique_ptr<dealii::FE_Q<dim>> fe_base;
  std::unique_ptr<dealii::FESystem<dim>> fe;
  dealii::DoFHandler<dim> dof_handler;
  std::vector<dealii::Point<dim>> reference_vertices;

  MeshMotion(dealii::Triangulation<dim> &tria_in, const dealii::Mapping<dim> &mapping_in)
      : triangulation(tria_in), mapping(mapping_in), dof_handler(tria_in) {
    fe_base = std::make_unique<dealii::FE_Q<dim>>(1);
    fe = std::make_unique<dealii::FESystem<dim>>(*fe_base, dim);
    dof_handler.distribute_dofs(*fe);
    reference_vertices.resize(triangulation.n_vertices());
    for (const auto &cell : triangulation.active_cell_iterators()) {
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        reference_vertices[cell->vertex_index(v)] = cell->vertex(v);
      }
    }
  }

  void apply(const std::map<std::array<double, dim>, dealii::Tensor<1, dim>> &displacement,
             const dealii::types::boundary_id interface_id) {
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

    dealii::AffineConstraints<double> constraints;
    // First the boundaries that stay fixed, then the interface: a corner
    // vertex shared by both must follow the solid.
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        const unsigned int vertex = cell->vertex_index(v);
        if (boundary_vertices.count(vertex) == 0 || interface_vertices.count(vertex) != 0) {
          continue;
        }
        for (unsigned int component = 0; component < dim; ++component) {
          const dealii::types::global_dof_index dof = cell->vertex_dof_index(v, component);
          if (constraints.is_constrained(dof)) {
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
          message << "fsi: interface vertex (" << reference_vertices[vertex][0];
          for (unsigned int d = 1; d < dim; ++d) {
            message << ", " << reference_vertices[vertex][d];
          }
          message << ") without a displacement";
          throw std::runtime_error(message.str());
        }
        for (unsigned int component = 0; component < dim; ++component) {
          const dealii::types::global_dof_index dof = cell->vertex_dof_index(v, component);
          if (!constraints.is_constrained(dof)) {
            constraints.add_line(dof);
          }
          constraints.set_inhomogeneity(dof, found->second[component]);
        }
      }
    }
    constraints.close();

    dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
    dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                            /*keep_constrained_dofs=*/false);
    dealii::SparsityPattern sparsity;
    sparsity.copy_from(dsp);
    dealii::SparseMatrix<double> matrix(sparsity);
    dealii::Vector<double> rhs(dof_handler.n_dofs());
    dealii::Vector<double> solution(dof_handler.n_dofs());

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
      constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices, matrix,
                                             rhs);
    }

    dealii::SolverControl control(1000, 1e-14 * (rhs.l2_norm() > 0.0 ? rhs.l2_norm() : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(matrix, 1.2);
    solver.solve(matrix, solution, rhs, preconditioner);
    constraints.distribute(solution);

    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        dealii::Tensor<1, dim> offset;
        for (unsigned int component = 0; component < dim; ++component) {
          offset[component] = solution[cell->vertex_dof_index(v, component)];
        }
        cell->vertex(v) = reference_vertices[cell->vertex_index(v)] + offset;
      }
    }
  }
};

/// Interface displacement, keyed by the reference coordinate of the vertex.
template <int dim>
using DisplacementField = std::map<std::array<double, dim>, dealii::Tensor<1, dim>>;

template <typename Field> double field_norm(const Field &field) {
  double square = 0.0;
  for (const auto &[key, value] : field) {
    square += value.norm_square();
  }
  return std::sqrt(square);
}

template <typename Field> double field_max_norm(const Field &field) {
  double maximum = 0.0;
  for (const auto &[key, value] : field) {
    maximum = std::max(maximum, value.norm());
  }
  return maximum;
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

template <typename Field> Field field_difference(const Field &a, const Field &b) {
  Field difference;
  auto other = b.begin();
  for (const auto &[key, value] : a) {
    difference.emplace(key, value - other->second);
    ++other;
  }
  return difference;
}

template <typename Field>
void field_add_scaled(Field &a, const Field &b, const double factor) {
  auto other = b.begin();
  for (auto &[key, value] : a) {
    value += factor * other->second;
    ++other;
  }
}

} // namespace

template <int dim> const BackendInfo &FluidStructureInteraction<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-fsi";
    info.name = "deal.II Fluid-Structure Interaction";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void FluidStructureInteraction<dim>::prepare(const Study &study) {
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

template <int dim> void FluidStructureInteraction<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("FluidStructureInteraction::run() called before prepare()");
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

template <int dim> void FluidStructureInteraction<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string FluidStructureInteraction<dim>::status() const { return status_; }

template <int dim> void FluidStructureInteraction<dim>::solve() {
  if constexpr (dim != 2) {
    throw std::runtime_error("fsi: only 2d meshes are supported");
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
      throw std::runtime_error("fsi: the mesh needs exactly two subdomains (fluid and solid), "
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
      throw std::runtime_error("fsi: fluid_subdomain and solid_subdomain must be the two "
                               "distinct material ids of the mesh");
    }

    // ---- Materials and boundary conditions ---------------------------------
    const FluidMaterial fluid_material = parse_fluid_material(study_);
    const SolidMaterial solid_material = parse_solid_material(study_);

    double inflow = 1.0;
    if (const auto found = study_.solver_parameters.find("inflow");
        found != study_.solver_parameters.end()) {
      inflow = parse_double(found->second, "solver parameter 'inflow'");
      if (!(inflow > 0.0)) {
        throw std::runtime_error("solver parameter 'inflow' must be positive, got " +
                                 found->second);
      }
    }

    const BoundarySides sides = boundary_sides(full, fluid_id, solid_id);
    const BoundaryConditions boundary =
        parse_boundary_conditions(study_, meta, sides, dim, inflow);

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
      max_coupling_iterations = parse_positive_integer(
          found->second, "solver parameter 'max_coupling_iterations'");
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
        throw std::runtime_error(
            "solver parameter 'relaxation_factor' must be in (0, 2], got " + found->second);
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
    FluidSubproblem<dim> fluid(fluid_mesh, fluid_mapping, degree, fluid_material.viscosity,
                               boundary, interface_id);
    SolidSubproblem<dim> solid(solid_mesh, solid_mapping, solid_material, boundary);
    MeshMotion<dim> mesh_motion(fluid_mesh, fluid_mapping);

    // ---- Interface pairing (matching meshes) --------------------------------
    using FluidCell = typename dealii::DoFHandler<dim>::active_cell_iterator;
    using SolidCell = typename dealii::DoFHandler<dim>::active_cell_iterator;
    std::vector<std::pair<FluidCell, unsigned int>> fluid_faces;
    std::vector<std::pair<SolidCell, unsigned int>> solid_faces;
    const auto collect_faces = [interface_id](auto &dof_handler, auto &faces) {
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        for (const unsigned int face : cell->face_indices()) {
          if (cell->face(face)->at_boundary() &&
              cell->face(face)->boundary_id() == interface_id) {
            faces.emplace_back(cell, face);
          }
        }
      }
    };
    collect_faces(fluid.dof_handler, fluid_faces);
    collect_faces(solid.dof_handler, solid_faces);
    if (fluid_faces.empty() || solid_faces.empty()) {
      throw std::runtime_error("fsi: the mesh has no interface between the fluid and the solid");
    }

    // Key of a face: its sorted vertex coordinates.
    const auto face_key = [](const auto &face) {
      std::vector<std::array<double, dim>> points(face->n_vertices());
      for (unsigned int v = 0; v < face->n_vertices(); ++v) {
        for (unsigned int d = 0; d < dim; ++d) {
          points[v][d] = face->vertex(v)[d];
        }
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
    };

    std::map<std::vector<double>, unsigned int> solid_face_by_key;
    for (unsigned int i = 0; i < solid_faces.size(); ++i) {
      const auto key = face_key(solid_faces[i].first->face(solid_faces[i].second));
      if (!solid_face_by_key.emplace(key, i).second) {
        throw std::runtime_error("fsi: duplicate interface face on the solid side");
      }
    }
    if (fluid_faces.size() != solid_faces.size()) {
      throw std::runtime_error(
          "fsi: the fluid and solid interface faces do not match (" +
          std::to_string(fluid_faces.size()) + " vs " + std::to_string(solid_faces.size()) +
          "); the meshes must match node to node");
    }
    std::vector<unsigned int> fluid_to_solid(fluid_faces.size());
    for (unsigned int i = 0; i < fluid_faces.size(); ++i) {
      const auto key = face_key(fluid_faces[i].first->face(fluid_faces[i].second));
      const auto found = solid_face_by_key.find(key);
      if (found == solid_face_by_key.end()) {
        throw std::runtime_error("fsi: the fluid and solid interface faces do not match; the "
                                 "meshes must match node to node");
      }
      fluid_to_solid[i] = found->second;
    }

    // Interface displacement, keyed by reference coordinate. Every interface
    // vertex is reached through the fluid interface faces.
    DisplacementField<dim> displacement;
    for (const auto &[cell, face] : fluid_faces) {
      for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
        displacement.emplace(point_key(cell->face(face)->vertex(v)),
                             dealii::Tensor<1, dim>());
      }
    }

    // ---- Coupling loop ------------------------------------------------------
    const dealii::QGauss<dim - 1> face_quadrature(degree + 1);
    dealii::FEFaceValues<dim> fluid_face_values(
        fluid_mapping, *fluid.fe, face_quadrature,
        dealii::update_values | dealii::update_gradients | dealii::update_JxW_values);
    dealii::FEFaceValues<dim> solid_face_values(
        solid_mapping, *solid.fe, face_quadrature,
        dealii::update_values | dealii::update_normal_vectors | dealii::update_JxW_values);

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
      if (cancelled_.load()) {
        throw std::runtime_error("fsi solve cancelled");
      }

      mesh_motion.apply(displacement, interface_id);
      fluid.solve();

      // Fluid traction on the solid interface.
      dealii::Vector<double> solid_rhs(solid.dof_handler.n_dofs());
      for (unsigned int i = 0; i < fluid_faces.size(); ++i) {
        const auto &[fluid_cell, fluid_face] = fluid_faces[i];
        const auto &[solid_cell, solid_face] = solid_faces[fluid_to_solid[i]];
        fluid_face_values.reinit(fluid_cell, fluid_face);
        solid_face_values.reinit(solid_cell, solid_face);

        fluid_face_values[fluid_velocity].get_function_gradients(fluid.solution,
                                                                  fluid_gradients);
        fluid_face_values[fluid_pressure].get_function_values(fluid.solution, fluid_pressures);

        dealii::Vector<double> cell_rhs(solid_dofs_per_cell);
        for (unsigned int q = 0; q < face_n_q_points; ++q) {
          // Traction the fluid exerts on the solid: sigma_f . n_solid.
          const dealii::Tensor<1, dim> traction =
              fluid.traction(fluid_gradients[q], fluid_pressures[q],
                             solid_face_values.normal_vector(q));
          for (unsigned int k = 0; k < solid_dofs_per_cell; ++k) {
            cell_rhs(k) +=
                (solid_face_values[solid_displacement].value(k, q) * traction) *
                solid_face_values.JxW(q);
          }
        }
        solid_cell->get_dof_indices(solid_local_dof_indices);
        solid.constraints.distribute_local_to_global(cell_rhs, solid_local_dof_indices,
                                                      solid_rhs);
      }

      solid.solve(solid_rhs);

      // Solid interface displacement. `v` is a face-local vertex index, so it
      // must be mapped to the cell vertex before reading the vertex DoF.
      DisplacementField<dim> solid_displacement_field;
      for (const auto &[cell, face] : solid_faces) {
        const dealii::ReferenceCell reference_cell = cell->reference_cell();
        const dealii::types::geometric_orientation orientation =
            cell->combined_face_orientation(face);
        for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
          const unsigned int cell_vertex =
              reference_cell.face_to_cell_vertices(face, v, orientation);
          dealii::Tensor<1, dim> value;
          for (unsigned int component = 0; component < dim; ++component) {
            value[component] =
                solid.solution[cell->vertex_dof_index(cell_vertex, component)];
          }
          solid_displacement_field.emplace(point_key(cell->face(face)->vertex(v)), value);
        }
      }
      if (solid_displacement_field.size() != displacement.size()) {
        throw std::runtime_error("fsi: interface vertex mismatch between fluid and solid");
      }

      const DisplacementField<dim> increment =
          field_difference(solid_displacement_field, displacement);
      const double increment_norm = field_norm(increment);
      const double solid_norm = field_norm(solid_displacement_field);
      residual = increment_norm / std::max(solid_norm, 1e-30);

      if (residual <= tolerance) {
        displacement = solid_displacement_field;
        converged = true;
        break;
      }

      if (relaxation == "aitken" && iteration > 1) {
        const DisplacementField<dim> change =
            field_difference(increment, previous_increment);
        const double denominator = field_dot(change, change);
        if (denominator > 0.0) {
          omega = -previous_omega * field_dot(previous_increment, change) / denominator;
          omega = std::clamp(omega, aitken_min, aitken_max);
        }
      }
      previous_increment = increment;
      previous_omega = omega;
      field_add_scaled(displacement, increment, omega);
    }

    if (!converged) {
      throw std::runtime_error("fsi: coupling did not converge in " +
                               std::to_string(max_coupling_iterations) +
                               " iterations (relative interface residual " +
                               std::to_string(residual) + ")");
    }

    // One final fluid solve on the converged interface so that the fluid and
    // solid output fields are consistent.
    mesh_motion.apply(displacement, interface_id);
    fluid.solve();

    coupling_iterations_ = iteration;
    coupling_residual_ = residual;
    interface_displacement_ = field_max_norm(displacement);
    velocity_l2_norm_ = fluid.velocity_l2;
    pressure_l2_norm_ = fluid.pressure_l2;
    outflow_ = fluid.outflow;

    dealii::Vector<double> matrix_times_solution(solid.dof_handler.n_dofs());
    solid.matrix.vmult(matrix_times_solution, solid.solution);
    strain_energy_ = 0.5 * (solid.solution * matrix_times_solution);

    // ---- Output -------------------------------------------------------------
    if (const std::filesystem::path parent =
            std::filesystem::path(output_path_).parent_path();
        !parent.empty()) {
      std::filesystem::create_directories(parent);
    }

    {
      const VelocityMagnitude<dim> velocity_magnitude;
      dealii::DataOut<dim> data_out;
      data_out.attach_dof_handler(fluid.dof_handler);
      std::vector<std::string> solution_names(dim, "velocity");
      solution_names.emplace_back("pressure");
      std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
          interpretation(
              dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
      interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);
      data_out.add_data_vector(fluid.solution, solution_names,
                                dealii::DataOut<dim>::type_dof_data, interpretation);
      data_out.add_data_vector(fluid.solution, velocity_magnitude);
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
      std::vector<std::string> names(dim, "displacement");
      std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
          interpretation(
              dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
      data_out.add_data_vector(solid.solution, names, dealii::DataOut<dim>::type_dof_data,
                               interpretation);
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

template class FluidStructureInteraction<2>;
template class FluidStructureInteraction<3>;

} // namespace fem
