#include <fem/solvers/magnetostatics3d.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/numbers.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_nedelec.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/data_postprocessor.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem {
namespace {

constexpr const char *domain_material = "domain";

/// Vacuum permeability mu_0 = 4 pi 1e-7 H/m.
constexpr double vacuum_permeability = 4.0e-7 * dealii::numbers::PI;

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

/// Relative permeability, dimensionless, parsed by MaterialCard so the backend
/// shares the unit vocabulary of the material system.
double parse_relative_permeability_value(const std::string &text, const std::string &what) {
  try {
    MaterialCard card(domain_material);
    card.set("relative_permeability", text);
    return *card.get("relative_permeability");
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

double parse_relative_permeability(const Study &study) {
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    // Documented default: no domain material means vacuum.
    return 1.0;
  }

  double relative_permeability = 1.0;
  std::istringstream stream(entry->second);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::runtime_error("material '" + std::string(domain_material) + "' entry '" + item +
                               "' is not of the form key=value");
    }
    const std::string key = trim(item.substr(0, equals));
    const std::string value = trim(item.substr(equals + 1));
    if (key == "relative_permeability" || key == "mu_r") {
      relative_permeability = parse_relative_permeability_value(value, "material 'domain' " + key);
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key +
                               "' (supported: relative_permeability, mu_r)");
    }
  }

  if (!(relative_permeability > 0.0)) {
    throw std::runtime_error("material 'domain' needs a positive relative permeability, got " +
                             std::to_string(relative_permeability));
  }
  return relative_permeability;
}

/// Curl of a vector-valued field from its component gradients:
/// `curl(u)_i = eps_ijk d_j u_k`.
template <int dim>
dealii::Tensor<1, dim> curl_of(const std::vector<dealii::Tensor<1, dim>> &gradients) {
  dealii::Tensor<1, dim> curl;
  if constexpr (dim == 3) {
    curl[0] = gradients[2][1] - gradients[1][2];
    curl[1] = gradients[0][2] - gradients[2][0];
    curl[2] = gradients[1][0] - gradients[0][1];
  } else if constexpr (dim == 2) {
    curl[0] = gradients[1][0] - gradients[0][1];
  }
  return curl;
}

/// Magnetic flux density `B = curl A` as a vector field.
template <int dim> class MagneticFluxDensity : public dealii::DataPostprocessorVector<dim> {
public:
  MagneticFluxDensity() : dealii::DataPostprocessorVector<dim>("B", dealii::update_gradients) {}

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &input_data,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (std::size_t q = 0; q < input_data.solution_gradients.size(); ++q) {
      const dealii::Tensor<1, dim> curl = curl_of<dim>(input_data.solution_gradients[q]);
      for (unsigned int component = 0; component < dim; ++component) {
        computed_quantities[q](component) = curl[component];
      }
    }
  }
};

/// Magnitude of the magnetic flux density, `|B| = |curl A|`, as a scalar field.
template <int dim> class MagneticFluxDensityMagnitude : public dealii::DataPostprocessor<dim> {
public:
  std::vector<std::string> get_names() const override { return {"B_magnitude"}; }

  dealii::UpdateFlags get_needed_update_flags() const override { return dealii::update_gradients; }

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &input_data,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (std::size_t q = 0; q < input_data.solution_gradients.size(); ++q) {
      computed_quantities[q](0) = curl_of<dim>(input_data.solution_gradients[q]).norm();
    }
  }
};

} // namespace

template <int dim> const BackendInfo &Magnetostatics3D<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-magnetostatics-3d";
    info.name = "deal.II Magnetostatics 3D (Nedelec)";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::electromagnetics};
    return info;
  }();
  return backend_info;
}

template <int dim> void Magnetostatics3D<dim>::prepare(const Study &study) {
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

template <int dim> void Magnetostatics3D<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("Magnetostatics3D::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  iterations_ = 0;
  gauge_dofs_ = 0;
  initial_residual_ = 0.0;
  final_residual_ = 0.0;
  relative_permeability_ = 0.0;
  current_density_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void Magnetostatics3D<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string Magnetostatics3D<dim>::status() const { return status_; }

template <int dim> void Magnetostatics3D<dim>::solve() {
  static_assert(dim == 3, "Magnetostatics3D is the three-dimensional Nedelec backend");

  dealii::Triangulation<dim> triangulation;
  MeshReader<dim> reader(triangulation);
  reader.read(study_.mesh_path);

  if (!study_.boundary_conditions.empty()) {
    throw std::runtime_error(
        "magnetostatics 3D: boundary conditions are not supported yet; the tangential "
        "component of A vanishes on every boundary (A x n = 0, magnetic insulation). "
        "Inhomogeneous values and surface-current conditions are the next step");
  }

  // FE_Nedelec is a hypercube element: no simplex or mixed meshes.
  for (const auto &cell : triangulation.active_cell_iterators()) {
    const dealii::ReferenceCell reference_cell = cell->reference_cell();
    if (!reference_cell.is_hyper_cube()) {
      throw std::runtime_error("unsupported cell type '" + reference_cell.to_string() +
                               "' in mesh '" + study_.mesh_path +
                               "': the 3D magnetostatics backend uses FE_Nedelec on "
                               "hexahedral meshes only");
    }
  }
  if (triangulation.n_active_cells() == 0) {
    throw std::runtime_error("mesh '" + study_.mesh_path + "' has no active cells");
  }

  const double relative_permeability = parse_relative_permeability(study_);
  const double permeability = relative_permeability * vacuum_permeability;
  const double reluctivity = 1.0 / permeability;

  const auto current_entry = study_.solver_parameters.find("current_density");
  if (current_entry == study_.solver_parameters.end()) {
    throw std::runtime_error(
        "magnetostatics 3D needs a uniform current density: set solver parameter "
        "'current_density' (J_z, A per squared mesh length unit)");
  }
  const double current_density =
      parse_double(trim(current_entry->second), "solver parameter 'current_density'");

  unsigned int conductor_material = 1;
  if (const auto found = study_.solver_parameters.find("conductor_material");
      found != study_.solver_parameters.end()) {
    conductor_material =
        parse_positive_integer(found->second, "solver parameter 'conductor_material'");
  }

  // The tree-cotree gauge is implemented for the lowest-order edge element.
  const unsigned int degree = 0;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    const double requested = parse_double(trim(found->second), "solver parameter 'degree'");
    if (requested != 0.0) {
      throw std::runtime_error(
          "magnetostatics 3D uses the lowest-order Nedelec element: solver parameter "
          "'degree' must be 0, got '" +
          trim(found->second) + "'");
    }
  }

  unsigned int max_iterations = 1000;
  if (const auto found = study_.solver_parameters.find("max_iterations");
      found != study_.solver_parameters.end()) {
    max_iterations = parse_positive_integer(found->second, "solver parameter 'max_iterations'");
  }
  double tolerance = 1e-9;
  if (const auto found = study_.solver_parameters.find("tolerance");
      found != study_.solver_parameters.end()) {
    tolerance = parse_double(found->second, "solver parameter 'tolerance'");
    if (!(tolerance > 0.0 && tolerance < 1.0)) {
      throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1), got " +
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

  const dealii::FE_Nedelec<dim> fe(degree);
  const dealii::QGauss<dim> quadrature(degree + 2);
  const dealii::MappingQ<dim> mapping(1);

  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);

  // The conductor subdomain must exist, otherwise the source term is empty
  // and the solution is trivially zero.
  unsigned int conductor_cells = 0;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->material_id() == conductor_material) {
      ++conductor_cells;
    }
  }
  if (conductor_cells == 0) {
    throw std::runtime_error(
        "magnetostatics 3D: the mesh has no cells with the conductor material id " +
        std::to_string(conductor_material) +
        " (set solver parameter 'conductor_material' or the mesh subdomain ids)");
  }

  // Essential boundary condition: A x n = 0 on every boundary (magnetic
  // insulation). It removes the tangential trace, not the dofs themselves.
  dealii::AffineConstraints<double> constraints;
  const dealii::Functions::ZeroFunction<dim> zero_potential(dim);
  std::set<dealii::types::boundary_id> boundary_ids;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (cell->face(face)->at_boundary()) {
        boundary_ids.insert(cell->face(face)->boundary_id());
      }
    }
  }
  if (boundary_ids.empty()) {
    throw std::runtime_error("mesh '" + study_.mesh_path +
                             "' has no boundary faces to impose A x n = 0 on");
  }
  for (const dealii::types::boundary_id id : boundary_ids) {
    dealii::VectorTools::project_boundary_values_curl_conforming_l2(dof_handler, 0, zero_potential,
                                                                    id, constraints, mapping);
  }

  // Tree-cotree gauge: a spanning tree of the vertex graph, A = 0 on its edges.
  // For the lowest-order Nedelec element the local dof `l` of a cell belongs to
  // the cell's line `l`, so the global dof of an edge is read from the cell dof
  // indices.
  std::map<dealii::types::global_dof_index, std::pair<unsigned int, unsigned int>> edge_vertices;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    std::vector<dealii::types::global_dof_index> local_dof_indices(fe.n_dofs_per_cell());
    cell->get_dof_indices(local_dof_indices);
    for (unsigned int line = 0; line < cell->n_lines(); ++line) {
      const auto edge = cell->line(line);
      edge_vertices[local_dof_indices[line]] = {edge->vertex_index(0), edge->vertex_index(1)};
    }
  }

  std::vector<std::vector<std::pair<unsigned int, dealii::types::global_dof_index>>> vertex_edges(
      triangulation.n_vertices());
  for (const auto &[dof, vertices] : edge_vertices) {
    vertex_edges[vertices.first].emplace_back(vertices.second, dof);
    vertex_edges[vertices.second].emplace_back(vertices.first, dof);
  }
  // Seed the tree with the boundary vertices: the essential condition A x n = 0
  // already fixes the gauge potential on the boundary, so the tree gauge must
  // not move it there (the gauge transformation has to keep A x n = 0).
  std::vector<bool> visited(triangulation.n_vertices(), false);
  std::vector<unsigned int> queue;
  queue.reserve(triangulation.n_vertices());
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary()) {
        continue;
      }
      for (const unsigned int vertex : cell->face(face)->vertex_indices()) {
        const unsigned int index = cell->face(face)->vertex_index(vertex);
        if (!visited[index]) {
          visited[index] = true;
          queue.push_back(index);
        }
      }
    }
  }
  unsigned int gauge_dofs = 0;
  for (std::size_t next = 0; next < queue.size(); ++next) {
    const unsigned int vertex = queue[next];
    for (const auto &[neighbor, dof] : vertex_edges[vertex]) {
      if (visited[neighbor]) {
        continue;
      }
      visited[neighbor] = true;
      queue.push_back(neighbor);
      if (!constraints.is_constrained(dof)) {
        constraints.add_line(dof);
        ++gauge_dofs;
      }
    }
  }
  constraints.close();

  dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                          /*keep_constrained_dofs=*/false);
  dealii::SparsityPattern sparsity_pattern;
  sparsity_pattern.copy_from(dsp);
  dealii::SparseMatrix<double> system_matrix(sparsity_pattern);
  dealii::Vector<double> solution(dof_handler.n_dofs());
  dealii::Vector<double> system_rhs(dof_handler.n_dofs());

  dealii::FEValues<dim> fe_values(mapping, fe, quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values);
  const dealii::FEValuesExtractors::Vector vector_field(0);
  const unsigned int dofs_per_cell = fe.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

  // Weak form: ((1/mu) curl A, curl v) = (J, v), with J = J_z e_z in the
  // conductor subdomain only.
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("magnetostatics 3D solve cancelled");
    }
    fe_values.reinit(cell);
    const bool conductor = cell->material_id() == conductor_material;
    cell_matrix = 0.0;
    cell_rhs = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        if (conductor) {
          cell_rhs(i) +=
              current_density * fe_values[vector_field].value(i, q)[dim - 1] * fe_values.JxW(q);
        }
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          cell_matrix(i, j) +=
              reluctivity *
              (fe_values[vector_field].curl(i, q) * fe_values[vector_field].curl(j, q)) *
              fe_values.JxW(q);
        }
      }
    }
    cell->get_dof_indices(local_dof_indices);
    constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices, system_matrix,
                                           system_rhs);
  }

  const double rhs_norm = system_rhs.l2_norm();
  initial_residual_ = rhs_norm;
  dealii::SolverControl solver_control(max_iterations,
                                       tolerance * (rhs_norm > 0.0 ? rhs_norm : 1.0));
  dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
  dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
  preconditioner.initialize(system_matrix, 1.2);
  solver.solve(system_matrix, solution, system_rhs, preconditioner);
  constraints.distribute(solution);
  iterations_ = solver_control.last_step();
  final_residual_ = solver_control.last_value();

  relative_permeability_ = relative_permeability;
  current_density_ = current_density;
  gauge_dofs_ = gauge_dofs;
  output_path_ = output_file.string();

  // Output: the potential A, the flux density B = curl A and its magnitude.
  MagneticFluxDensity<dim> b_field;
  MagneticFluxDensityMagnitude<dim> b_magnitude;
  std::vector<std::string> potential_names(dim);
  for (unsigned int component = 0; component < dim; ++component) {
    potential_names[component] = "A_" + std::string(1, "xyz"[component]);
  }
  const std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      vector_interpretation(dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution, potential_names, vector_interpretation);
  data_out.add_data_vector(solution, b_field);
  data_out.add_data_vector(solution, b_magnitude);
  data_out.build_patches(mapping, degree + 2);

  dealii::DataOutBase::VtkFlags vtk_flags;
  vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
  data_out.set_flags(vtk_flags);

  if (const std::filesystem::path parent = std::filesystem::path(output_path_).parent_path();
      !parent.empty()) {
    std::filesystem::create_directories(parent);
  }
  std::ofstream output{std::filesystem::path(output_path_)};
  if (!output) {
    throw std::runtime_error("cannot open output file '" + output_path_ + "'");
  }
  data_out.write_vtu(output);
  if (!output) {
    throw std::runtime_error("failed to write output file '" + output_path_ + "'");
  }
}

template class Magnetostatics3D<3>;

} // namespace fem
