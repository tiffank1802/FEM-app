#include <fem/solvers/magnetostatics.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function_lib.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/reference_cell.h>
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
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {
namespace {

constexpr const char *domain_material = "domain";

/// Vacuum permeability mu_0 = 4 pi 1e-7 H/m.
constexpr double vacuum_permeability = 4.0e-7 * dealii::numbers::PI;

std::string trim(std::string text) {
  const auto not_space = [](const unsigned char character) {
    return std::isspace(character) == 0;
  };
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

/// Relative permeability, dimensionless.
///
/// The value is parsed by MaterialCard so the backend shares the unit
/// vocabulary of the material system: a bare number means the dimensionless
/// value, an explicit unit must be a dimensionless spelling (`-`, `1`).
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
      throw std::runtime_error("material '" + std::string(domain_material) + "' entry '" +
                               item + "' is not of the form key=value");
    }
    const std::string key = trim(item.substr(0, equals));
    const std::string value = trim(item.substr(equals + 1));
    if (key == "relative_permeability" || key == "mu_r") {
      relative_permeability =
          parse_relative_permeability_value(value, "material 'domain' " + key);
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

/// Nodal magnitude of the magnetic flux density, |B| = |curl A|.
///
/// For the 2D out-of-plane potential `A = A_z e_z` this is exactly
/// `|grad A_z|`, evaluated by DataOut at the patch points of the written VTU.
template <int dim>
class MagneticFluxDensityMagnitude : public dealii::DataPostprocessorScalar<dim> {
public:
  MagneticFluxDensityMagnitude()
      : dealii::DataPostprocessorScalar<dim>("B_magnitude", dealii::update_gradients) {}

  void evaluate_scalar_field(
      const dealii::DataPostprocessorInputs::Scalar<dim> &input_data,
      std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (std::size_t q = 0; q < input_data.solution_gradients.size(); ++q) {
      computed_quantities[q](0) = input_data.solution_gradients[q].norm();
    }
  }
};

} // namespace

template <int dim> const BackendInfo &Magnetostatics<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-magnetostatics";
    info.name = "deal.II Magnetostatics";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::electromagnetics};
    return info;
  }();
  return backend_info;
}

template <int dim> void Magnetostatics<dim>::prepare(const Study &study) {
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

template <int dim> void Magnetostatics<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("Magnetostatics::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  iterations_ = 0;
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

template <int dim> void Magnetostatics<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string Magnetostatics<dim>::status() const { return status_; }

template <int dim> void Magnetostatics<dim>::solve() {
  if constexpr (dim != 2) {
    throw std::runtime_error(
        "magnetostatics: the 3D formulation is the next step; this prototype solves 2D "
        "magnetostatics with the out-of-plane vector potential A_z. The planned 3D extension "
        "is the vector-potential curl-curl formulation with FE_Nedelec (step-97/98 style) and "
        "a gauge condition");
  } else {
    dealii::Triangulation<dim> triangulation;
    MeshReader<dim> reader(triangulation);
    reader.read(study_.mesh_path);

    if (!study_.boundary_conditions.empty()) {
      throw std::runtime_error(
          "magnetostatics: boundary conditions are not supported yet; the vector potential "
          "A_z = 0 is applied on every boundary. Inhomogeneous A_z values and the "
          "dA_z/dn = 0 magnetic-insulation condition are the next step");
    }

    // The element family is chosen from the mesh, but the mesh has to be
    // uniform: FE_SimplexP and FE_Q cannot be mixed.
    bool has_simplex = false;
    bool has_hypercube = false;
    for (const auto &cell : triangulation.active_cell_iterators()) {
      const dealii::ReferenceCell reference_cell = cell->reference_cell();
      if (reference_cell.is_simplex()) {
        has_simplex = true;
      } else if (reference_cell.is_hyper_cube()) {
        has_hypercube = true;
      } else {
        throw std::runtime_error("unsupported cell type '" + reference_cell.to_string() +
                                 "' in mesh '" + study_.mesh_path +
                                 "': only simplex and hypercube cells are supported");
      }
    }
    if (has_simplex && has_hypercube) {
      throw std::runtime_error("mixed simplex/hypercube mesh '" + study_.mesh_path +
                               "' is not supported; use a mesh with a single cell shape");
    }
    if (!has_simplex && !has_hypercube) {
      throw std::runtime_error("mesh '" + study_.mesh_path + "' has no active cells");
    }
    const bool simplex = has_simplex;

    const double relative_permeability = parse_relative_permeability(study_);
    const double permeability = relative_permeability * vacuum_permeability;
    const double reluctivity = 1.0 / permeability;

    const auto current_entry = study_.solver_parameters.find("current_density");
    if (current_entry == study_.solver_parameters.end()) {
      throw std::runtime_error(
          "magnetostatics needs a uniform current density: set solver parameter "
          "'current_density' (J_z, A per squared mesh length unit)");
    }
    const double current_density =
        parse_double(trim(current_entry->second), "solver parameter 'current_density'");

    unsigned int degree = 1;
    if (const auto found = study_.solver_parameters.find("degree");
        found != study_.solver_parameters.end()) {
      degree = parse_positive_integer(found->second, "solver parameter 'degree'");
    }
    unsigned int max_iterations = 1000;
    if (const auto found = study_.solver_parameters.find("max_iterations");
        found != study_.solver_parameters.end()) {
      max_iterations =
          parse_positive_integer(found->second, "solver parameter 'max_iterations'");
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

    std::unique_ptr<dealii::FiniteElement<dim>> fe;
    std::unique_ptr<dealii::Quadrature<dim>> quadrature;
    std::unique_ptr<dealii::Mapping<dim>> mapping;
    if (simplex) {
      fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
      quadrature = std::make_unique<dealii::QGaussSimplex<dim>>(degree + 1);
      mapping = std::make_unique<dealii::MappingFE<dim>>(dealii::FE_SimplexP<dim>(1));
    } else {
      fe = std::make_unique<dealii::FE_Q<dim>>(degree);
      quadrature = std::make_unique<dealii::QGauss<dim>>(degree + 1);
      mapping = std::make_unique<dealii::MappingQ<dim>>(1);
    }

    dealii::DoFHandler<dim> dof_handler(triangulation);
    dof_handler.distribute_dofs(*fe);

    // A_z = 0 on every boundary: the magnetic analogue of a pressure-release
    // wall, and the benchmark condition of the disk test.
    dealii::AffineConstraints<double> constraints;
    const dealii::Functions::ZeroFunction<dim> zero_potential;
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
                               "' has no boundary faces to impose A_z = 0 on");
    }
    for (const dealii::types::boundary_id id : boundary_ids) {
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id,
                                                      zero_potential, constraints);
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

    dealii::FEValues<dim> fe_values(*mapping, *fe, *quadrature,
                                   dealii::update_values | dealii::update_gradients |
                                       dealii::update_JxW_values);
    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    // Weak form: (1/mu) (grad A_z, grad v) = (J_z, v) for every test function v,
    // with A_z = 0 on the boundary (the scalar Laplacian of step-26 with a
    // reluctivity instead of a conductivity and a volumetric source).
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cancelled_.load()) {
        throw std::runtime_error("magnetostatics solve cancelled");
      }
      fe_values.reinit(cell);
      cell_matrix = 0.0;
      cell_rhs = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          cell_rhs(i) += current_density * fe_values.shape_value(i, q) * fe_values.JxW(q);
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_matrix(i, j) += reluctivity *
                                 (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) *
                                 fe_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                             system_matrix, system_rhs);
    }

    const double rhs_norm = system_rhs.l2_norm();
    initial_residual_ = rhs_norm;
    dealii::SolverControl solver_control(
        max_iterations, tolerance * (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(system_matrix, 1.2);
    solver.solve(system_matrix, solution, system_rhs, preconditioner);
    constraints.distribute(solution);
    iterations_ = solver_control.last_step();
    final_residual_ = solver_control.last_value();

    relative_permeability_ = relative_permeability;
    current_density_ = current_density;
    output_path_ = output_file.string();

    // Output: the potential A_z and the flux-density magnitude |B|. Plain text
    // keeps the VTU readable and diffable by the verification harness.
    MagneticFluxDensityMagnitude<dim> b_magnitude;
    dealii::DataOut<dim> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(dof_handler, solution, std::string("A_z"));
    data_out.add_data_vector(solution, b_magnitude);
    data_out.build_patches(*mapping, degree);

    dealii::DataOutBase::VtkFlags vtk_flags;
    vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
    data_out.set_flags(vtk_flags);

    if (const std::filesystem::path parent =
            std::filesystem::path(output_path_).parent_path();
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
}

template class Magnetostatics<2>;
template class Magnetostatics<3>;

} // namespace fem
