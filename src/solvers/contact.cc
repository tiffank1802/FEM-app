#include <fem/solvers/contact.h>

#include "contact_formulation.h"

#include <fem/io/mesh_reader.h>

#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/symmetric_tensor.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/component_mask.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_values_extractors.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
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
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace fem {

using namespace contact_formulation;

template <int dim> const BackendInfo &ContactMechanics<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-contact";
    info.name = "deal.II Contact Mechanics";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::static_structural};
    return info;
  }();
  return backend_info;
}

template <int dim> void ContactMechanics<dim>::prepare(const Study &study) {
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

template <int dim> void ContactMechanics<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ContactMechanics::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  contact_iterations_ = 0;
  minimum_gap_ = 0.0;
  contact_force_ = 0.0;
  maximum_contact_pressure_ = 0.0;
  force_imbalance_ = 0.0;
  friction_coefficient_ = 0.0;
  friction_force_ = 0.0;
  sticking_pairs_ = 0;
  slipping_pairs_ = 0;
  maximum_slip_ = 0.0;
  slave_material_ = 0;
  contact_resultants_.clear();
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void ContactMechanics<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ContactMechanics<dim>::status() const { return status_; }

template <int dim> void ContactMechanics<dim>::solve() {
  dealii::Triangulation<dim> triangulation;
  MeshReader<dim> reader(triangulation);
  const MeshMeta meta = reader.read(study_.mesh_path);

  // The element family is chosen from the mesh, but the mesh has to be
  // uniform: FESystem(FE_SimplexP) and FESystem(FE_Q) cannot be mixed.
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

  // Every subdomain gets a material: material_<id> wins over domain.
  std::set<unsigned int> material_ids;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    material_ids.insert(cell->material_id());
  }
  const std::map<unsigned int, ElasticMaterial> materials =
      parse_materials(study_, material_ids);

  std::map<std::string, dealii::types::boundary_id> id_by_name;
  for (const auto &[id, name] : meta.boundary_names) {
    const auto boundary_id = static_cast<dealii::types::boundary_id>(id);
    if (!id_by_name.emplace(name, boundary_id).second) {
      throw std::runtime_error("mesh metadata lists boundary name '" + name + "' twice");
    }
  }
  const BoundaryConditions boundary = parse_boundary_conditions(study_, id_by_name, dim);
  if (boundary.contact.empty()) {
    throw std::runtime_error(
        "contact mechanics requires at least one boundary with condition 'contact'");
  }

  // Which body (subdomain) each contact boundary belongs to.
  std::map<dealii::types::boundary_id, std::set<unsigned int>> contact_boundary_materials;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary() ||
          boundary.contact.count(cell->face(face)->boundary_id()) == 0) {
        continue;
      }
      contact_boundary_materials[cell->face(face)->boundary_id()].insert(
          cell->material_id());
    }
  }
  std::set<unsigned int> contact_materials;
  std::map<unsigned int, std::set<dealii::types::boundary_id>> boundaries_by_material;
  for (const auto &[id, bodies] : contact_boundary_materials) {
    if (bodies.size() != 1) {
      throw std::runtime_error(
          "contact boundary " + std::to_string(static_cast<unsigned int>(id)) +
          " touches more than one subdomain; give each body's contact surface its own "
          "boundary id");
    }
    const unsigned int material = *bodies.begin();
    contact_materials.insert(material);
    boundaries_by_material[material].insert(id);
  }
  if (contact_materials.size() > 2) {
    throw std::runtime_error(
        "contact mechanics supports one rigid plane or two deformable bodies, but the "
        "contact boundaries belong to " +
        std::to_string(contact_materials.size()) + " subdomains");
  }
  const bool two_body = contact_materials.size() == 2;

  unsigned int degree = 1;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  unsigned int load_steps = 1;
  if (const auto found = study_.solver_parameters.find("load_steps");
      found != study_.solver_parameters.end()) {
    load_steps = parse_positive_integer(found->second, "solver parameter 'load_steps'");
  }
  unsigned int max_iterations = 50;
  if (const auto found = study_.solver_parameters.find("max_iterations");
      found != study_.solver_parameters.end()) {
    max_iterations = parse_positive_integer(found->second, "solver parameter 'max_iterations'");
  }
  double contact_tolerance = default_contact_tolerance;
  if (const auto found = study_.solver_parameters.find("contact_tolerance");
      found != study_.solver_parameters.end()) {
    contact_tolerance = parse_double(found->second, "solver parameter 'contact_tolerance'");
    if (!(contact_tolerance > 0.0)) {
      throw std::runtime_error("solver parameter 'contact_tolerance' must be positive, got " +
                               found->second);
    }
  }
  double penalty = default_penalty_factor;
  if (const auto found = study_.solver_parameters.find("penalty");
      found != study_.solver_parameters.end()) {
    penalty = parse_double(found->second, "solver parameter 'penalty'");
    if (!(penalty > 0.0)) {
      throw std::runtime_error("solver parameter 'penalty' must be positive, got " + found->second);
    }
  } else {
    double largest_modulus = 0.0;
    for (const auto &[id, material] : materials) {
      largest_modulus = std::max(largest_modulus, material.youngs_modulus);
    }
    penalty = default_penalty_factor * largest_modulus;
  }

  // Coulomb friction coefficient (0 keeps the frictionless path) and the
  // tangential penalty of the friction regularisation.
  double friction = default_friction;
  if (const auto found = study_.solver_parameters.find("friction");
      found != study_.solver_parameters.end()) {
    friction = parse_double(found->second, "solver parameter 'friction'");
    if (friction < 0.0) {
      throw std::runtime_error("solver parameter 'friction' must be non-negative, got " +
                               found->second);
    }
  }
  double friction_penalty = penalty;
  if (const auto found = study_.solver_parameters.find("friction_penalty");
      found != study_.solver_parameters.end()) {
    friction_penalty = parse_double(found->second, "solver parameter 'friction_penalty'");
    if (!(friction_penalty > 0.0)) {
      throw std::runtime_error("solver parameter 'friction_penalty' must be positive, got " +
                               found->second);
    }
  }
  // Regularization of the slip direction in the friction tangent: keeps the
  // saddle-point system invertible when a point slips in a one-dimensional
  // tangent space (2d). It does not change the converged solution.
  constexpr double friction_regularization = 0.5;
  if (friction > 0.0 &&
      study_.solver_parameters.find("max_iterations") == study_.solver_parameters.end()) {
    // The slip amount of a friction point converges at a structural-stiffness
    // rate, so frictional solves need a larger iteration budget than
    // frictionless ones.
    max_iterations = 500;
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

  std::unique_ptr<dealii::FiniteElement<dim>> fe;
  std::unique_ptr<dealii::Quadrature<dim>> quadrature;
  std::unique_ptr<dealii::Quadrature<dim - 1>> face_quadrature;
  std::unique_ptr<dealii::Mapping<dim>> mapping;
  if (simplex) {
    fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
    quadrature = std::make_unique<dealii::QGaussSimplex<dim>>(degree + 1);
    face_quadrature = std::make_unique<dealii::QGaussSimplex<dim - 1>>(degree + 1);
    mapping = std::make_unique<dealii::MappingFE<dim>>(dealii::FE_SimplexP<dim>(1));
  } else {
    fe = std::make_unique<dealii::FE_Q<dim>>(degree);
    quadrature = std::make_unique<dealii::QGauss<dim>>(degree + 1);
    face_quadrature = std::make_unique<dealii::QGauss<dim - 1>>(degree + 1);
    mapping = std::make_unique<dealii::MappingQ<dim>>(1);
  }

  const dealii::FESystem<dim> fe_system(*fe, dim);
  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe_system);

  dealii::AffineConstraints<double> constraints;
  const dealii::Functions::ZeroFunction<dim> zero_displacement(dim);
  for (const auto &[id, components] : boundary.fixed) {
    // An empty component list selects every component (plain `fixed`).
    dealii::ComponentMask mask;
    if (!components.empty()) {
      mask = dealii::ComponentMask(dim, false);
      for (const unsigned int component : components) {
        mask.set(component, true);
      }
    }
    dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, zero_displacement,
                                                     constraints, mask);
  }
  constraints.close();

  dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                          /*keep_constrained_dofs=*/false);
  dealii::SparsityPattern sparsity_pattern;
  sparsity_pattern.copy_from(dsp);

  dealii::SparseMatrix<double> stiffness_matrix(sparsity_pattern);
  dealii::Vector<double> external_force(dof_handler.n_dofs());
  dealii::Vector<double> solution(dof_handler.n_dofs());

  const dealii::FEValuesExtractors::Vector displacements(0);
  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values);
  dealii::FEFaceValues<dim> fe_face_values(
      *mapping, fe_system, *face_quadrature,
      dealii::update_values | dealii::update_quadrature_points | dealii::update_normal_vectors |
          dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  const unsigned int n_face_q_points = face_quadrature->size();
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);

  // Elastic stiffness matrix, step-8 style: eps(v) : C : eps(u) with
  // C : eps = lambda * trace(eps) * I + 2 * mu * eps, with the material of
  // each subdomain.
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("contact solve cancelled");
    }
    const ElasticMaterial &material = materials.at(cell->material_id());
    const double lambda = material.lambda();
    const double mu = material.mu();
    fe_values.reinit(cell);
    cell_matrix = 0.0;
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
    constraints.distribute_local_to_global(cell_matrix, local_dof_indices, stiffness_matrix);
  }

  const auto is_contact_face = [&boundary](const auto &cell, const unsigned int face) {
    return cell->face(face)->at_boundary() &&
           boundary.contact.count(cell->face(face)->boundary_id()) != 0;
  };

  // Support points of the displacement space on all contact boundaries,
  // keyed by their component-0 dof (the map keeps a deterministic order).
  std::map<dealii::types::global_dof_index, ContactNode<dim>> all_nodes;
  dealii::Tensor<1, dim> plane_normal_sum;
  std::vector<dealii::Point<dim>> contact_vertices;
  const std::vector<dealii::Point<dim>> support_points = fe_system.get_unit_support_points();
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!is_contact_face(cell, face)) {
        continue;
      }
      const dealii::types::boundary_id boundary_id = cell->face(face)->boundary_id();
      fe_face_values.reinit(cell, face);
      cell->get_dof_indices(local_dof_indices);
      for (unsigned int q = 0; q < n_face_q_points; ++q) {
        const double JxW = fe_face_values.JxW(q);
        const dealii::Tensor<1, dim> normal = fe_face_values.normal_vector(q);
        plane_normal_sum += normal * JxW;
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          // Only support points that actually lie on this face: shape
          // functions of the other cell dofs vanish on the face.
          const double shape = fe_face_values.shape_value(i, q);
          if (shape <= 1e-12) {
            continue;
          }
          const auto [component, base] = fe_system.system_to_component_index(i);
          const auto key = local_dof_indices[fe_system.component_to_system_index(0, base)];
          auto [entry, inserted] = all_nodes.try_emplace(key);
          ContactNode<dim> &node = entry->second;
          if (inserted) {
            node.key = key;
            node.point = mapping->transform_unit_to_real_cell(cell, support_points[i]);
            node.material = cell->material_id();
            node.boundary = boundary_id;
          }
          node.dofs[component] = local_dof_indices[i];
          if (component == 0) {
            node.area += shape * JxW;
            node.normal_sum += normal * shape * JxW;
          }
        }
      }
      const auto boundary_face = cell->face(face);
      for (unsigned int vertex = 0; vertex < boundary_face->n_vertices(); ++vertex) {
        contact_vertices.push_back(boundary_face->vertex(vertex));
      }
    }
  }
  if (all_nodes.empty()) {
    throw std::runtime_error("contact boundary names have no boundary faces in mesh '" +
                             study_.mesh_path + "'");
  }

  // Pairs of the contact constraints. In both modes a pair is one row
  //   gap = gap0 - sum(weight * u_dof)
  // and the multiplier of the row is the compressive nodal force.
  std::vector<ContactPair<dim>> pairs;
  ContactPlane<dim> plane;

  if (!two_body) {
    // Rigid plane, as before. The plane normal is the area-weighted average
    // outward normal of the contact boundary and the plane passes through
    // its outermost point in that direction: for a planar contact boundary
    // this is exactly the boundary plane, for a curved one (e.g. a cylinder
    // pressed on a floor) the tangent plane at the closest point.
    if (plane_normal_sum.norm() <= std::numeric_limits<double>::min()) {
      throw std::runtime_error(
          "cannot determine the rigid plane: the outward normals of the contact boundary cancel");
    }
    plane.normal = plane_normal_sum / plane_normal_sum.norm();
    double extreme_projection = -std::numeric_limits<double>::infinity();
    for (const auto &vertex : contact_vertices) {
      const double projection = vertex * plane.normal;
      if (projection > extreme_projection) {
        extreme_projection = projection;
        plane.origin = vertex;
      }
    }
    slave_material_ = contact_materials.empty() ? 0 : *contact_materials.begin();

    for (auto &[key, node] : all_nodes) {
      node.key = key;
      // Initial normal gap, (origin - point) . normal.
      const double gap0 = (plane.origin - node.point) * plane.normal;
      ContactPair<dim> pair;
      pair.gap0 = gap0;
      pair.area = node.area;
      pair.slave_key = key;
      for (unsigned int component = 0; component < dim; ++component) {
        const auto dof = node.dofs[component];
        if (constraints.is_constrained(dof)) {
          continue;
        }
        pair.entries.push_back({dof, component, plane.normal[component], node.material});
      }
      if (friction > 0.0) {
        // Tangential gap operator: the rigid plane does not move, so only the
        // slave dofs enter, with the tangent basis of the plane normal.
        pair.tangents = tangent_basis<dim>(plane.normal);
        for (const ContactEntry &entry : pair.entries) {
          for (unsigned int tangent = 0; tangent < dim - 1; ++tangent) {
            const double weight = pair.tangents[tangent][entry.component];
            if (std::abs(weight) <= 1e-14) {
              continue;
            }
            pair.tangential_entries.push_back(
                {entry.dof, entry.component, tangent, weight, entry.material});
          }
        }
      }
      pairs.push_back(std::move(pair));
    }
  } else {
    // Two deformable bodies in one triangulation: node-to-surface pairing of
    // the slave surface against the closest projection on the master surface.
    std::array<unsigned int, 2> bodies{};
    std::size_t body = 0;
    for (const unsigned int material : contact_materials) {
      bodies[body++] = material;
    }

    unsigned int slave_material = 0;
    if (const auto found = study_.solver_parameters.find("slave_material");
        found != study_.solver_parameters.end()) {
      slave_material =
          parse_positive_integer(found->second, "solver parameter 'slave_material'");
      if (slave_material != bodies[0] && slave_material != bodies[1]) {
        throw std::runtime_error(
            "solver parameter 'slave_material' must be one of the contact subdomain ids " +
            std::to_string(bodies[0]) + " or " + std::to_string(bodies[1]) + ", got " +
            std::to_string(slave_material));
      }
    } else {
      // The finer surface is the slave (more support points); ties go to the
      // larger material id so the choice is deterministic.
      std::array<std::size_t, 2> node_counts{{0, 0}};
      for (const auto &[key, node] : all_nodes) {
        node_counts[node.material == bodies[0] ? 0 : 1] += 1;
      }
      if (node_counts[0] != node_counts[1]) {
        slave_material = node_counts[0] > node_counts[1] ? bodies[0] : bodies[1];
      } else {
        slave_material = std::max(bodies[0], bodies[1]);
      }
    }
    const unsigned int master_material =
        slave_material == bodies[0] ? bodies[1] : bodies[0];
    slave_material_ = slave_material;
    const std::set<dealii::types::boundary_id> &master_boundaries =
        boundaries_by_material.at(master_material);

    for (const auto &[key, node] : all_nodes) {
      if (node.material != slave_material) {
        continue;
      }
      if (node.normal_sum.norm() <= std::numeric_limits<double>::min()) {
        throw std::runtime_error("cannot determine the outward normal of contact support point " +
                                 std::to_string(static_cast<unsigned int>(key)));
      }
      const dealii::Tensor<1, dim> normal = node.normal_sum / node.normal_sum.norm();

      const SurfaceProjection<dim> projection =
          project_to_surface(node.point, dof_handler, master_boundaries);
      if (!std::isfinite(projection.distance)) {
        throw std::runtime_error(
            "no master contact face found for slave support point " +
            std::to_string(static_cast<unsigned int>(key)) + " on material " +
            std::to_string(slave_material));
      }

      // Shape values of the master element at the projection point.
      const dealii::Quadrature<dim - 1> projection_quadrature(
          std::vector<dealii::Point<dim - 1>>{projection.reference});
      dealii::FEFaceValues<dim> projection_values(
          *mapping, fe_system, projection_quadrature,
          dealii::update_values | dealii::update_normal_vectors | dealii::update_JxW_values);
      projection_values.reinit(projection.cell, projection.face);
      std::vector<dealii::types::global_dof_index> projection_dofs(dofs_per_cell);
      projection.cell->get_dof_indices(projection_dofs);

      ContactPair<dim> pair;
      pair.gap0 = (projection.point - node.point) * normal;
      pair.area = node.area;
      pair.slave_key = key;
      if (friction > 0.0) {
        pair.tangents = tangent_basis<dim>(normal);
      }
      std::set<dealii::types::global_dof_index> pair_dofs;

      const auto add_entry = [&pair, &pair_dofs, &friction](const ContactEntry &entry,
                                                            const double scale) {
        if (!pair_dofs.insert(entry.dof).second) {
          throw std::runtime_error(
              "the two contact surfaces share support point dof " +
              std::to_string(static_cast<unsigned int>(entry.dof)) +
              "; the bodies must be disconnected subdomains (leave a gap between them)");
        }
        pair.entries.push_back(entry);
        if (friction > 0.0) {
          // Tangential gap operator: slave weights are the tangent components,
          // master weights are the interpolated (-shape) tangent components.
          for (unsigned int tangent = 0; tangent < dim - 1; ++tangent) {
            const double weight = scale * pair.tangents[tangent][entry.component];
            if (std::abs(weight) <= 1e-14) {
              continue;
            }
            pair.tangential_entries.push_back(
                {entry.dof, entry.component, tangent, weight, entry.material});
          }
        }
      };

      for (unsigned int component = 0; component < dim; ++component) {
        const auto dof = node.dofs[component];
        if (constraints.is_constrained(dof)) {
          continue;
        }
        add_entry({dof, component, normal[component], slave_material}, 1.0);
      }
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        const double shape = projection_values.shape_value(i, 0);
        if (std::abs(shape) <= 1e-14) {
          continue;
        }
        const auto dof = projection_dofs[i];
        if (constraints.is_constrained(dof)) {
          continue;
        }
        const auto [component, base] = fe_system.system_to_component_index(i);
        add_entry({dof, component, -shape * normal[component], master_material}, -shape);
      }

      if (!pair.entries.empty()) {
        pairs.push_back(std::move(pair));
      }
    }
    if (pairs.empty()) {
      throw std::runtime_error("two-body contact found no free contact pair between the bodies");
    }
  }

  // Mixed primal-dual active set: the contact forces are unknowns of the
  // saddle-point system
  //   [ K  B^T ] [u]   [f ]
  //   [ B   0  ] [t] = [g0]
  // with B the nodal normal gap operator of the active points, and the active
  // set follows the primal-dual criterion `t - penalty * gap > 0`.
  //
  // Coulomb friction is regularised with a tangential penalty: every contact
  // point carries a tangential multiplier vector `lambda_t` whose elastic
  // predictor `k_t (g_t - gamma)` is radially return-mapped onto the Coulomb
  // cone `|lambda_t| <= mu * t`, `gamma` being the accumulated plastic slip.
  // The tangential penalty stiffness is part of the saddle-point tangent, so a
  // slipping point never leaves the system without tangential stiffness.
  const std::size_t n_dofs = dof_handler.n_dofs();
  const std::size_t n_pairs = pairs.size();
  const std::size_t n_kkt = n_dofs + n_pairs;

  std::vector<char> pair_free(n_pairs, 0);
  for (std::size_t pair = 0; pair < n_pairs; ++pair) {
    pair_free[pair] = pairs[pair].entries.empty() ? 0 : 1;
  }

  dealii::DynamicSparsityPattern kkt_dsp(n_kkt);
  for (unsigned int row = 0; row < n_dofs; ++row) {
    for (unsigned int entry = 0; entry < sparsity_pattern.row_length(row); ++entry) {
      kkt_dsp.add(row, sparsity_pattern.column_number(row, entry));
    }
  }
  for (std::size_t pair = 0; pair < n_pairs; ++pair) {
    for (const ContactEntry &entry : pairs[pair].entries) {
      kkt_dsp.add(n_dofs + pair, entry.dof);
      kkt_dsp.add(entry.dof, n_dofs + pair);
    }
    kkt_dsp.add(n_dofs + pair, n_dofs + pair);
    // Tangential tangent couples the dofs of a pair in every tangent
    // direction; slave and master dofs are not elastically connected.
    for (const TangentialEntry &i : pairs[pair].tangential_entries) {
      for (const TangentialEntry &j : pairs[pair].tangential_entries) {
        kkt_dsp.add(i.dof, j.dof);
      }
    }
  }
  dealii::SparsityPattern kkt_sparsity;
  kkt_sparsity.copy_from(kkt_dsp);
  dealii::SparseMatrix<double> kkt_matrix(kkt_sparsity);
  dealii::Vector<double> kkt_rhs(n_kkt);
  dealii::Vector<double> kkt_solution(n_kkt);

  std::vector<char> is_active(n_pairs, 0);
  std::vector<double> dual(n_pairs, 0.0);

  // Coulomb friction state per contact pair: the tangential multiplier in the
  // tangent basis, the accumulated plastic slip, its trial value of the
  // current iteration, the tangential gap and the stick/slip state. The slip
  // is committed at the end of every load step: friction is path dependent.
  std::vector<std::array<double, dim - 1>> friction_force(n_pairs);
  std::vector<std::array<double, dim - 1>> friction_slip(n_pairs);
  std::vector<std::array<double, dim - 1>> friction_slip_trial(n_pairs);
  std::vector<std::array<double, dim - 1>> tangential_gaps(n_pairs);
  std::vector<char> sticking(n_pairs, 1);

  // Nodal normal gaps, g = gap0 - sum(weight * u).
  const auto evaluate_gaps = [&](std::vector<double> &gaps) {
    gaps.resize(n_pairs);
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      double gap_operator = 0.0;
      for (const ContactEntry &entry : pairs[pair].entries) {
        gap_operator += entry.weight * solution(entry.dof);
      }
      gaps[pair] = pairs[pair].gap0 - gap_operator;
    }
  };

  // Nodal tangential gaps, g_t = sum(weight * u): relative tangential
  // displacement of the slave point against the master (or the rigid plane).
  const auto evaluate_tangential_gaps = [&]() {
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      tangential_gaps[pair] = {};
      for (const TangentialEntry &entry : pairs[pair].tangential_entries) {
        tangential_gaps[pair][entry.tangent] += entry.weight * solution(entry.dof);
      }
    }
  };

  // Radial return mapping of the friction force. Elastic predictor
  // `trial = k_t * (g_t - gamma)`; inside the Coulomb cone the point sticks
  // with `lambda = trial`, outside it slips with `lambda = mu * t * n` and the
  // plastic slip grows by the radial excess, `gamma += (|trial| - mu t) / k_t
  // * n`. Returns true once the multiplier, the slip and the stick/slip set
  // have converged.
  const auto update_friction = [&]() {
    evaluate_tangential_gaps();
    std::vector<char> new_sticking = sticking;
    double maximum_change = 0.0;
    double scale = 1.0;
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      if (pairs[pair].tangential_entries.empty()) {
        continue;
      }
      const double cap = friction * std::max(dual[pair], 0.0);
      scale = std::max(scale, cap);
      const std::array<double, dim - 1> previous = friction_force[pair];
      if (!is_active[pair] || !pair_free[pair]) {
        friction_force[pair] = {};
        friction_slip_trial[pair] = friction_slip[pair];
        new_sticking[pair] = 1;
      } else {
        std::array<double, dim - 1> trial{};
        double trial_norm = 0.0;
        for (unsigned int tangent = 0; tangent < dim - 1; ++tangent) {
          trial[tangent] =
              friction_penalty * (tangential_gaps[pair][tangent] - friction_slip[pair][tangent]);
          trial_norm += trial[tangent] * trial[tangent];
        }
        trial_norm = std::sqrt(trial_norm);
        if (trial_norm <= cap) {
          friction_force[pair] = trial; // stick
          friction_slip_trial[pair] = friction_slip[pair];
          new_sticking[pair] = 1;
        } else {
          // Slip: the force lies on the Coulomb cone, opposed to the slip.
          for (unsigned int tangent = 0; tangent < dim - 1; ++tangent) {
            friction_force[pair][tangent] = cap * trial[tangent] / trial_norm;
            friction_slip_trial[pair][tangent] =
                friction_slip[pair][tangent] +
                (trial_norm - cap) / friction_penalty * trial[tangent] / trial_norm;
          }
          new_sticking[pair] = 0;
        }
      }
      double change = 0.0;
      for (unsigned int tangent = 0; tangent < dim - 1; ++tangent) {
        change = std::max(change, std::abs(friction_force[pair][tangent] - previous[tangent]));
      }
      maximum_change = std::max(maximum_change, change);
    }
    const bool sets_unchanged = new_sticking == sticking;
    sticking = new_sticking;
    return sets_unchanged && maximum_change <= 1e-8 * scale;
  };

  // Smallest gap over the quadrature points of the contact faces (the contact
  // itself is enforced at the support points). Rigid-plane mode only: the
  // gap to the plane is a simple dot product.
  const auto minimum_plane_gap = [&]() {
    double minimum = std::numeric_limits<double>::infinity();
    std::vector<dealii::Tensor<1, dim>> face_displacements(n_face_q_points);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!is_contact_face(cell, face)) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        fe_face_values[displacements].get_function_values(solution, face_displacements);
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const double gap =
              (plane.origin - fe_face_values.quadrature_point(q)) * plane.normal -
              face_displacements[q] * plane.normal;
          minimum = std::min(minimum, gap);
        }
      }
    }
    return minimum;
  };

  // Traction along the outward normal, integrated on boundary faces and
  // scaled by the load-step factor.
  const auto assemble_traction = [&](const double scale) {
    external_force = 0.0;
    if (boundary.traction.empty()) {
      return;
    }
    dealii::Vector<double> traction_cell_rhs(dofs_per_cell);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary()) {
          continue;
        }
        const auto found = boundary.traction.find(cell->face(face)->boundary_id());
        if (found == boundary.traction.end()) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        traction_cell_rhs = 0.0;
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const dealii::Tensor<1, dim> traction =
              (scale * found->second) * fe_face_values.normal_vector(q);
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            traction_cell_rhs(i) +=
                (fe_face_values[displacements].value(i, q) * traction) * fe_face_values.JxW(q);
          }
        }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(traction_cell_rhs, local_dof_indices,
                                               external_force);
      }
    }
  };

  // One saddle-point Newton step for the current active and stick/slip sets.
  // The KKT system is solved for the increments (du, dt):
  //   [ K + k_t B_t^T B_t   B_n^T ] [du]   [ f - K u - B_n^T t - B_t^T lambda ]
  //   [ B_n                 0     ] [dt] = [ g0 - B_n u                        ]
  const auto solve_active_set = [&]() {
    kkt_matrix = 0.0;
    kkt_rhs = 0.0;
    for (unsigned int i = 0; i < n_dofs; ++i) {
      kkt_rhs(i) = external_force(i);
    }
    // f - K u
    dealii::Vector<double> stiffness_times_solution(n_dofs);
    stiffness_matrix.vmult(stiffness_times_solution, solution);
    kkt_rhs -= stiffness_times_solution;
    for (unsigned int row = 0; row < n_dofs; ++row) {
      for (unsigned int entry = 0; entry < sparsity_pattern.row_length(row); ++entry) {
        const unsigned int column = sparsity_pattern.column_number(row, entry);
        kkt_matrix.add(row, column, stiffness_matrix(row, column));
      }
    }
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      const std::size_t row = n_dofs + pair;
      if (!is_active[pair] || !pair_free[pair]) {
        // Inactive (or fully prescribed) point: the contact force is zero.
        kkt_matrix.set(row, row, 1.0);
        continue;
      }
      double gap_operator = 0.0;
      for (const ContactEntry &entry : pairs[pair].entries) {
        gap_operator += entry.weight * solution(entry.dof);
        kkt_rhs(entry.dof) -= dual[pair] * entry.weight;
      }
      kkt_rhs(row) = pairs[pair].gap0 - gap_operator;
      for (const ContactEntry &entry : pairs[pair].entries) {
        kkt_matrix.add(row, entry.dof, entry.weight);
        kkt_matrix.add(entry.dof, row, entry.weight);
      }
    }
    if (friction > 0.0) {
      // Tangential tangent of every contacting point and the current friction
      // force. Sticking points use the elastic penalty tangent; slipping
      // points use the consistent tangent of the radial return mapping,
      // `k_t (I - (1 - eps) n n^T)` with `n` the slip direction and `eps` a
      // small regularization of the slip direction, so the Newton step is
      // exact in the stick direction and stays well posed while slipping.
      for (std::size_t pair = 0; pair < n_pairs; ++pair) {
        if (!is_active[pair] || pairs[pair].tangential_entries.empty()) {
          continue;
        }
        std::array<double, dim - 1> direction{};
        double direction_norm = 0.0;
        for (unsigned int tangent = 0; tangent < dim - 1; ++tangent) {
          direction[tangent] = friction_force[pair][tangent];
          direction_norm += direction[tangent] * direction[tangent];
        }
        direction_norm = std::sqrt(direction_norm);
        if (direction_norm > 0.0) {
          for (unsigned int tangent = 0; tangent < dim - 1; ++tangent) {
            direction[tangent] /= direction_norm;
          }
        }
        for (const TangentialEntry &entry : pairs[pair].tangential_entries) {
          kkt_rhs(entry.dof) -= friction_force[pair][entry.tangent] * entry.weight;
        }
        for (const TangentialEntry &i : pairs[pair].tangential_entries) {
          for (const TangentialEntry &j : pairs[pair].tangential_entries) {
            double tangent_stiffness = 0.0;
            if (sticking[pair]) {
              tangent_stiffness = i.tangent == j.tangent ? friction_penalty : 0.0;
            } else {
              tangent_stiffness =
                  friction_penalty *
                  ((i.tangent == j.tangent ? 1.0 : 0.0) -
                   (1.0 - friction_regularization) * direction[i.tangent] * direction[j.tangent]);
            }
            if (tangent_stiffness != 0.0) {
              kkt_matrix.add(i.dof, j.dof, tangent_stiffness * i.weight * j.weight);
            }
          }
        }
      }
    }

    dealii::SparseDirectUMFPACK direct_solver;
    direct_solver.initialize(kkt_matrix);
    kkt_solution = kkt_rhs;
    direct_solver.solve(kkt_solution);

    for (unsigned int i = 0; i < n_dofs; ++i) {
      solution(i) += kkt_solution(i);
    }
    constraints.distribute(solution);
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      dual[pair] = is_active[pair] ? dual[pair] + kkt_solution(n_dofs + pair) : 0.0;
    }

    // Equilibrium residual of the updated state,
    // f - K u - B_n^T t - B_t^T lambda (the multiplier rows are satisfied by
    // construction).
    dealii::Vector<double> residual(external_force);
    stiffness_matrix.vmult(stiffness_times_solution, solution);
    residual -= stiffness_times_solution;
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      if (!is_active[pair]) {
        continue;
      }
      for (const ContactEntry &entry : pairs[pair].entries) {
        residual(entry.dof) -= dual[pair] * entry.weight;
      }
      for (const TangentialEntry &entry : pairs[pair].tangential_entries) {
        residual(entry.dof) -= friction_force[pair][entry.tangent] * entry.weight;
      }
    }
    force_imbalance_ = residual.linfty_norm();
  };

  // Initial active set: the closest points. Besides being a good warm start,
  // this keeps the first saddle-point system well posed while the bodies are
  // still separated.
  std::vector<double> gaps;
  evaluate_gaps(gaps);
  double minimum_initial_gap = std::numeric_limits<double>::infinity();
  for (std::size_t pair = 0; pair < n_pairs; ++pair) {
    if (pair_free[pair]) {
      minimum_initial_gap = std::min(minimum_initial_gap, gaps[pair]);
    }
  }
  for (std::size_t pair = 0; pair < n_pairs; ++pair) {
    is_active[pair] =
        pair_free[pair] && gaps[pair] <= minimum_initial_gap + contact_tolerance ? 1 : 0;
  }

  for (unsigned int step = 1; step <= load_steps; ++step) {
    assemble_traction(static_cast<double>(step) / load_steps);

    bool converged = false;
    for (unsigned int iteration = 0; iteration < max_iterations; ++iteration) {
      if (cancelled_.load()) {
        throw std::runtime_error("contact solve cancelled");
      }

      solve_active_set();
      ++contact_iterations_;
      evaluate_gaps(gaps);

      // Primal-dual criterion; gaps within the contact tolerance count as
      // zero so that points on the boundary do not flip on round-off.
      std::vector<char> new_active(n_pairs, 0);
      for (std::size_t pair = 0; pair < n_pairs; ++pair) {
        double gap = gaps[pair];
        if (std::abs(gap) <= contact_tolerance) {
          gap = 0.0;
        }
        new_active[pair] =
            pair_free[pair] && (dual[pair] - penalty * gap > 0.0) ? 1 : 0;
      }
      const bool friction_converged = friction > 0.0 ? update_friction() : true;
      // The Newton increment must also be small: with the sets stable it
      // vanishes at the solution.
      const double increment = kkt_solution.linfty_norm();
      const double increment_tolerance = 1e-9 * std::max(1.0, solution.linfty_norm());
      const bool increment_converged = increment <= increment_tolerance;
      if (new_active == is_active && friction_converged && increment_converged) {
        converged = true;
        break;
      }
      is_active = new_active;
    }
    if (!converged) {
      throw std::runtime_error("contact active set did not converge in load step " +
                               std::to_string(step) + "/" + std::to_string(load_steps) + " after " +
                               std::to_string(max_iterations) + " iterations");
    }
    // The plastic slip of this load step is committed: friction is path
    // dependent.
    friction_slip = friction_slip_trial;
  }

  // Final contact state: gap, reaction and peak pressure.
  evaluate_gaps(gaps);
  friction_coefficient_ = friction;
  friction_force_ = 0.0;
  maximum_slip_ = 0.0;
  sticking_pairs_ = 0;
  slipping_pairs_ = 0;
  if (friction > 0.0) {
    evaluate_tangential_gaps();
    dealii::Tensor<1, dim> friction_resultant;
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      if (!is_active[pair] || pairs[pair].tangential_entries.empty()) {
        continue;
      }
      for (unsigned int tangent = 0; tangent < dim - 1; ++tangent) {
        friction_resultant += friction_force[pair][tangent] * pairs[pair].tangents[tangent];
      }
      double slip = 0.0;
      for (unsigned int tangent = 0; tangent < dim - 1; ++tangent) {
        slip += friction_slip[pair][tangent] * friction_slip[pair][tangent];
      }
      maximum_slip_ = std::max(maximum_slip_, std::sqrt(slip));
      if (sticking[pair]) {
        ++sticking_pairs_;
      } else {
        ++slipping_pairs_;
      }
    }
    friction_force_ = friction_resultant.norm();
  }
  minimum_gap_ = std::numeric_limits<double>::infinity();
  if (two_body) {
    for (const double gap : gaps) {
      minimum_gap_ = std::min(minimum_gap_, gap);
    }
  } else {
    minimum_gap_ = minimum_plane_gap();
  }
  contact_force_ = 0.0;
  maximum_contact_pressure_ = 0.0;
  std::map<dealii::types::global_dof_index, double> nodal_pressure;
  std::map<unsigned int, dealii::Tensor<1, dim>> resultants;
  for (std::size_t pair = 0; pair < n_pairs; ++pair) {
    contact_force_ += dual[pair];
    if (pairs[pair].area > 0.0) {
      const double pressure = dual[pair] / pairs[pair].area;
      nodal_pressure.emplace(pairs[pair].slave_key, pressure);
      maximum_contact_pressure_ = std::max(maximum_contact_pressure_, pressure);
    }
    for (const ContactEntry &entry : pairs[pair].entries) {
      resultants[entry.material][entry.component] -= dual[pair] * entry.weight;
    }
    for (const TangentialEntry &entry : pairs[pair].tangential_entries) {
      resultants[entry.material][entry.component] -=
          friction_force[pair][entry.tangent] * entry.weight;
    }
  }
  for (const auto &[material, resultant] : resultants) {
    std::array<double, dim> values{};
    for (unsigned int component = 0; component < dim; ++component) {
      values[component] = resultant[component];
    }
    contact_resultants_.emplace(material, values);
  }

  // Contact pressure as a scalar field: the nodal pressure at the contact
  // support points (slave surface in two-body mode), zero elsewhere.
  std::unique_ptr<dealii::FiniteElement<dim>> scalar_fe;
  if (simplex) {
    scalar_fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
  } else {
    scalar_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
  }
  dealii::DoFHandler<dim> scalar_dof_handler(triangulation);
  scalar_dof_handler.distribute_dofs(*scalar_fe);
  dealii::Vector<double> pressure_field(scalar_dof_handler.n_dofs());
  {
    std::vector<typename dealii::DoFHandler<dim>::active_cell_iterator> scalar_cells;
    for (const auto &cell : scalar_dof_handler.active_cell_iterators()) {
      scalar_cells.push_back(cell);
    }
    std::vector<dealii::types::global_dof_index> scalar_indices(scalar_fe->n_dofs_per_cell());
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!is_contact_face(cell, face)) {
          continue;
        }
        cell->get_dof_indices(local_dof_indices);
        const auto scalar_cell = scalar_cells[cell->active_cell_index()];
        scalar_cell->get_dof_indices(scalar_indices);
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          const auto [component, base] = fe_system.system_to_component_index(i);
          if (component != 0) {
            continue;
          }
          const auto key = local_dof_indices[fe_system.component_to_system_index(0, base)];
          const auto found = nodal_pressure.find(key);
          if (found != nodal_pressure.end()) {
            pressure_field(scalar_indices[base]) = found->second;
          }
        }
      }
    }
  }

  // Output: displacement as a vector field, the von Mises stress and the
  // contact pressure.
  std::vector<std::string> displacement_names(dim, "displacement");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::component_is_part_of_vector);
  VonMisesPostprocessor<dim> von_mises(triangulation, *mapping, materials);
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution, displacement_names, displacement_interpretation);
  data_out.add_data_vector(dof_handler, solution, von_mises);
  data_out.add_data_vector(scalar_dof_handler, pressure_field, "contact_pressure");
  // Plain text VTU: the fields stay inspectable (and testable) without a
  // VTK/zlib toolchain.
  dealii::DataOutBase::VtkFlags flags;
  flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
  data_out.set_flags(flags);
  data_out.build_patches(*mapping, degree);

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

template class ContactMechanics<2>;
template class ContactMechanics<3>;

} // namespace fem
