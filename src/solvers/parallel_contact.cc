#include <fem/solvers/parallel_contact.h>

#include "contact_formulation.h"

#include <fem/io/mesh_reader.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/symmetric_tensor.h>
#include <deal.II/distributed/fully_distributed_tria.h>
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
#include <deal.II/grid/tria_description.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/la_parallel_vector.h>
#include <deal.II/lac/petsc_solver.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

namespace fem {

// The material/boundary-condition vocabulary and the contact bookkeeping are
// shared with the serial backend through contact_formulation.h.
using namespace contact_formulation;

namespace {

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

/// Concatenates @p local from every rank. Used for the contact nodes and for
/// the list of constrained dofs, whose entries are trivially copyable.
template <typename T>
std::vector<T> all_gather_pod(const std::vector<T> &local, const MPI_Comm comm) {
  static_assert(std::is_trivially_copyable_v<T>,
                "all_gather_pod requires a trivially copyable type");
  const int n_ranks = static_cast<int>(dealii::Utilities::MPI::n_mpi_processes(comm));
  const int local_elements = static_cast<int>(local.size());
  std::vector<int> element_counts(n_ranks, 0);
  MPI_Allgather(&local_elements, 1, MPI_INT, element_counts.data(), 1, MPI_INT, comm);

  std::vector<int> element_displacements(n_ranks, 0);
  for (int process = 1; process < n_ranks; ++process) {
    element_displacements[process] =
        element_displacements[process - 1] + element_counts[process - 1];
  }
  const int total_elements = element_displacements.back() + element_counts.back();
  if (total_elements == 0) {
    return {};
  }

  // MPI_Allgatherv counts are in units of the datatype: with MPI_BYTE they are
  // byte counts.
  const int element_size = static_cast<int>(sizeof(T));
  std::vector<int> byte_counts(n_ranks);
  std::vector<int> byte_displacements(n_ranks);
  for (int process = 0; process < n_ranks; ++process) {
    byte_counts[process] = element_counts[process] * element_size;
    byte_displacements[process] = element_displacements[process] * element_size;
  }
  std::vector<T> global(static_cast<std::size_t>(total_elements));
  T dummy{};
  const void *send_buffer = local.empty() ? static_cast<const void *>(&dummy) : local.data();
  MPI_Allgatherv(send_buffer, local_elements * element_size, MPI_BYTE, global.data(),
                 byte_counts.data(), byte_displacements.data(), MPI_BYTE, comm);
  return global;
}

} // namespace

template <int dim>
ParallelContact<dim>::ParallelContact(MPI_Comm communicator) : communicator_(communicator) {}

template <int dim> const BackendInfo &ParallelContact<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-parallel-contact";
    info.name = "deal.II MPI Contact Mechanics";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::static_structural};
    return info;
  }();
  return backend_info;
}

template <int dim> void ParallelContact<dim>::prepare(const Study &study) {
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

template <int dim> void ParallelContact<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ParallelContact::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  contact_iterations_ = 0;
  minimum_gap_ = 0.0;
  contact_force_ = 0.0;
  maximum_contact_pressure_ = 0.0;
  force_imbalance_ = 0.0;
  displacement_l2_norm_ = 0.0;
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

template <int dim> void ParallelContact<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ParallelContact<dim>::status() const { return status_; }

template <int dim> void ParallelContact<dim>::solve() {
  const MPI_Comm comm = communicator_;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  // All ranks work on the same study; broadcasting makes rank 0 authoritative
  // even when only the root process was given a complete study.
  const Study study = broadcast_study(study_, comm);

  // Read the MSH file once, on rank 0, partition it with METIS and hand every
  // rank only its share of the coarse grid. fullydistributed (not p4est) is
  // required because the fixtures are simplex meshes.
  dealii::parallel::fullydistributed::Triangulation<dim> triangulation(comm);
  const dealii::TriangulationDescription::Description<dim, dim> description =
      dealii::TriangulationDescription::Utilities::create_description_from_triangulation_in_groups<
          dim, dim>(
          [&study](dealii::Triangulation<dim> &serial) {
            MeshReader<dim> reader(serial);
            reader.read(study.mesh_path);
          },
          [](dealii::Triangulation<dim> &serial, const MPI_Comm group_comm,
             const unsigned int /*group_size*/) {
            dealii::GridTools::partition_triangulation(
                dealii::Utilities::MPI::n_mpi_processes(group_comm), serial);
          },
          comm, static_cast<int>(n_ranks));
  triangulation.create_triangulation(description);

  // fullydistributed::Triangulation stores owned *and* ghost cells, and its
  // iterator range covers both: every loop below must keep only owned cells
  // unless it is explicitly read-only (projection, output).
  const dealii::types::subdomain_id my_subdomain = triangulation.locally_owned_subdomain();

  // The element family is chosen from the mesh, but the mesh has to be
  // uniform: FESystem(FE_SimplexP) and FESystem(FE_Q) cannot be mixed.
  unsigned int local_simplex = 0;
  unsigned int local_hypercube = 0;
  unsigned int local_other = 0;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
    }
    const dealii::ReferenceCell reference_cell = cell->reference_cell();
    if (reference_cell.is_simplex()) {
      local_simplex = 1;
    } else if (reference_cell.is_hyper_cube()) {
      local_hypercube = 1;
    } else {
      local_other = 1;
    }
  }
  const unsigned int any_other = dealii::Utilities::MPI::max(local_other, comm);
  const unsigned int any_simplex = dealii::Utilities::MPI::max(local_simplex, comm);
  const unsigned int any_hypercube = dealii::Utilities::MPI::max(local_hypercube, comm);
  if (any_other != 0) {
    throw std::runtime_error("unsupported cell type in mesh '" + study.mesh_path +
                             "': only simplex and hypercube cells are supported");
  }
  if (any_simplex != 0 && any_hypercube != 0) {
    throw std::runtime_error("mixed simplex/hypercube mesh '" + study.mesh_path +
                             "' is not supported; use a mesh with a single cell shape");
  }
  if (any_simplex == 0 && any_hypercube == 0) {
    throw std::runtime_error("mesh '" + study.mesh_path + "' has no active cells");
  }
  const bool simplex = any_simplex != 0;

  // Every subdomain gets a material: material_<id> wins over domain. The ids
  // are collected across ranks because a subdomain may live on one rank only.
  std::vector<unsigned int> local_material_ids;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
    }
    local_material_ids.push_back(cell->material_id());
  }
  std::set<unsigned int> material_ids;
  for (const auto &ids : dealii::Utilities::MPI::all_gather(comm, local_material_ids)) {
    material_ids.insert(ids.begin(), ids.end());
  }
  const std::map<unsigned int, ElasticMaterial> materials = parse_materials(study, material_ids);

  unsigned int degree = 1;
  if (const auto found = study.solver_parameters.find("degree");
      found != study.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  unsigned int load_steps = 1;
  if (const auto found = study.solver_parameters.find("load_steps");
      found != study.solver_parameters.end()) {
    load_steps = parse_positive_integer(found->second, "solver parameter 'load_steps'");
  }
  unsigned int max_iterations = 50;
  if (const auto found = study.solver_parameters.find("max_iterations");
      found != study.solver_parameters.end()) {
    max_iterations = parse_positive_integer(found->second, "solver parameter 'max_iterations'");
  }
  double contact_tolerance = default_contact_tolerance;
  if (const auto found = study.solver_parameters.find("contact_tolerance");
      found != study.solver_parameters.end()) {
    contact_tolerance = parse_double(found->second, "solver parameter 'contact_tolerance'");
    if (!(contact_tolerance > 0.0)) {
      throw std::runtime_error("solver parameter 'contact_tolerance' must be positive, got " +
                               found->second);
    }
  }
  double penalty = default_penalty_factor;
  if (const auto found = study.solver_parameters.find("penalty");
      found != study.solver_parameters.end()) {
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
  // Coulomb friction is only implemented by the serial ContactMechanics
  // backend. Reject it here instead of silently solving frictionless.
  if (const auto found = study.solver_parameters.find("friction");
      found != study.solver_parameters.end() &&
      parse_double(found->second, "solver parameter 'friction'") != 0.0) {
    throw std::runtime_error(
        "solver parameter 'friction' is not supported by the MPI-parallel contact backend "
        "'dealii-parallel-contact'; use the serial ContactMechanics backend");
  }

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
  // deal.II 9.7: DoFHandler detects the distributed triangulation itself
  // (parallel::distributed::DoFHandler was removed).
  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe_system);

  const dealii::IndexSet locally_owned_dofs = dof_handler.locally_owned_dofs();
  const dealii::IndexSet locally_relevant_dofs =
      dealii::DoFTools::extract_locally_relevant_dofs(dof_handler);

  // MeshReader names boundaries "boundary_<id>"; reproduce that vocabulary
  // from the globally known boundary ids of the distributed mesh.
  std::vector<unsigned int> local_boundary_ids;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
    }
    for (const unsigned int face : cell->face_indices()) {
      if (cell->face(face)->at_boundary()) {
        local_boundary_ids.push_back(static_cast<unsigned int>(cell->face(face)->boundary_id()));
      }
    }
  }
  std::sort(local_boundary_ids.begin(), local_boundary_ids.end());
  local_boundary_ids.erase(std::unique(local_boundary_ids.begin(), local_boundary_ids.end()),
                           local_boundary_ids.end());

  std::set<unsigned int> boundary_ids;
  for (const auto &ids : dealii::Utilities::MPI::all_gather(comm, local_boundary_ids)) {
    boundary_ids.insert(ids.begin(), ids.end());
  }
  std::map<std::string, dealii::types::boundary_id> id_by_name;
  for (const unsigned int id : boundary_ids) {
    id_by_name["boundary_" + std::to_string(id)] = static_cast<dealii::types::boundary_id>(id);
  }

  const BoundaryConditions boundary = parse_boundary_conditions(study, id_by_name, dim);
  if (boundary.contact.empty()) {
    throw std::runtime_error(
        "contact mechanics requires at least one boundary with condition 'contact'");
  }

  dealii::AffineConstraints<double> constraints;
  constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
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

  // Constraint status of the support points of the contact surfaces has to be
  // decided identically on every rank, including for dofs this rank does not
  // store. Gather the (few) constrained dofs from all ranks.
  std::vector<dealii::types::global_dof_index> local_constrained;
  for (const auto index : locally_relevant_dofs) {
    if (constraints.is_constrained(index)) {
      local_constrained.push_back(index);
    }
  }
  std::set<dealii::types::global_dof_index> constrained_dofs;
  for (const auto &indices : all_gather_pod(local_constrained, comm)) {
    constrained_dofs.insert(indices);
  }
  const auto is_constrained = [&constrained_dofs](const dealii::types::global_dof_index dof) {
    return constrained_dofs.count(dof) != 0;
  };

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
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);

  const auto throw_if_cancelled = [&] {
    if (dealii::Utilities::MPI::max(cancelled_.load() ? 1u : 0u, comm) != 0) {
      throw std::runtime_error("contact solve cancelled");
    }
  };
  throw_if_cancelled();

  const auto is_contact_face = [&boundary](const auto &cell, const unsigned int face) {
    return cell->face(face)->at_boundary() &&
           boundary.contact.count(cell->face(face)->boundary_id()) != 0;
  };

  // Support points of the displacement space on all contact boundaries,
  // accumulated from locally owned cells only: every contact face is visited
  // exactly once across the ranks, and the per-node area/normal sums of the
  // ranks are merged below.
  std::map<dealii::types::global_dof_index, ContactNode<dim>> local_nodes;
  const std::vector<dealii::Point<dim>> support_points = fe_system.get_unit_support_points();
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
    }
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
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          // Only support points that actually lie on this face: shape
          // functions of the other cell dofs vanish on the face.
          const double shape = fe_face_values.shape_value(i, q);
          if (shape <= 1e-12) {
            continue;
          }
          const auto [component, base] = fe_system.system_to_component_index(i);
          const auto key = local_dof_indices[fe_system.component_to_system_index(0, base)];
          auto [entry, inserted] = local_nodes.try_emplace(key);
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
    }
  }

  // Merge the per-rank node contributions: a support point shared by several
  // ranks gets the summed area and normal sum and the same dofs/point.
  std::vector<ContactNode<dim>> local_node_vector;
  local_node_vector.reserve(local_nodes.size());
  for (const auto &[key, node] : local_nodes) {
    local_node_vector.push_back(node);
  }
  std::map<dealii::types::global_dof_index, ContactNode<dim>> all_nodes;
  for (const ContactNode<dim> &node : all_gather_pod(local_node_vector, comm)) {
    auto [entry, inserted] = all_nodes.try_emplace(node.key);
    ContactNode<dim> &merged = entry->second;
    if (inserted) {
      merged = node;
    } else {
      merged.area += node.area;
      merged.normal_sum += node.normal_sum;
      merged.material = std::min(merged.material, node.material);
      merged.boundary = std::min(merged.boundary, node.boundary);
    }
  }
  if (all_nodes.empty()) {
    throw std::runtime_error("contact boundary names have no boundary faces in mesh '" +
                             study.mesh_path + "'");
  }

  // Pairs of the contact constraints. In both modes a pair is one row
  //   gap = gap0 - sum(weight * u_dof)
  // and the multiplier of the row is the compressive nodal force. The node
  // list is identical on every rank, so the pair list is too.
  std::vector<ContactPair<dim>> pairs;
  ContactPlane<dim> plane;

  // Which body (subdomain) each contact boundary belongs to.
  std::map<dealii::types::boundary_id, std::set<unsigned int>> contact_boundary_materials;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!is_contact_face(cell, face)) {
        continue;
      }
      contact_boundary_materials[cell->face(face)->boundary_id()].insert(cell->material_id());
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

  if (!two_body) {
    // Rigid plane: the plane normal is the area-weighted average outward
    // normal of the contact boundary and the plane passes through its
    // outermost point in that direction. Summing the node normal sums equals
    // the serial face integral because the shape functions are a partition of
    // unity, and for straight-sided faces the extreme support point is a
    // vertex, so the plane matches the serial one.
    dealii::Tensor<1, dim> plane_normal_sum;
    for (const auto &[key, node] : all_nodes) {
      plane_normal_sum += node.normal_sum;
    }
    if (plane_normal_sum.norm() <= std::numeric_limits<double>::min()) {
      throw std::runtime_error(
          "cannot determine the rigid plane: the outward normals of the contact boundary cancel");
    }
    plane.normal = plane_normal_sum / plane_normal_sum.norm();
    double extreme_projection = -std::numeric_limits<double>::infinity();
    for (const auto &[key, node] : all_nodes) {
      const double projection = node.point * plane.normal;
      if (projection > extreme_projection) {
        extreme_projection = projection;
        plane.origin = node.point;
      }
    }
    slave_material_ = contact_materials.empty() ? 0 : *contact_materials.begin();

    for (const auto &[key, node] : all_nodes) {
      // Initial normal gap, (origin - point) . normal.
      const double gap0 = (plane.origin - node.point) * plane.normal;
      ContactPair<dim> pair;
      pair.gap0 = gap0;
      pair.area = node.area;
      pair.slave_key = key;
      for (unsigned int component = 0; component < dim; ++component) {
        const auto dof = node.dofs[component];
        if (is_constrained(dof)) {
          continue;
        }
        pair.entries.push_back({dof, component, plane.normal[component], node.material});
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
    if (const auto found = study.solver_parameters.find("slave_material");
        found != study.solver_parameters.end()) {
      slave_material = parse_positive_integer(found->second, "solver parameter 'slave_material'");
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
    const unsigned int master_material = slave_material == bodies[0] ? bodies[1] : bodies[0];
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
        throw std::runtime_error("no master contact face found for slave support point " +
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
      std::set<dealii::types::global_dof_index> pair_dofs;

      const auto add_entry = [&pair, &pair_dofs](const ContactEntry &entry) {
        if (!pair_dofs.insert(entry.dof).second) {
          throw std::runtime_error(
              "the two contact surfaces share support point dof " +
              std::to_string(static_cast<unsigned int>(entry.dof)) +
              "; the bodies must be disconnected subdomains (leave a gap between them)");
        }
        pair.entries.push_back(entry);
      };

      for (unsigned int component = 0; component < dim; ++component) {
        const auto dof = node.dofs[component];
        if (is_constrained(dof)) {
          continue;
        }
        add_entry({dof, component, normal[component], slave_material});
      }
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        const double shape = projection_values.shape_value(i, 0);
        if (std::abs(shape) <= 1e-14) {
          continue;
        }
        const auto dof = projection_dofs[i];
        if (is_constrained(dof)) {
          continue;
        }
        const auto [component, base] = fe_system.system_to_component_index(i);
        add_entry({dof, component, -shape * normal[component], master_material});
      }

      if (!pair.entries.empty()) {
        pairs.push_back(std::move(pair));
      }
    }
    if (pairs.empty()) {
      throw std::runtime_error("two-body contact found no free contact pair between the bodies");
    }
  }

  // Mixed primal-dual active set on the saddle-point system
  //   [ K  B^T ] [u]   [f ]
  //   [ B   0  ] [t] = [g0]
  // with B the nodal normal gap operator of the active points, and the active
  // set following the primal-dual criterion `t - penalty * gap > 0`.
  const std::size_t n_dofs = dof_handler.n_dofs();
  const std::size_t n_pairs = pairs.size();

  std::vector<char> pair_free(n_pairs, 0);
  for (std::size_t pair = 0; pair < n_pairs; ++pair) {
    pair_free[pair] = pairs[pair].entries.empty() ? 0 : 1;
  }

  // PETSc vectors and matrices only support a contiguous ownership range per
  // rank, so the KKT unknowns (dofs first, multipliers at n_dofs + p) are
  // split into contiguous blocks that are independent of the dof partition.
  // Every rank knows the identical global problem, so the split needs no
  // communication.
  const std::size_t kkt_begin = static_cast<std::size_t>(rank) * (n_dofs + n_pairs) / n_ranks;
  const std::size_t kkt_end = static_cast<std::size_t>(rank + 1) * (n_dofs + n_pairs) / n_ranks;
  dealii::IndexSet kkt_owned(n_dofs + n_pairs);
  kkt_owned.add_range(kkt_begin, kkt_end);

  // Multiplier p sits at KKT index n_dofs + p: it is owned by the rank whose
  // contiguous block contains that index.
  const std::size_t pair_begin = kkt_begin > n_dofs ? kkt_begin - n_dofs : 0;
  const std::size_t pair_end =
      std::min(n_pairs, kkt_end > n_dofs ? kkt_end - n_dofs : std::size_t{0});
  dealii::IndexSet pair_owned(n_pairs);
  pair_owned.add_range(pair_begin, pair_end);

  // Rows that must exist on this rank: its own KKT block, the dofs of its
  // cells (the elasticity block and the transposed gap operator are assembled
  // there) and every multiplier (the active-set update reads all duals).
  dealii::IndexSet kkt_relevant(n_dofs + n_pairs);
  kkt_relevant.add_indices(locally_relevant_dofs);
  kkt_relevant.add_range(n_dofs, n_dofs + n_pairs);
  kkt_relevant.add_range(kkt_begin, kkt_end);
  kkt_relevant.compress();

  dealii::DynamicSparsityPattern kkt_dsp(kkt_relevant);
  dealii::DoFTools::make_sparsity_pattern(dof_handler, kkt_dsp, constraints,
                                          /*keep_constrained_dofs=*/false);
  for (std::size_t pair = 0; pair < n_pairs; ++pair) {
    const std::size_t row = n_dofs + pair;
    for (const ContactEntry &entry : pairs[pair].entries) {
      // The multiplier row is stored by its owner...
      if (pair_owned.is_element(pair)) {
        kkt_dsp.add(row, entry.dof);
      }
      // ...and the transposed entry lands in a dof row, stored by that dof's
      // owner, which must have the column preallocated.
      if (locally_relevant_dofs.is_element(entry.dof)) {
        kkt_dsp.add(entry.dof, row);
      }
    }
    if (pair_owned.is_element(pair)) {
      kkt_dsp.add(row, row);
    }
  }
  dealii::SparsityTools::distribute_sparsity_pattern(kkt_dsp, kkt_owned, comm, kkt_relevant);

  dealii::PETScWrappers::MPI::SparseMatrix kkt_matrix;
  kkt_matrix.reinit(kkt_owned, kkt_owned, kkt_dsp, comm);
  dealii::PETScWrappers::MPI::Vector kkt_rhs(kkt_owned, comm);
  dealii::PETScWrappers::MPI::Vector kkt_solution(kkt_owned, comm);
  // Ghosted view of the KKT solution: the dof partition and the KKT partition
  // differ, so a rank reads dofs it does not own from the ghost entries.
  dealii::PETScWrappers::MPI::Vector kkt_solution_relevant(kkt_owned, kkt_relevant, comm);
  dealii::PETScWrappers::MPI::Vector external_force(locally_owned_dofs, comm);
  dealii::PETScWrappers::MPI::Vector solution(locally_owned_dofs, comm);

  std::vector<char> is_active(n_pairs, 0);
  std::vector<double> dual(n_pairs, 0.0);

  // Nodal normal gaps, g = gap0 - sum(weight * u): each rank sums the entries
  // of the dofs it owns, and the sum is reduced over all ranks.
  std::vector<double> gaps(n_pairs, 0.0);
  const auto evaluate_gaps = [&]() {
    std::fill(gaps.begin(), gaps.end(), 0.0);
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      for (const ContactEntry &entry : pairs[pair].entries) {
        if (locally_owned_dofs.is_element(entry.dof)) {
          gaps[pair] += entry.weight * kkt_solution_relevant[entry.dof];
        }
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, gaps.data(), static_cast<int>(n_pairs), MPI_DOUBLE, MPI_SUM, comm);
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      gaps[pair] = pairs[pair].gap0 - gaps[pair];
    }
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
      if (cell->subdomain_id() != my_subdomain) {
        continue;
      }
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
    external_force.compress(dealii::VectorOperation::add);
  };

  // One saddle-point solve for the current active set. The elasticity block is
  // reassembled every iteration (the serial backend assembles it once and
  // copies it); this is the prototype-scale choice that keeps the parallel
  // matrix handling simple.
  const auto solve_active_set = [&]() {
    throw_if_cancelled();
    kkt_matrix = 0.0;
    kkt_rhs = 0.0;

    // Elastic stiffness, step-8 style: eps(v) : C : eps(u) with
    // C : eps = lambda * trace(eps) * I + 2 * mu * eps, with the material of
    // each subdomain.
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cell->subdomain_id() != my_subdomain) {
        continue;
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
      constraints.distribute_local_to_global(cell_matrix, local_dof_indices, kkt_matrix);
    }

    // Right-hand side: external forces on the dofs, then the initial gaps of
    // the active multipliers.
    for (const auto index : locally_owned_dofs) {
      kkt_rhs[index] = external_force[index];
    }
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      if (!pair_owned.is_element(pair)) {
        continue;
      }
      const std::size_t row = n_dofs + pair;
      if (!is_active[pair] || !pair_free[pair]) {
        // Inactive (or fully prescribed) point: the contact force is zero.
        kkt_matrix.add(row, row, 1.0);
        continue;
      }
      kkt_rhs[row] = pairs[pair].gap0;
      for (const ContactEntry &entry : pairs[pair].entries) {
        kkt_matrix.add(row, entry.dof, entry.weight);
        kkt_matrix.add(entry.dof, row, entry.weight);
      }
    }
    kkt_matrix.compress(dealii::VectorOperation::add);
    kkt_rhs.compress(dealii::VectorOperation::insert);

    // MUMPS LU: the KKT matrix is symmetric but indefinite, so a pivoting
    // direct factorization is used instead of AMG/CG, as in the parallel
    // plasticity backend.
    dealii::SolverControl solver_control(1, 0.0);
    dealii::PETScWrappers::SparseDirectMUMPS direct_solver(solver_control);
    direct_solver.set_symmetric_mode(false);
    kkt_solution = 0.0;
    direct_solver.solve(kkt_matrix, kkt_solution, kkt_rhs);
    kkt_solution_relevant = kkt_solution;
    kkt_solution_relevant.update_ghost_values();

    // Displacement part of the KKT solution. The constrained dofs are
    // enforced by the identity rows of the KKT system, so the only values
    // that could still carry round-off are zeroed on the locally owned
    // entries. AffineConstraints::distribute is deliberately not used here:
    // it writes to non-owned dofs, and a vector assembly that only some ranks
    // enter can deadlock against the collective destroy of the MUMPS
    // factorization (the ranks without stashed values race ahead).
    solution = 0.0;
    for (const auto index : locally_owned_dofs) {
      solution[index] = kkt_solution_relevant[index];
    }
    for (const dealii::types::global_dof_index index : constrained_dofs) {
      if (locally_owned_dofs.is_element(index)) {
        solution[index] = 0.0;
      }
    }
    // VecSetValues marks the vector unassembled; later operations (norms,
    // copies) require the assembly even when every write was local.
    solution.compress(dealii::VectorOperation::insert);

    // Multiplier part: one owner per pair, summed over the ranks so every
    // rank knows all duals.
    std::fill(dual.begin(), dual.end(), 0.0);
    for (std::size_t pair = 0; pair < n_pairs; ++pair) {
      if (pair_owned.is_element(pair) && is_active[pair] && pair_free[pair]) {
        dual[pair] = kkt_solution[n_dofs + pair];
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, dual.data(), static_cast<int>(n_pairs), MPI_DOUBLE, MPI_SUM, comm);

    // Equilibrium residual of the solved saddle-point system.
    dealii::PETScWrappers::MPI::Vector residual(kkt_owned, comm);
    kkt_matrix.vmult(residual, kkt_solution);
    residual -= kkt_rhs;
    force_imbalance_ = residual.linfty_norm();
  };

  // Initial active set: the closest points. Besides being a good warm start,
  // this keeps the first saddle-point system well posed while the bodies are
  // still separated. The ghosted view starts from the zero solution.
  kkt_solution_relevant = kkt_solution;
  kkt_solution_relevant.update_ghost_values();
  evaluate_gaps();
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
      throw_if_cancelled();

      solve_active_set();
      ++contact_iterations_;
      evaluate_gaps();

      // Primal-dual criterion; gaps within the contact tolerance count as
      // zero so that points on the boundary do not flip on round-off. Gaps
      // and duals are identical on every rank, so the new active set is too.
      std::vector<char> new_active(n_pairs, 0);
      for (std::size_t pair = 0; pair < n_pairs; ++pair) {
        double gap = gaps[pair];
        if (std::abs(gap) <= contact_tolerance) {
          gap = 0.0;
        }
        new_active[pair] = pair_free[pair] && (dual[pair] - penalty * gap > 0.0) ? 1 : 0;
      }
      if (new_active == is_active) {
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
  }

  // Final contact state: gap, reaction and peak pressure. All quantities are
  // already global (the pair list and the duals are identical on every rank).
  evaluate_gaps();
  // Ghosted copy of the displacement: needed to evaluate face values (a face
  // dof may be owned by a neighbouring rank) and for the parallel output.
  dealii::PETScWrappers::MPI::Vector solution_relevant(locally_owned_dofs, locally_relevant_dofs,
                                                       comm);
  solution_relevant = solution;
  minimum_gap_ = std::numeric_limits<double>::infinity();
  if (two_body) {
    for (const double gap : gaps) {
      minimum_gap_ = std::min(minimum_gap_, gap);
    }
  } else {
    // Smallest gap over the quadrature points of the contact faces (the
    // contact itself is enforced at the support points); the gap to the plane
    // is a simple dot product.
    std::vector<dealii::Tensor<1, dim>> face_displacements(n_face_q_points);
    double local_minimum = std::numeric_limits<double>::infinity();
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!is_contact_face(cell, face)) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        fe_face_values[displacements].get_function_values(solution_relevant, face_displacements);
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const double gap = (plane.origin - fe_face_values.quadrature_point(q)) * plane.normal -
                             face_displacements[q] * plane.normal;
          local_minimum = std::min(local_minimum, gap);
        }
      }
    }
    minimum_gap_ = dealii::Utilities::MPI::min(local_minimum, comm);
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
  }
  for (const auto &[material, resultant] : resultants) {
    std::array<double, dim> values{};
    for (unsigned int component = 0; component < dim; ++component) {
      values[component] = resultant[component];
    }
    contact_resultants_.emplace(material, values);
  }
  displacement_l2_norm_ = solution.l2_norm();

  // Output: displacement, von Mises stress and contact pressure, one VTU
  // piece per rank and a PVTU master record on rank 0.
  // Contact pressure as a scalar field: the nodal pressure at the contact
  // support points (slave surface in two-body mode), zero elsewhere. The
  // pressure map is global, so every rank can fill every contact face,
  // including ghost ones, and the ghosted vector is merged with a max.
  std::unique_ptr<dealii::FiniteElement<dim>> scalar_fe;
  if (simplex) {
    scalar_fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
  } else {
    scalar_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
  }
  dealii::DoFHandler<dim> scalar_dof_handler(triangulation);
  scalar_dof_handler.distribute_dofs(*scalar_fe);
  const dealii::IndexSet scalar_owned = scalar_dof_handler.locally_owned_dofs();
  const dealii::IndexSet scalar_relevant =
      dealii::DoFTools::extract_locally_relevant_dofs(scalar_dof_handler);
  dealii::LinearAlgebra::distributed::Vector<double> pressure_field(scalar_owned, scalar_relevant,
                                                                    comm);
  pressure_field = 0.0;
  {
    std::map<dealii::CellId, typename dealii::DoFHandler<dim>::active_cell_iterator> scalar_cells;
    for (const auto &cell : scalar_dof_handler.active_cell_iterators()) {
      scalar_cells.emplace(cell->id(), cell);
    }
    std::vector<dealii::types::global_dof_index> scalar_indices(scalar_fe->n_dofs_per_cell());
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!is_contact_face(cell, face)) {
          continue;
        }
        cell->get_dof_indices(local_dof_indices);
        const auto scalar_cell = scalar_cells.at(cell->id());
        scalar_cell->get_dof_indices(scalar_indices);
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          const auto [component, base] = fe_system.system_to_component_index(i);
          if (component != 0) {
            continue;
          }
          const auto key = local_dof_indices[fe_system.component_to_system_index(0, base)];
          const auto found = nodal_pressure.find(key);
          if (found != nodal_pressure.end()) {
            pressure_field[scalar_indices[base]] = found->second;
          }
        }
      }
    }
  }
  pressure_field.compress(dealii::VectorOperation::max);
  pressure_field.update_ghost_values();

  std::vector<std::string> displacement_names(dim, "displacement");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::component_is_part_of_vector);
  VonMisesPostprocessor<dim> von_mises(triangulation, *mapping, materials);
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution_relevant, displacement_names,
                           displacement_interpretation);
  data_out.add_data_vector(dof_handler, solution_relevant, von_mises);
  data_out.add_data_vector(scalar_dof_handler, pressure_field, "contact_pressure");
  // Plain text keeps the per-rank pieces readable and diffable, like the
  // serial backend's VTU.
  dealii::DataOutBase::VtkFlags flags;
  flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
  data_out.set_flags(flags);
  data_out.build_patches(*mapping, degree);

  const std::filesystem::path pvtu_path(output_file);
  const std::filesystem::path directory = pvtu_path.parent_path();
  if (!directory.empty()) {
    std::filesystem::create_directories(directory);
  }
  const std::string stem = pvtu_path.stem().string();

  std::vector<std::string> piece_names;
  for (unsigned int process = 0; process < n_ranks; ++process) {
    piece_names.push_back(stem + "_rank" + std::to_string(process) + ".vtu");
  }
  {
    const std::filesystem::path piece_path = directory / piece_names[rank];
    std::ofstream piece(piece_path);
    if (!piece) {
      throw std::runtime_error("cannot open output file '" + piece_path.string() + "'");
    }
    data_out.write_vtu(piece);
    if (!piece) {
      throw std::runtime_error("failed to write output file '" + piece_path.string() + "'");
    }
  }
  if (rank == 0) {
    std::ofstream master(pvtu_path);
    if (!master) {
      throw std::runtime_error("cannot open output file '" + pvtu_path.string() + "'");
    }
    data_out.write_pvtu_record(master, piece_names);
    if (!master) {
      throw std::runtime_error("failed to write output file '" + pvtu_path.string() + "'");
    }
  }
  output_path_ = pvtu_path.string();
}

template class ParallelContact<2>;
template class ParallelContact<3>;

} // namespace fem
