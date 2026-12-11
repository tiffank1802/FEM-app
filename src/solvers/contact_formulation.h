#pragma once

// Shared pieces of the frictionless contact formulation.
//
// Included by the serial ContactMechanics backend (src/solvers/contact.cc)
// and by the MPI-parallel ParallelContact backend
// (src/solvers/parallel_contact.cc) so both solve exactly the same problem:
// the same material/boundary-condition vocabulary, the same contact node and
// pair bookkeeping, and the same closest-point projection.
//
// This is an internal header of the solver library, not an installed API.

#include <fem/backends/solver_backend.h>

#include <deal.II/base/point.h>
#include <deal.II/base/symmetric_tensor.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/mapping.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/numerics/data_postprocessor.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace fem {
namespace contact_formulation {

constexpr double default_youngs_modulus = 210000.0; // MPa
constexpr double default_poisson_ratio = 0.3;
constexpr double default_penalty_factor = 10.0;    // times E
constexpr double default_contact_tolerance = 1e-6; // mm
constexpr double default_friction = 0.0;           // Coulomb coefficient mu
constexpr const char *domain_material = "domain";
constexpr std::string_view material_prefix = "material_";
constexpr std::string_view traction_prefix = "traction=";
constexpr std::string_view fixed_prefix = "fixed";
constexpr std::string_view contact_spec = "contact";

inline std::string trim(std::string text) {
  const auto not_space = [](const unsigned char character) { return std::isspace(character) == 0; };
  text.erase(text.begin(), std::find_if(text.begin(), text.end(), not_space));
  text.erase(std::find_if(text.rbegin(), text.rend(), not_space).base(), text.end());
  return text;
}

inline double parse_double(const std::string &text, const std::string &what) {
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

inline unsigned int parse_positive_integer(const std::string &text, const std::string &what) {
  const double value = parse_double(text, what);
  if (value < 1.0 || value != std::floor(value) || value > 1.0e6) {
    throw std::runtime_error(what + " '" + text + "' must be a positive integer");
  }
  return static_cast<unsigned int>(value);
}

/// Isotropic linear-elastic material in MPa.
struct ElasticMaterial {
  double youngs_modulus = default_youngs_modulus;
  double poisson_ratio = default_poisson_ratio;

  double lambda() const {
    return youngs_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
  }

  double mu() const { return youngs_modulus / (2.0 * (1.0 + poisson_ratio)); }
};

inline ElasticMaterial parse_material_entry(const std::string &name, const std::string &text) {
  ElasticMaterial material;
  std::istringstream stream(text);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::runtime_error("material '" + name + "' entry '" + item +
                               "' is not of the form key=value");
    }
    const std::string key = trim(item.substr(0, equals));
    const std::string value = trim(item.substr(equals + 1));
    if (key == "E") {
      material.youngs_modulus = parse_double(value, "material '" + name + "' E");
    } else if (key == "nu") {
      material.poisson_ratio = parse_double(value, "material '" + name + "' nu");
    } else {
      throw std::runtime_error("material '" + name + "' has unknown property '" + key +
                               "' (supported: E, nu)");
    }
  }

  if (!(material.youngs_modulus > 0.0)) {
    throw std::runtime_error("material '" + name + "' needs a positive Young's modulus E, got " +
                             std::to_string(material.youngs_modulus));
  }
  if (!(material.poisson_ratio > -1.0 && material.poisson_ratio < 0.5)) {
    throw std::runtime_error("material '" + name + "' needs a Poisson ratio in (-1, 0.5), got " +
                             std::to_string(material.poisson_ratio));
  }
  return material;
}

/// Material of every subdomain id of the mesh.
///
/// `materials["material_<id>"]` selects the material of subdomain @p id;
/// `materials["domain"]` is the fallback for subdomains without a specific
/// entry. This keeps the single-body vocabulary (`domain`) working while two
/// bodies can use different materials.
inline std::map<unsigned int, ElasticMaterial>
parse_materials(const Study &study, const std::set<unsigned int> &material_ids) {
  std::map<unsigned int, ElasticMaterial> materials;
  for (const unsigned int id : material_ids) {
    const std::string per_material = std::string(material_prefix) + std::to_string(id);
    auto found = study.materials.find(per_material);
    if (found == study.materials.end()) {
      found = study.materials.find(domain_material);
    }
    if (found == study.materials.end()) {
      std::string available;
      for (const auto &[name, value] : study.materials) {
        if (!available.empty()) {
          available += ", ";
        }
        available += name;
      }
      throw std::runtime_error("contact mechanics requires a material named '" + per_material +
                               "' or '" + std::string(domain_material) + "' for subdomain " +
                               std::to_string(id) +
                               " (available: " + (available.empty() ? "none" : available) + ")");
    }
    materials.emplace(id, parse_material_entry(found->first, found->second));
  }
  return materials;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Zero displacement on these boundaries, restricted to the listed
  /// components; an empty component list fixes all of them.
  std::map<dealii::types::boundary_id, std::set<unsigned int>> fixed;
  /// Uniform traction in MPa along the outward normal on these boundaries.
  std::map<dealii::types::boundary_id, double> traction;
  /// Frictionless contact on these boundaries: with a rigid plane when they
  /// all belong to one body, between the two bodies otherwise.
  std::set<dealii::types::boundary_id> contact;
};

/// Parses `fixed`, `fixed-<component>`, `traction=<value>` and `contact`
/// specifications.
///
/// @p id_by_name maps the boundary names of the mesh to boundary ids and
/// @p dim is the mesh dimension; it validates component names so that
/// `fixed-z` is rejected on a 2d mesh.
inline BoundaryConditions
parse_boundary_conditions(const Study &study,
                          const std::map<std::string, dealii::types::boundary_id> &id_by_name,
                          const unsigned int dim) {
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
    const std::string spec = trim(value);
    const bool has_fixed = conditions.fixed.count(id) != 0;
    const bool has_traction = conditions.traction.count(id) != 0;
    const bool has_contact = conditions.contact.count(id) != 0;

    if (spec == "fixed") {
      if (has_traction || has_contact) {
        throw std::runtime_error("boundary '" + name + "' has conflicting boundary conditions");
      }
      conditions.fixed[id]; // empty component set: fix every component
    } else if (spec.starts_with(fixed_prefix)) {
      // fixed-x / fixed-y / fixed-z: zero displacement in one component, the
      // usual symmetry condition on a plane normal to that component.
      if (spec.size() != fixed_prefix.size() + 2 || spec[fixed_prefix.size()] != '-') {
        throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + value +
                                 "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z', "
                                 "'traction=<value>' or 'contact')");
      }
      const char component_name = spec.back();
      if (component_name < 'x' || component_name > 'z') {
        throw std::runtime_error("boundary '" + name + "' has unknown component '" +
                                 std::string(1, component_name) + "' (expected x, y or z)");
      }
      const unsigned int component = static_cast<unsigned int>(component_name - 'x');
      if (component >= dim) {
        throw std::runtime_error("boundary '" + name + "' fixes component '" +
                                 std::string(1, component_name) + "' but the mesh is " +
                                 std::to_string(dim) + "d");
      }
      if (has_traction || has_contact) {
        throw std::runtime_error("boundary '" + name + "' has conflicting boundary conditions");
      }
      conditions.fixed[id].insert(component);
    } else if (spec.starts_with(traction_prefix)) {
      if (has_fixed || has_contact) {
        throw std::runtime_error("boundary '" + name + "' has conflicting boundary conditions");
      }
      const double magnitude = parse_double(trim(spec.substr(traction_prefix.size())),
                                            "boundary '" + name + "' traction");
      if (magnitude == 0.0) {
        throw std::runtime_error("boundary '" + name + "' traction must be non-zero");
      }
      conditions.traction[id] = magnitude;
    } else if (spec == contact_spec) {
      if (has_fixed || has_traction) {
        throw std::runtime_error("boundary '" + name + "' has conflicting boundary conditions");
      }
      conditions.contact.insert(id);
    } else {
      throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + value +
                               "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z', "
                               "'traction=<value>' or 'contact')");
    }
  }
  return conditions;
}

/// Point-wise von Mises stress of the displacement solution.
///
/// In 2d the model is plane strain, so the out-of-plane stress component
/// `sigma_zz = lambda * (eps_xx + eps_yy)` is included in the equivalent stress.
/// The material is looked up at every evaluation point so that a mesh with
/// several subdomains (e.g. two bodies) gets the right moduli per body.
template <int dim> class VonMisesPostprocessor : public dealii::DataPostprocessorScalar<dim> {
public:
  VonMisesPostprocessor(const dealii::Triangulation<dim> &mesh, const dealii::Mapping<dim> &mapping,
                        const std::map<unsigned int, ElasticMaterial> &materials)
      : dealii::DataPostprocessorScalar<dim>("von_mises", dealii::update_gradients |
                                                              dealii::update_quadrature_points),
        mesh_(mesh), mapping_(mapping), materials_(materials) {}

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &input_data,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    ElasticMaterial fallback;
    if (!materials_.empty()) {
      fallback = materials_.begin()->second;
    }
    for (unsigned int q = 0; q < input_data.solution_gradients.size(); ++q) {
      ElasticMaterial material = fallback;
      try {
        const auto cell_and_point = dealii::GridTools::find_active_cell_around_point(
            mapping_, mesh_, input_data.evaluation_points[q]);
        const auto found = materials_.find(cell_and_point.first->material_id());
        if (found != materials_.end()) {
          material = found->second;
        }
      } catch (const dealii::ExceptionBase &) {
        // A point on a boundary may not be located robustly; keep the
        // fallback material, the stress is discontinuous there anyway.
      }
      const double lambda = material.lambda();
      const double mu = material.mu();

      dealii::Tensor<2, dim> displacement_gradient;
      for (unsigned int component = 0; component < dim; ++component) {
        for (unsigned int d = 0; d < dim; ++d) {
          displacement_gradient[component][d] = input_data.solution_gradients[q][component][d];
        }
      }

      const dealii::SymmetricTensor<2, dim> strain = dealii::symmetrize(displacement_gradient);
      const dealii::SymmetricTensor<2, dim> stress =
          lambda * dealii::trace(strain) * dealii::unit_symmetric_tensor<dim>() + 2.0 * mu * strain;

      // Embed the stress in 3d so that the equivalent stress is the usual one
      // also for the plane-strain 2d model.
      dealii::SymmetricTensor<2, 3> stress_3d;
      for (unsigned int i = 0; i < dim; ++i) {
        for (unsigned int j = 0; j < dim; ++j) {
          stress_3d[i][j] = stress[i][j];
        }
      }
      if constexpr (dim == 2) {
        stress_3d[2][2] = lambda * dealii::trace(strain);
      }

      const dealii::SymmetricTensor<2, 3> deviator =
          stress_3d - (dealii::trace(stress_3d) / 3.0) * dealii::unit_symmetric_tensor<3>();
      computed_quantities[q][0] = std::sqrt(1.5 * (deviator * deviator));
    }
  }

private:
  const dealii::Triangulation<dim> &mesh_;
  const dealii::Mapping<dim> &mapping_;
  const std::map<unsigned int, ElasticMaterial> &materials_;
};

/// Rigid plane the contact boundary presses against.
template <int dim> struct ContactPlane {
  /// A point of the plane.
  dealii::Point<dim> origin;
  /// Unit outward normal of the contact boundary: from the body into the
  /// rigid plane. The body lies on the negative side,
  /// `(x - origin) . normal <= 0`.
  dealii::Tensor<1, dim> normal;
};

/// One support point of the displacement space on a contact surface.
template <int dim> struct ContactNode {
  /// Global dof of component 0 at this support point (the map key).
  dealii::types::global_dof_index key = 0;
  dealii::Point<dim> point;
  /// Global dofs of the node, one per displacement component.
  std::array<dealii::types::global_dof_index, dim> dofs{};
  /// Lumped boundary area, `integral of N_j` over the contact faces.
  double area = 0.0;
  /// Area-weighted sum of the outward face normals around the node.
  dealii::Tensor<1, dim> normal_sum;
  /// Subdomain (material id) of the contact face.
  unsigned int material = 0;
  /// Boundary id of the contact face.
  dealii::types::boundary_id boundary = 0;
};

/// One dof participating in a contact constraint.
struct ContactEntry {
  dealii::types::global_dof_index dof = 0;
  unsigned int component = 0;
  /// Weight in the linearised gap `gap = gap0 - sum(weight * u_dof)`.
  double weight = 0.0;
  /// Subdomain the dof belongs to, for the contact resultants.
  unsigned int material = 0;
};

/// One dof participating in a tangential (friction) constraint.
struct TangentialEntry {
  dealii::types::global_dof_index dof = 0;
  unsigned int component = 0;
  /// Index of the tangent direction this entry belongs to.
  unsigned int tangent = 0;
  /// Weight in the tangential gap `g_t = sum(weight * u_dof)`.
  double weight = 0.0;
  /// Subdomain the dof belongs to, for the friction resultants.
  unsigned int material = 0;
};

/// A node-to-surface contact constraint: one slave support point against the
/// closest point of the master surface.
template <int dim> struct ContactPair {
  /// Initial normal gap at the slave point (mm, positive when separated).
  double gap0 = 0.0;
  /// Lumped area of the slave point (mm in 2d, mm^2 in 3d).
  double area = 0.0;
  /// Component-0 dof of the slave point (contact pressure output).
  dealii::types::global_dof_index slave_key = 0;
  /// Gap operator row: entries on the slave dof and on the master support
  /// points at the projection.
  std::vector<ContactEntry> entries;
  /// Orthonormal tangent basis of the contact normal: `dim - 1` vectors.
  std::array<dealii::Tensor<1, dim>, dim - 1> tangents{};
  /// Tangential gap operator rows, one block of entries per tangent direction.
  std::vector<TangentialEntry> tangential_entries;
};

/// Orthonormal tangent basis of a unit normal: `dim - 1` vectors spanning the
/// plane perpendicular to @p normal.
template <int dim>
std::array<dealii::Tensor<1, dim>, dim - 1> tangent_basis(const dealii::Tensor<1, dim> &normal) {
  std::array<dealii::Tensor<1, dim>, dim - 1> basis;
  if constexpr (dim == 2) {
    basis[0][0] = -normal[1];
    basis[0][1] = normal[0];
  } else {
    static_assert(dim == 3, "tangent_basis is defined for 2d and 3d");
    // Gram-Schmidt against the coordinate axis least aligned with the normal,
    // so the reference vector is never close to parallel.
    unsigned int axis = 0;
    for (unsigned int d = 1; d < dim; ++d) {
      if (std::abs(normal[d]) < std::abs(normal[axis])) {
        axis = d;
      }
    }
    dealii::Tensor<1, dim> reference;
    reference[axis] = 1.0;
    basis[0] = reference - (reference * normal) * normal;
    basis[0] /= basis[0].norm();
    basis[1] = dealii::cross_product_3d(normal, basis[0]);
  }
  return basis;
}

/// Closest point on triangle (a, b, c) to p, as barycentric coordinates.
inline std::array<double, 3> closest_barycentric_on_triangle(const dealii::Point<3> &p,
                                                             const dealii::Point<3> &a,
                                                             const dealii::Point<3> &b,
                                                             const dealii::Point<3> &c) {
  const dealii::Tensor<1, 3> ab = b - a;
  const dealii::Tensor<1, 3> ac = c - a;
  const dealii::Tensor<1, 3> ap = p - a;
  const double d1 = ab * ap;
  const double d2 = ac * ap;
  if (d1 <= 0.0 && d2 <= 0.0) {
    return {{1.0, 0.0, 0.0}};
  }
  const dealii::Tensor<1, 3> bp = p - b;
  const double d3 = ab * bp;
  const double d4 = ac * bp;
  if (d3 >= 0.0 && d4 <= d3) {
    return {{0.0, 1.0, 0.0}};
  }
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
    const double v = d1 / (d1 - d3);
    return {{1.0 - v, v, 0.0}};
  }
  const dealii::Tensor<1, 3> cp = p - c;
  const double d5 = ab * cp;
  const double d6 = ac * cp;
  if (d6 >= 0.0 && d5 <= d6) {
    return {{0.0, 0.0, 1.0}};
  }
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
    const double w = d2 / (d2 - d6);
    return {{1.0 - w, 0.0, w}};
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
    const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
    return {{0.0, 1.0 - w, w}};
  }
  const double denominator = 1.0 / (va + vb + vc);
  const double v = vb * denominator;
  const double w = vc * denominator;
  return {{1.0 - v - w, v, w}};
}

/// Closest point of a straight-sided face to @p point.
///
/// The face geometry is linear (the mappings used here are degree 1), so the
/// projection is exact on the polygon: a segment in 2d, one or two triangles
/// in 3d. Returns the face reference coordinate, the closest point and the
/// squared distance.
template <int dim>
void closest_point_on_face(const dealii::Point<dim> &point,
                           const std::array<dealii::Point<dim>, 4> &vertices,
                           const std::array<dealii::Point<dim - 1>, 4> &reference_vertices,
                           const unsigned int n_vertices, dealii::Point<dim - 1> &reference,
                           dealii::Point<dim> &closest, double &distance_square) {
  if constexpr (dim == 2) {
    (void)n_vertices; // a 2d face is always a segment
    (void)reference_vertices;
    const dealii::Tensor<1, 2> edge = vertices[1] - vertices[0];
    const double length_square = edge * edge;
    double parameter = 0.0;
    if (length_square > 0.0) {
      parameter = std::clamp((point - vertices[0]) * edge / length_square, 0.0, 1.0);
    }
    closest = vertices[0] + parameter * edge;
    reference = dealii::Point<1>(parameter);
    distance_square = (point - closest).norm_square();
  } else {
    // Triangle 0-1-2 (half of the quad).
    std::array<double, 3> best =
        closest_barycentric_on_triangle(point, vertices[0], vertices[1], vertices[2]);
    dealii::Point<2> best_reference = best[0] * reference_vertices[0] +
                                      best[1] * reference_vertices[1] +
                                      best[2] * reference_vertices[2];
    double best_distance =
        (point - (best[0] * vertices[0] + best[1] * vertices[1] + best[2] * vertices[2]))
            .norm_square();
    if (n_vertices == 4) {
      // Triangle 0-2-3 (the other half).
      const std::array<double, 3> candidate =
          closest_barycentric_on_triangle(point, vertices[0], vertices[2], vertices[3]);
      const double candidate_distance =
          (point -
           (candidate[0] * vertices[0] + candidate[1] * vertices[2] + candidate[2] * vertices[3]))
              .norm_square();
      if (candidate_distance < best_distance) {
        best = candidate;
        best_distance = candidate_distance;
        best_reference = candidate[0] * reference_vertices[0] +
                         candidate[1] * reference_vertices[2] +
                         candidate[2] * reference_vertices[3];
      }
    }
    closest = best[0] * vertices[0] + best[1] * vertices[1] + best[2] * vertices[2];
    reference = best_reference;
    distance_square = best_distance;
  }
}

/// Closest point of a surface (a set of boundary faces) to a point.
template <int dim> struct SurfaceProjection {
  typename dealii::DoFHandler<dim>::active_cell_iterator cell;
  unsigned int face = 0;
  dealii::Point<dim - 1> reference;
  dealii::Point<dim> point;
  double distance = std::numeric_limits<double>::infinity();
};

template <int dim>
SurfaceProjection<dim> project_to_surface(const dealii::Point<dim> &point,
                                          const dealii::DoFHandler<dim> &dof_handler,
                                          const std::set<dealii::types::boundary_id> &boundaries) {
  SurfaceProjection<dim> best;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary() ||
          boundaries.count(cell->face(face)->boundary_id()) == 0) {
        continue;
      }
      std::array<dealii::Point<dim>, 4> vertices;
      std::array<dealii::Point<dim - 1>, 4> reference_vertices;
      const dealii::ReferenceCell face_reference_cell =
          cell->reference_cell().face_reference_cell(face);
      const unsigned int n_vertices = cell->face(face)->n_vertices();
      for (unsigned int vertex = 0; vertex < n_vertices; ++vertex) {
        vertices[vertex] = cell->face(face)->vertex(vertex);
        reference_vertices[vertex] = face_reference_cell.vertex<dim - 1>(vertex);
      }
      dealii::Point<dim - 1> reference;
      dealii::Point<dim> closest;
      double distance_square = 0.0;
      closest_point_on_face<dim>(point, vertices, reference_vertices, n_vertices, reference,
                                 closest, distance_square);
      if (distance_square < best.distance) {
        best.cell = cell;
        best.face = face;
        best.reference = reference;
        best.point = closest;
        best.distance = distance_square;
      }
    }
  }
  return best;
}

} // namespace contact_formulation
} // namespace fem
