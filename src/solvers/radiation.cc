#include <fem/solvers/radiation.h>

#include <deal.II/base/numbers.h>
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>
#include <deal.II/lac/lapack_full_matrix.h>
#include <deal.II/lac/vector.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem {
namespace {

void check_boundary_ids(const std::vector<dealii::types::boundary_id> &ids,
                        const char *what) {
  for (std::size_t i = 0; i < ids.size(); ++i) {
    for (std::size_t j = i + 1; j < ids.size(); ++j) {
      if (ids[i] == ids[j]) {
        throw std::runtime_error(std::string(what) + " lists boundary id " +
                                 std::to_string(ids[i]) + " twice");
      }
    }
  }
}

/// Uniform [0, 1) from the raw 64-bit stream: 53 random bits scaled by 2^-53,
/// independent of the standard library's distribution implementation.
double uniform(std::mt19937_64 &engine) {
  return static_cast<double>(engine() >> 11) * 0x1.0p-53;
}

/// One boundary face of the enclosure, as a planar polygon.
template <int dim> struct BoundaryFace {
  std::array<dealii::Point<dim>, 4> vertices;
  unsigned int n_vertices = 0;
  /// Triangle fan of a 3D face (indices into @ref vertices) and its areas.
  std::vector<std::array<unsigned int, 3>> triangles;
  std::vector<double> triangle_areas;
  dealii::Point<dim> center;
  dealii::Tensor<1, dim> normal;
  double area = 0.0;
  /// Index into the absorbing surfaces, or -1 when the face does not absorb.
  int surface = -1;
  /// True when rays hitting the face escape to the environment.
  bool open = false;
};

bool contains(const std::vector<dealii::types::boundary_id> &ids,
              const dealii::types::boundary_id id) {
  return std::find(ids.begin(), ids.end(), id) != ids.end();
}

/// Collects every boundary face of @p triangulation. Faces with an absorbing
/// id get the next surface index, in the order they are visited; @p
/// surface_ids receives the boundary id of every surface in that order.
template <int dim>
std::vector<BoundaryFace<dim>>
collect_boundary_faces(const dealii::Triangulation<dim> &triangulation,
                       const std::vector<dealii::types::boundary_id> &absorbing,
                       const std::vector<dealii::types::boundary_id> &open,
                       std::vector<dealii::types::boundary_id> &surface_ids) {
  static_assert(dim == 2 || dim == 3, "radiation is implemented for 2D and 3D");

  std::vector<BoundaryFace<dim>> faces;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (const unsigned int face_no : cell->face_indices()) {
      const auto face = cell->face(face_no);
      if (!face->at_boundary()) {
        continue;
      }

      BoundaryFace<dim> boundary_face;
      boundary_face.n_vertices = face->n_vertices();
      if (boundary_face.n_vertices < 2 || boundary_face.n_vertices > 4) {
        throw std::runtime_error("unsupported boundary face with " +
                                 std::to_string(boundary_face.n_vertices) +
                                 " vertices");
      }
      // The vertex order of a face is not necessarily cyclic, so the polygon
      // is only trusted after the checks below.
      for (unsigned int v = 0; v < boundary_face.n_vertices; ++v) {
        boundary_face.vertices[v] = face->vertex(v);
      }

      boundary_face.center = boundary_face.vertices[0];
      for (unsigned int v = 1; v < boundary_face.n_vertices; ++v) {
        boundary_face.center += boundary_face.vertices[v];
      }
      boundary_face.center /= static_cast<double>(boundary_face.n_vertices);

      dealii::Tensor<1, dim> normal;
      if constexpr (dim == 2) {
        const dealii::Tensor<1, 2> edge =
            boundary_face.vertices[1] - boundary_face.vertices[0];
        normal[0] = -edge[1];
        normal[1] = edge[0];
      } else {
        // Normal from the pair of edge vectors with the largest cross
        // product: robust whatever the vertex order.
        double largest = 0.0;
        for (unsigned int i = 1; i < boundary_face.n_vertices; ++i) {
          for (unsigned int j = i + 1; j < boundary_face.n_vertices; ++j) {
            const auto candidate = dealii::cross_product_3d(
                boundary_face.vertices[i] - boundary_face.vertices[0],
                boundary_face.vertices[j] - boundary_face.vertices[0]);
            if (candidate.norm() > largest) {
              largest = candidate.norm();
              normal = candidate;
            }
          }
        }
      }
      if (normal.norm() < 1e-30) {
        std::ostringstream message;
        message << "degenerate boundary face at " << boundary_face.center
                << " with " << boundary_face.n_vertices << " vertices";
        throw std::runtime_error(message.str());
      }
      normal /= normal.norm();
      // The outward cell normal must point away from the cell center.
      if ((normal * (boundary_face.center - cell->center())) < 0.0) {
        normal *= -1.0;
      }
      boundary_face.normal = normal;

      if constexpr (dim == 2) {
        boundary_face.area =
            (boundary_face.vertices[1] - boundary_face.vertices[0]).norm();
      } else {
        // Order the vertices of a quadrilateral by angle around the center
        // in the face plane, then build the triangle fan.
        if (boundary_face.n_vertices == 4) {
          auto first_axis =
              boundary_face.vertices[0] - boundary_face.center;
          first_axis -= (first_axis * normal) * normal;
          first_axis /= first_axis.norm();
          const auto second_axis = dealii::cross_product_3d(normal, first_axis);
          std::array<std::pair<double, unsigned int>, 4> angles;
          for (unsigned int v = 0; v < 4; ++v) {
            const auto offset = boundary_face.vertices[v] - boundary_face.center;
            angles[v] = {std::atan2(offset * second_axis, offset * first_axis), v};
          }
          std::sort(angles.begin(), angles.end());
          std::array<dealii::Point<dim>, 4> sorted;
          for (unsigned int v = 0; v < 4; ++v) {
            sorted[v] = boundary_face.vertices[angles[v].second];
          }
          boundary_face.vertices = sorted;
        }
        for (unsigned int v = 1; v + 1 < boundary_face.n_vertices; ++v) {
          boundary_face.triangles.push_back({0, v, v + 1});
          const auto first =
              boundary_face.vertices[v] - boundary_face.vertices[0];
          const auto second =
              boundary_face.vertices[v + 1] - boundary_face.vertices[0];
          const double area =
              0.5 * dealii::cross_product_3d(first, second).norm();
          boundary_face.triangle_areas.push_back(area);
          boundary_face.area += area;
        }
      }

      const dealii::types::boundary_id id = face->boundary_id();
      if (contains(absorbing, id)) {
        boundary_face.surface = static_cast<int>(surface_ids.size());
        surface_ids.push_back(id);
      } else if (contains(open, id)) {
        boundary_face.open = true;
      }
      faces.push_back(boundary_face);
    }
  }
  return faces;
}

/// Intersection of the ray `origin + t direction` with a boundary face.
/// Returns the ray parameter when it hits the face at a distance of more than
/// @p min_distance (which rejects the face the ray starts on).
template <int dim>
bool intersect(const BoundaryFace<dim> &face, const dealii::Point<dim> &origin,
               const dealii::Tensor<1, dim> &direction, const double min_distance,
               double &ray_parameter) {
  double nearest = std::numeric_limits<double>::infinity();
  bool hit = false;

  if constexpr (dim == 2) {
    const dealii::Tensor<1, 2> edge = face.vertices[1] - face.vertices[0];
    const double denominator = direction[0] * edge[1] - direction[1] * edge[0];
    if (std::abs(denominator) < 1e-14 * std::max(edge.norm(), 1.0)) {
      return false;
    }
    const dealii::Tensor<1, 2> offset = face.vertices[0] - origin;
    const double t = (offset[0] * edge[1] - offset[1] * edge[0]) / denominator;
    const double s =
        (offset[0] * direction[1] - offset[1] * direction[0]) / denominator;
    // The tolerance keeps rays that graze a shared edge inside the segment.
    if (t > min_distance && s >= -1e-12 && s <= 1.0 + 1e-12) {
      nearest = t;
      hit = true;
    }
  } else {
    for (const auto &triangle : face.triangles) {
      const dealii::Point<dim> &v0 = face.vertices[triangle[0]];
      const dealii::Tensor<1, 3> edge1 = face.vertices[triangle[1]] - v0;
      const dealii::Tensor<1, 3> edge2 = face.vertices[triangle[2]] - v0;
      // Moller-Trumbore.
      const dealii::Tensor<1, 3> pvec =
          dealii::cross_product_3d(direction, edge2);
      const double determinant = edge1 * pvec;
      if (std::abs(determinant) <
          1e-14 * std::max(edge1.norm() * edge2.norm(), 1e-30)) {
        continue;
      }
      const double inverse = 1.0 / determinant;
      const dealii::Tensor<1, 3> tvec = origin - v0;
      const double u = (tvec * pvec) * inverse;
      if (u < -1e-12 || u > 1.0 + 1e-12) {
        continue;
      }
      const dealii::Tensor<1, 3> qvec = dealii::cross_product_3d(tvec, edge1);
      const double w = (direction * qvec) * inverse;
      if (w < -1e-12 || u + w > 1.0 + 1e-12) {
        continue;
      }
      const double t = (edge2 * qvec) * inverse;
      if (t > min_distance && t < nearest) {
        nearest = t;
        hit = true;
      }
    }
  }

  if (hit) {
    ray_parameter = nearest;
  }
  return hit;
}

/// Traces one ray through the enclosure and returns the absorbing surface it
/// reaches, or std::nullopt when it escapes to the environment.
template <int dim>
std::optional<std::size_t>
trace_ray(const std::vector<BoundaryFace<dim>> &faces, dealii::Point<dim> origin,
          dealii::Tensor<1, dim> direction,
          const unsigned int max_reflections, const double epsilon) {
  for (unsigned int bounce = 0; bounce <= max_reflections; ++bounce) {
    double nearest = std::numeric_limits<double>::infinity();
    int hit = -1;
    for (std::size_t f = 0; f < faces.size(); ++f) {
      double t = 0.0;
      if (intersect(faces[f], origin, direction, epsilon, t) && t < nearest) {
        nearest = t;
        hit = static_cast<int>(f);
      }
    }
    if (hit < 0) {
      return std::nullopt; // left the mesh through an opening
    }
    const BoundaryFace<dim> &face = faces[static_cast<std::size_t>(hit)];
    if (face.open) {
      return std::nullopt;
    }
    if (face.surface >= 0) {
      return static_cast<std::size_t>(face.surface);
    }
    // Specular reflection.
    origin += nearest * direction;
    direction -= 2.0 * (direction * face.normal) * face.normal;
    direction /= direction.norm();
    origin += epsilon * direction;
  }
  return std::nullopt;
}

/// Uniform point on a boundary face.
template <int dim>
dealii::Point<dim> sample_point(const BoundaryFace<dim> &face,
                               std::mt19937_64 &engine) {
  if constexpr (dim == 2) {
    const double s = uniform(engine);
    return face.vertices[0] + s * (face.vertices[1] - face.vertices[0]);
  } else {
    // Pick a fan triangle with probability proportional to its area, then a
    // uniform barycentric point in it.
    double target = uniform(engine) * face.area;
    std::size_t triangle = 0;
    while (triangle + 1 < face.triangle_areas.size() &&
           target > face.triangle_areas[triangle]) {
      target -= face.triangle_areas[triangle];
      ++triangle;
    }
    double r1 = uniform(engine);
    double r2 = uniform(engine);
    if (r1 + r2 > 1.0) {
      r1 = 1.0 - r1;
      r2 = 1.0 - r2;
    }
    const auto &vertices = face.triangles[triangle];
    return face.vertices[vertices[0]] +
           r1 * (face.vertices[vertices[1]] - face.vertices[vertices[0]]) +
           r2 * (face.vertices[vertices[2]] - face.vertices[vertices[0]]);
  }
}

/// Cosine-weighted direction in the half space of @p normal.
template <int dim>
dealii::Tensor<1, dim> sample_direction(const dealii::Tensor<1, dim> &normal,
                                       std::mt19937_64 &engine) {
  if constexpr (dim == 2) {
    dealii::Tensor<1, 2> tangent;
    tangent[0] = -normal[1];
    tangent[1] = normal[0];
    const double sine = 2.0 * uniform(engine) - 1.0;
    const double cosine = std::sqrt(std::max(0.0, 1.0 - sine * sine));
    return cosine * normal + sine * tangent;
  } else {
    dealii::Tensor<1, 3> helper;
    helper[0] = 1.0;
    if (std::abs(normal[0]) > 0.9) {
      helper[0] = 0.0;
      helper[1] = 1.0;
    }
    auto first = dealii::cross_product_3d(normal, helper);
    first /= first.norm();
    const auto second = dealii::cross_product_3d(normal, first);

    const double r1 = uniform(engine);
    const double r2 = uniform(engine);
    const double radius = std::sqrt(r1);
    const double phi = 2.0 * dealii::numbers::PI * r2;
    return radius * std::cos(phi) * first + radius * std::sin(phi) * second +
           std::sqrt(1.0 - r1) * normal;
  }
}

template <int dim>
ViewFactorResult compute_view_factors_impl(
    const dealii::Triangulation<dim> &triangulation,
    const std::vector<dealii::types::boundary_id> &absorbing,
    const std::vector<dealii::types::boundary_id> &open,
    const ViewFactorOptions &options) {
  if (options.rays == 0) {
    throw std::runtime_error("view factors need at least one ray per face");
  }
  check_boundary_ids(absorbing, "absorbing boundaries");
  check_boundary_ids(open, "open boundaries");

  ViewFactorResult result;
  std::vector<BoundaryFace<dim>> faces =
      collect_boundary_faces<dim>(triangulation, absorbing, open,
                                  result.boundary_ids);
  const std::size_t surfaces = result.size();
  result.areas.assign(surfaces, 0.0);
  result.factors.assign(surfaces * surfaces, 0.0);
  result.environment.assign(surfaces, 0.0);
  if (surfaces == 0) {
    return result;
  }

  for (const auto &face : faces) {
    if (face.surface >= 0) {
      result.areas[static_cast<std::size_t>(face.surface)] += face.area;
    }
  }

  // Ray epsilon relative to the size of the mesh, so millimetre and metre
  // meshes behave the same.
  dealii::Point<dim> lower = faces[0].vertices[0];
  dealii::Point<dim> upper = lower;
  for (const auto &face : faces) {
    for (unsigned int v = 0; v < face.n_vertices; ++v) {
      for (unsigned int d = 0; d < dim; ++d) {
        lower[d] = std::min(lower[d], face.vertices[v][d]);
        upper[d] = std::max(upper[d], face.vertices[v][d]);
      }
    }
  }
  const double epsilon = 1e-10 * std::max((upper - lower).norm(), 1e-30);

  std::mt19937_64 engine(options.seed);
  for (const auto &face : faces) {
    if (face.surface < 0) {
      continue;
    }
    const std::size_t surface = static_cast<std::size_t>(face.surface);
    for (unsigned int ray = 0; ray < options.rays; ++ray) {
      const dealii::Point<dim> origin = sample_point(face, engine);
      // The outward normal of the boundary face points out of the domain:
      // rays leave into the mesh around -normal.
      const dealii::Tensor<1, dim> direction =
          sample_direction(-face.normal, engine);
      const auto hit = trace_ray(faces, origin + epsilon * direction, direction,
                                 options.max_reflections, epsilon);
      if (hit) {
        result.factors[surface * surfaces + *hit] += 1.0;
      } else {
        result.environment[surface] += 1.0;
      }
    }
  }

  const double rays = static_cast<double>(options.rays);
  for (std::size_t i = 0; i < surfaces; ++i) {
    for (std::size_t j = 0; j < surfaces; ++j) {
      result.factors[i * surfaces + j] /= rays;
    }
    result.environment[i] /= rays;
  }
  return result;
}

} // namespace

ViewFactorResult compute_view_factors(
    const dealii::Triangulation<2> &triangulation,
    const std::vector<dealii::types::boundary_id> &absorbing,
    const std::vector<dealii::types::boundary_id> &open,
    const ViewFactorOptions &options) {
  return compute_view_factors_impl<2>(triangulation, absorbing, open, options);
}

ViewFactorResult compute_view_factors(
    const dealii::Triangulation<3> &triangulation,
    const std::vector<dealii::types::boundary_id> &absorbing,
    const std::vector<dealii::types::boundary_id> &open,
    const ViewFactorOptions &options) {
  return compute_view_factors_impl<3>(triangulation, absorbing, open, options);
}

RadiositySolution solve_gray_enclosure(const GrayEnclosure &enclosure) {
  const std::size_t n = enclosure.emissivity.size();
  if (enclosure.temperature.size() != n) {
    throw std::runtime_error("gray enclosure: " + std::to_string(n) +
                             " emissivities but " +
                             std::to_string(enclosure.temperature.size()) +
                             " temperatures");
  }
  if (enclosure.view_factors.size() != n * n) {
    throw std::runtime_error("gray enclosure: view factors must be " +
                             std::to_string(n) + " x " + std::to_string(n));
  }
  const bool has_environment = !enclosure.environment_view_factors.empty();
  if (has_environment && enclosure.environment_view_factors.size() != n) {
    throw std::runtime_error("gray enclosure: one environment view factor "
                             "per surface is required");
  }
  if (!(enclosure.environment_temperature >= 0.0) ||
      !std::isfinite(enclosure.environment_temperature)) {
    throw std::runtime_error("gray enclosure: the environment temperature "
                             "must be finite and non-negative");
  }

  for (std::size_t i = 0; i < n; ++i) {
    if (!(enclosure.emissivity[i] >= 0.0 && enclosure.emissivity[i] <= 1.0)) {
      throw std::runtime_error("gray enclosure: emissivity " +
                               std::to_string(enclosure.emissivity[i]) +
                               " is outside [0, 1]");
    }
    if (!(enclosure.temperature[i] >= 0.0) ||
        !std::isfinite(enclosure.temperature[i])) {
      throw std::runtime_error("gray enclosure: temperature " +
                               std::to_string(enclosure.temperature[i]) +
                               " is not finite and non-negative");
    }
    double row = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      const double factor = enclosure.view_factors[i * n + j];
      if (!(factor >= 0.0) || !std::isfinite(factor)) {
        throw std::runtime_error("gray enclosure: view factors must be "
                                 "finite and non-negative");
      }
      row += factor;
    }
    if (has_environment) {
      row += enclosure.environment_view_factors[i];
    }
    if (row > 1.0 + 1e-9) {
      throw std::runtime_error("gray enclosure: view-factor row " +
                               std::to_string(i) + " sums to " +
                               std::to_string(row) + ", more than one");
    }
  }

  RadiositySolution result;
  result.radiosity.assign(n, 0.0);
  result.irradiation.assign(n, 0.0);
  result.net_flux.assign(n, 0.0);
  if (n == 0) {
    return result;
  }

  const double environment_radiosity =
      stefan_boltzmann * std::pow(enclosure.environment_temperature, 4.0);

  dealii::LAPACKFullMatrix<double> matrix(n);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      matrix(i, j) =
          (i == j ? 1.0 : 0.0) -
          (1.0 - enclosure.emissivity[i]) * enclosure.view_factors[i * n + j];
    }
  }

  dealii::Vector<double> right_hand_side(n);
  for (std::size_t i = 0; i < n; ++i) {
    double value = enclosure.emissivity[i] * stefan_boltzmann *
                   std::pow(enclosure.temperature[i], 4.0);
    if (has_environment) {
      value += (1.0 - enclosure.emissivity[i]) *
               enclosure.environment_view_factors[i] * environment_radiosity;
    }
    right_hand_side[i] = value;
  }

  matrix.compute_lu_factorization();
  matrix.solve(right_hand_side);

  for (std::size_t i = 0; i < n; ++i) {
    result.radiosity[i] = right_hand_side[i];
  }
  for (std::size_t i = 0; i < n; ++i) {
    double irradiation = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      irradiation += enclosure.view_factors[i * n + j] * result.radiosity[j];
    }
    if (has_environment) {
      irradiation +=
          enclosure.environment_view_factors[i] * environment_radiosity;
    }
    result.irradiation[i] = irradiation;
    result.net_flux[i] =
        enclosure.emissivity[i] *
        (stefan_boltzmann * std::pow(enclosure.temperature[i], 4.0) -
         irradiation);
  }
  return result;
}

} // namespace fem
