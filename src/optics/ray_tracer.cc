#include <fem/optics/ray_tracer.h>

#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace fem {
namespace optics {

double norm(const Vec3 &v) { return std::sqrt(dot(v, v)); }

Vec3 normalized(const Vec3 &v) {
  const double length = norm(v);
  if (!(length > 0.0) || !std::isfinite(length)) {
    throw std::invalid_argument("cannot normalize a zero or non-finite vector");
  }
  return v / length;
}

Surface Surface::plane(Vec3 point, Vec3 normal, double refractive_index,
                       double aperture_radius, double reflectivity) {
  Surface surface;
  surface.shape = SurfaceShape::plane;
  surface.center = point;
  surface.normal = normal;
  surface.refractive_index = refractive_index;
  surface.aperture_radius = aperture_radius;
  surface.reflectivity = reflectivity;
  return surface;
}

Surface Surface::sphere(Vec3 center, double radius, double refractive_index,
                        double aperture_radius, double reflectivity, Vec3 axis) {
  Surface surface;
  surface.shape = SurfaceShape::sphere;
  surface.center = center;
  surface.normal = axis;
  surface.radius = radius;
  surface.refractive_index = refractive_index;
  surface.aperture_radius = aperture_radius;
  surface.reflectivity = reflectivity;
  return surface;
}

Surface Surface::thin_lens(Vec3 center, Vec3 normal, double focal_length,
                           double aperture_radius) {
  Surface surface = Surface::plane(center, normal, 1.0, aperture_radius);
  surface.focal_length = focal_length;
  return surface;
}

namespace {

bool is_finite(const Vec3 &v) {
  return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

std::string describe(const Vec3 &v) {
  std::ostringstream text;
  text << '(' << v.x << ", " << v.y << ", " << v.z << ')';
  return text.str();
}

[[noreturn]] void invalid_surface(const std::size_t index, const std::string &reason) {
  throw std::invalid_argument("surface " + std::to_string(index) + ": " + reason);
}

void validate_surface(const Surface &surface, const std::size_t index) {
  if (!is_finite(surface.center)) {
    invalid_surface(index, "the centre is not finite: " + describe(surface.center));
  }
  if (!is_finite(surface.normal) || norm(surface.normal) == 0.0) {
    invalid_surface(index, "the normal or axis must be a finite nonzero vector: " +
                               describe(surface.normal));
  }
  if (surface.shape == SurfaceShape::sphere &&
      (!(surface.radius > 0.0) || !std::isfinite(surface.radius))) {
    invalid_surface(index, "the sphere radius must be positive and finite, got " +
                               std::to_string(surface.radius));
  }
  if (!(surface.refractive_index > 0.0) || !std::isfinite(surface.refractive_index)) {
    invalid_surface(index, "the refractive index must be positive and finite, got " +
                               std::to_string(surface.refractive_index));
  }
  if (!(surface.aperture_radius > 0.0)) {
    invalid_surface(index, "the aperture radius must be positive (infinity for no stop), got " +
                               std::to_string(surface.aperture_radius));
  }
  if (!(surface.reflectivity >= 0.0 && surface.reflectivity <= 1.0)) {
    invalid_surface(index, "the reflectivity must lie in [0, 1], got " +
                               std::to_string(surface.reflectivity));
  }
  if (surface.reflectivity > 0.0 && surface.reflectivity < 1.0) {
    invalid_surface(index, "a reflectivity of " + std::to_string(surface.reflectivity) +
                               " is not supported: the sequential tracer cannot split a ray, "
                               "use 0 (refract) or 1 (reflect)");
  }
  if (!std::isfinite(surface.focal_length)) {
    invalid_surface(index, "the focal length is not finite");
  }
  if (surface.focal_length != 0.0 && surface.shape != SurfaceShape::plane) {
    invalid_surface(index, "a focal length is only supported on a plane surface");
  }
}

void validate_ray(const Ray &ray) {
  if (!is_finite(ray.origin)) {
    throw std::invalid_argument("ray: the origin is not finite: " + describe(ray.origin));
  }
  if (!is_finite(ray.direction) || norm(ray.direction) == 0.0) {
    throw std::invalid_argument("ray: the direction must be a finite nonzero vector: " +
                                describe(ray.direction));
  }
}

void validate_options(const TraceOptions &options) {
  if (options.max_interactions == 0) {
    throw std::invalid_argument("trace options: max_interactions must be at least one");
  }
  if (!(options.epsilon >= 0.0) || !std::isfinite(options.epsilon)) {
    throw std::invalid_argument("trace options: epsilon must be finite and non-negative, got " +
                                std::to_string(options.epsilon));
  }
  if (!(options.ambient_index > 0.0) || !std::isfinite(options.ambient_index)) {
    throw std::invalid_argument(
        "trace options: the ambient index must be positive and finite, got " +
        std::to_string(options.ambient_index));
  }
  if (!(options.initial_index > 0.0) || !std::isfinite(options.initial_index)) {
    throw std::invalid_argument(
        "trace options: the initial index must be positive and finite, got " +
        std::to_string(options.initial_index));
  }
}

/// Closest intersection of a ray with one surface.
struct Intersection {
  double distance = 0.0;
  Vec3 point;
  Vec3 normal;
};

/// Intersects `origin + t direction` with @p surface, keeping the smallest
/// `t > epsilon`. Returns false when the ray misses or only hits behind it.
bool intersect(const Surface &surface, const Vec3 &origin, const Vec3 &direction,
               const double epsilon, Intersection &hit) {
  if (surface.shape == SurfaceShape::plane) {
    const Vec3 normal = normalized(surface.normal);
    const double denominator = dot(direction, normal);
    // A ray parallel to the plane never hits it.
    if (std::abs(denominator) < 1e-14) {
      return false;
    }
    const double distance = dot(surface.center - origin, normal) / denominator;
    if (!(distance > epsilon)) {
      return false;
    }
    hit.distance = distance;
    hit.point = origin + distance * direction;
    hit.normal = denominator < 0.0 ? normal : -normal;
    return true;
  }

  // Sphere: |origin + t direction - center|^2 = radius^2, solved in the
  // numerically stable half-b form.
  const Vec3 offset = origin - surface.center;
  const double half_b = dot(offset, direction);
  const double discriminant =
      half_b * half_b - (dot(offset, offset) - surface.radius * surface.radius);
  if (!(discriminant > 0.0)) {
    return false; // a miss, or a tangent ray
  }
  const double root = std::sqrt(discriminant);
  double distance = -half_b - root;
  if (!(distance > epsilon)) {
    distance = -half_b + root; // the ray starts inside the sphere
  }
  if (!(distance > epsilon)) {
    return false;
  }
  hit.distance = distance;
  hit.point = origin + distance * direction;
  hit.normal = (hit.point - surface.center) / surface.radius;
  if (dot(hit.normal, direction) > 0.0) {
    hit.normal = -hit.normal;
  }
  return true;
}

/// True when @p point lies outside the clear aperture of @p surface.
bool outside_aperture(const Surface &surface, const Vec3 &point) {
  if (!std::isfinite(surface.aperture_radius)) {
    return false;
  }
  const Vec3 axis = normalized(surface.normal);
  const Vec3 offset = point - surface.center;
  const Vec3 radial = offset - dot(offset, axis) * axis;
  return norm(radial) > surface.aperture_radius * (1.0 + 1e-12);
}

Vec3 reflect(const Vec3 &direction, const Vec3 &normal) {
  return direction - 2.0 * dot(direction, normal) * normal;
}

/// Unit vector or a clear error: an interaction must never collapse a ray.
Vec3 unit_after_interaction(const Vec3 &v, const std::size_t surface) {
  const double length = norm(v);
  if (!(length > 1e-12) || !std::isfinite(length)) {
    throw std::runtime_error("surface " + std::to_string(surface) +
                             ": the ray direction degenerated after the interaction");
  }
  return v / length;
}

/// Applies one interaction to @p direction and updates the medium index for
/// a refraction. @p normal faces the incoming ray.
Vec3 interact(const Surface &surface, const Vec3 &direction, const Vec3 &normal,
              const Vec3 &point, double &medium, const TraceOptions &options,
              const std::size_t index) {
  if (surface.focal_length != 0.0) {
    // Ideal thin lens: the transverse offset from the axis is deflected by
    // offset / focal length, the axial component is kept.
    const Vec3 axis = normalized(surface.normal);
    const Vec3 offset = point - surface.center;
    const Vec3 transverse = offset - dot(offset, axis) * axis;
    return unit_after_interaction(direction - transverse / surface.focal_length, index);
  }
  if (surface.reflectivity >= 1.0) {
    return unit_after_interaction(reflect(direction, normal), index);
  }

  // The ray is in the surface material when the tracked medium matches it.
  const double n1 = medium;
  const double n2 = std::abs(n1 - surface.refractive_index) < 1e-12
                        ? options.ambient_index
                        : surface.refractive_index;
  const double cos_in = -dot(direction, normal); // non-negative by construction
  const double eta = n1 / n2;
  const double sin2_out = eta * eta * (1.0 - cos_in * cos_in);
  if (sin2_out >= 1.0) {
    // Total internal reflection, at or beyond the critical angle.
    return unit_after_interaction(reflect(direction, normal), index);
  }
  const double cos_out = std::sqrt(1.0 - sin2_out);
  const Vec3 outgoing = eta * direction + (eta * cos_in - cos_out) * normal;
  medium = n2;
  return unit_after_interaction(outgoing, index);
}

} // namespace

TraceResult trace(const Ray &ray, const std::vector<Surface> &surfaces,
                  const TraceOptions &options) {
  validate_ray(ray);
  validate_options(options);
  for (std::size_t s = 0; s < surfaces.size(); ++s) {
    validate_surface(surfaces[s], s);
  }

  TraceResult result;
  Vec3 origin = ray.origin;
  Vec3 direction = normalized(ray.direction);
  double medium = options.initial_index;
  result.points.push_back(origin);

  for (unsigned int interaction = 0; interaction < options.max_interactions; ++interaction) {
    bool found = false;
    double nearest = std::numeric_limits<double>::infinity();
    std::size_t nearest_surface = 0;
    Intersection nearest_hit;
    for (std::size_t s = 0; s < surfaces.size(); ++s) {
      Intersection hit;
      if (intersect(surfaces[s], origin, direction, options.epsilon, hit) &&
          hit.distance < nearest) {
        nearest = hit.distance;
        nearest_surface = s;
        nearest_hit = hit;
        found = true;
      }
    }
    if (!found) {
      result.status = TraceStatus::escaped;
      return result;
    }

    result.optical_path_length += medium * nearest;

    Hit hit;
    hit.surface = nearest_surface;
    hit.distance = nearest;
    hit.point = nearest_hit.point;
    hit.normal = nearest_hit.normal;
    hit.incoming = direction;

    if (outside_aperture(surfaces[nearest_surface], nearest_hit.point)) {
      hit.blocked = true;
      hit.outgoing = direction;
      result.hits.push_back(hit);
      result.points.push_back(nearest_hit.point);
      result.status = TraceStatus::blocked;
      return result;
    }

    direction = interact(surfaces[nearest_surface], direction, nearest_hit.normal,
                         nearest_hit.point, medium, options, nearest_surface);
    hit.outgoing = direction;
    result.hits.push_back(hit);
    result.points.push_back(nearest_hit.point);
    origin = nearest_hit.point;
  }
  result.status = TraceStatus::exhausted;
  return result;
}

std::vector<TraceResult> trace_bundle(const std::vector<Ray> &rays,
                                     const std::vector<Surface> &surfaces,
                                     const TraceOptions &options) {
  std::vector<TraceResult> results;
  results.reserve(rays.size());
  for (const Ray &ray : rays) {
    results.push_back(trace(ray, surfaces, options));
  }
  return results;
}

std::vector<Surface> make_spherical_lens(Vec3 center, Vec3 axis, double radius,
                                        double thickness, double refractive_index,
                                        double aperture_radius) {
  if (!is_finite(center)) {
    throw std::invalid_argument("spherical lens: the centre is not finite: " + describe(center));
  }
  if (!is_finite(axis) || norm(axis) == 0.0) {
    throw std::invalid_argument("spherical lens: the axis must be a finite nonzero vector: " +
                                describe(axis));
  }
  if (!(radius > 0.0) || !std::isfinite(radius)) {
    throw std::invalid_argument("spherical lens: the radius must be positive and finite, got " +
                                std::to_string(radius));
  }
  if (!(thickness >= 0.0) || !std::isfinite(thickness) || thickness >= 2.0 * radius) {
    throw std::invalid_argument(
        "spherical lens: the thickness must lie in [0, 2 radius), got " +
        std::to_string(thickness));
  }
  if (!(refractive_index > 0.0) || !std::isfinite(refractive_index)) {
    throw std::invalid_argument(
        "spherical lens: the refractive index must be positive and finite, got " +
        std::to_string(refractive_index));
  }
  if (!(aperture_radius > 0.0)) {
    throw std::invalid_argument(
        "spherical lens: the aperture radius must be positive (infinity for no stop), got " +
        std::to_string(aperture_radius));
  }

  const Vec3 direction = normalized(axis);
  const Vec3 front_vertex = center - (0.5 * thickness) * direction;
  const Vec3 back_vertex = center + (0.5 * thickness) * direction;
  return {
      Surface::sphere(front_vertex + radius * direction, radius, refractive_index,
                      aperture_radius, 0.0, direction),
      Surface::sphere(back_vertex - radius * direction, radius, refractive_index,
                      aperture_radius, 0.0, direction),
  };
}

} // namespace optics
} // namespace fem
