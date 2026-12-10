#pragma once

#include <cstddef>
#include <limits>
#include <vector>

namespace fem {
namespace optics {

/// A point or a vector in 3D.
///
/// Every length in the module uses the same unit (metres by convention): the
/// tracer is unit-agnostic, so a scene in millimetres behaves the same as one
/// in metres as long as all lengths share the unit.
struct Vec3 {
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
};

inline Vec3 operator+(const Vec3 &a, const Vec3 &b) {
  return {a.x + b.x, a.y + b.y, a.z + b.z};
}
inline Vec3 operator-(const Vec3 &a, const Vec3 &b) {
  return {a.x - b.x, a.y - b.y, a.z - b.z};
}
inline Vec3 operator-(const Vec3 &a) { return {-a.x, -a.y, -a.z}; }
inline Vec3 operator*(const double scalar, const Vec3 &v) {
  return {scalar * v.x, scalar * v.y, scalar * v.z};
}
inline Vec3 operator*(const Vec3 &v, const double scalar) { return scalar * v; }
inline Vec3 operator/(const Vec3 &v, const double scalar) {
  return {v.x / scalar, v.y / scalar, v.z / scalar};
}
inline Vec3 &operator+=(Vec3 &a, const Vec3 &b) {
  a.x += b.x;
  a.y += b.y;
  a.z += b.z;
  return a;
}
inline Vec3 &operator-=(Vec3 &a, const Vec3 &b) {
  a.x -= b.x;
  a.y -= b.y;
  a.z -= b.z;
  return a;
}

/// Scalar product.
inline double dot(const Vec3 &a, const Vec3 &b) {
  return a.x * b.x + a.y * b.y + a.z * b.z;
}

/// Cross product.
inline Vec3 cross(const Vec3 &a, const Vec3 &b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

/// Euclidean length.
double norm(const Vec3 &v);

/// Unit vector in the direction of @p v.
///
/// @throws std::invalid_argument when @p v is zero or not finite.
Vec3 normalized(const Vec3 &v);

/// A straight ray: a start point and a propagation direction.
///
/// The direction does not have to be a unit vector; the tracer normalizes it.
/// The medium at the origin is @ref TraceOptions::initial_index.
struct Ray {
  Vec3 origin;
  Vec3 direction;
};

/// Geometry of a @ref Surface.
enum class SurfaceShape {
  /// A plane, or an ideal thin lens when the surface has a focal length.
  plane,
  /// A sphere: the surface of a ball of radius @ref Surface::radius.
  sphere,
};

/// One optical surface of a sequential scene.
///
/// A surface separates the medium it belongs to (@ref refractive_index) from
/// the ambient medium (@ref TraceOptions::ambient_index). The tracer follows
/// where the ray is, so a ray that starts inside a material needs
/// @ref TraceOptions::initial_index. Surfaces are assumed not to overlap.
struct Surface {
  SurfaceShape shape = SurfaceShape::plane;

  /// A point on the plane, or the centre of the sphere.
  Vec3 center;

  /// Unit plane normal or optical axis of the sphere. The aperture is
  /// measured around the axis through @ref center.
  Vec3 normal = {0.0, 0.0, 1.0};

  /// Radius of the sphere; ignored by a plane.
  double radius = 0.0;

  /// Refractive index of the material behind the surface.
  double refractive_index = 1.0;

  /// Radius of the clear aperture around the optical axis. Rays that hit the
  /// surface farther out are blocked by the mount. The default is an
  /// unlimited aperture.
  double aperture_radius = std::numeric_limits<double>::infinity();

  /// 0 for a refracting interface, 1 for a mirror. Values strictly between 0
  /// and 1 are rejected: a sequential tracer cannot split a ray into a
  /// reflected and a refracted branch.
  double reflectivity = 0.0;

  /// Nonzero on a plane: the surface acts as an ideal thin lens of this focal
  /// length (positive converging, negative diverging) instead of refracting
  /// with @ref refractive_index. The optical axis is @ref normal.
  double focal_length = 0.0;

  /// A plane through @p point with unit @p normal.
  static Surface plane(Vec3 point, Vec3 normal, double refractive_index = 1.0,
                       double aperture_radius = std::numeric_limits<double>::infinity(),
                       double reflectivity = 0.0);

  /// A sphere centred at @p center with @p radius. @p axis only matters for
  /// the aperture of the sphere.
  static Surface sphere(Vec3 center, double radius, double refractive_index = 1.0,
                        double aperture_radius = std::numeric_limits<double>::infinity(),
                        double reflectivity = 0.0, Vec3 axis = {0.0, 0.0, 1.0});

  /// An ideal thin lens at @p center with optical axis @p normal.
  static Surface thin_lens(Vec3 center, Vec3 normal, double focal_length,
                           double aperture_radius = std::numeric_limits<double>::infinity());
};

/// How a traced ray finished.
enum class TraceStatus {
  /// The ray left the scene without hitting another surface.
  escaped,
  /// The ray hit the mount of a surface, outside its clear aperture.
  blocked,
  /// The ray still interacted with surfaces when
  /// @ref TraceOptions::max_interactions was reached.
  exhausted,
};

/// One interaction of a ray with a surface.
struct Hit {
  /// Index of the surface in the traced scene.
  std::size_t surface = 0;

  /// Geometric distance travelled from the previous vertex, in length units.
  double distance = 0.0;

  /// Intersection point.
  Vec3 point;

  /// Unit surface normal at the intersection, facing the incoming ray.
  Vec3 normal;

  /// Unit direction before the interaction.
  Vec3 incoming;

  /// Unit direction after the interaction. Equal to @ref incoming when the
  /// ray was blocked or reflected, and the refracted direction otherwise.
  Vec3 outgoing;

  /// True when the hit is on the mount, outside the clear aperture.
  bool blocked = false;
};

/// Solver controls of a trace.
struct TraceOptions {
  /// Maximum number of surface interactions. A ray that would keep bouncing
  /// stops with @ref TraceStatus::exhausted.
  unsigned int max_interactions = 64;

  /// Distance below which an intersection is ignored, in length units. It
  /// keeps a ray from hitting the surface it just left and should be small
  /// compared with the scene.
  double epsilon = 1e-9;

  /// Refractive index outside every surface.
  double ambient_index = 1.0;

  /// Refractive index of the medium at the ray origin, e.g. 1.5 for a ray
  /// that starts inside glass.
  double initial_index = 1.0;
};

/// Result of tracing one ray through a scene.
struct TraceResult {
  /// How the ray finished.
  TraceStatus status = TraceStatus::escaped;

  /// The ray origin followed by every interaction point: always
  /// `hits.size() + 1` points.
  std::vector<Vec3> points;

  /// Every interaction, in propagation order.
  std::vector<Hit> hits;

  /// Optical path length from the origin to the last interaction, i.e. the
  /// sum of `medium_index * geometric_length` over the segments. The final,
  /// unbounded segment after the last interaction is not counted.
  double optical_path_length = 0.0;
};

/// Traces @p ray sequentially through @p surfaces.
///
/// At each step the nearest surface ahead is intersected (planes and spheres),
/// the aperture is checked, and the ray is refracted with the vector form of
/// Snell's law, reflected by a mirror, or totally internally reflected beyond
/// the critical angle. A plane with a focal length acts as an ideal thin lens.
/// The optical path length and every interaction are recorded.
///
/// @throws std::invalid_argument when the ray, an option or a surface is
///         invalid (zero direction, non-finite geometry, non-positive radius
///         or index, partial reflectivity, ...).
/// @throws std::runtime_error when an interaction degenerates numerically.
TraceResult trace(const Ray &ray, const std::vector<Surface> &surfaces,
                  const TraceOptions &options = {});

/// Traces a bundle of rays, returning one result per ray in input order.
std::vector<TraceResult> trace_bundle(const std::vector<Ray> &rays,
                                     const std::vector<Surface> &surfaces,
                                     const TraceOptions &options = {});

/// Builds a biconvex spherical lens: two spherical surfaces centred at
/// @p center on the optical @p axis, with curvature @p radius, centre
/// @p thickness and index @p refractive_index.
///
/// @throws std::invalid_argument when the axis is zero, the radius or the
///         index is not positive, or the thickness is not in [0, 2 radius).
std::vector<Surface>
make_spherical_lens(Vec3 center, Vec3 axis, double radius, double thickness,
                    double refractive_index,
                    double aperture_radius = std::numeric_limits<double>::infinity());

} // namespace optics
} // namespace fem
