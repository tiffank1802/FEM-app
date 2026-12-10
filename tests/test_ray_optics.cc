#include <fem/optics/ray_tracer.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using fem::optics::Vec3;

constexpr double pi = 3.14159265358979323846;

double radians(const double degrees) { return degrees * pi / 180.0; }

int failures = 0;

void check(const bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

void check_near(const double actual, const double expected, const double tolerance,
                const std::string &what) {
  if (!(std::abs(actual - expected) <= tolerance)) {
    std::cerr << "FAIL: " << what << ": expected " << expected << ", got " << actual
              << " (tolerance " << tolerance << ")\n";
    ++failures;
  }
}

/// Angle between two nonzero vectors, in radians.
double angle(const Vec3 &a, const Vec3 &b) {
  const double cosine = fem::optics::dot(a, b) / (fem::optics::norm(a) * fem::optics::norm(b));
  return std::acos(std::clamp(cosine, -1.0, 1.0));
}

void check_invalid(const std::function<void()> &action, const std::string &what) {
  try {
    action();
  } catch (const std::invalid_argument &error) {
    check(std::string(error.what()).size() > 0, what + " explains the error");
    return;
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << what << ": wrong exception type: " << error.what() << '\n';
    ++failures;
    return;
  }
  std::cerr << "FAIL: " << what << ": no exception was thrown\n";
  ++failures;
}

} // namespace

int main() {
  using fem::optics::make_spherical_lens;
  using fem::optics::Ray;
  using fem::optics::Surface;
  using fem::optics::TraceOptions;
  using fem::optics::TraceStatus;
  using fem::optics::trace;
  using fem::optics::trace_bundle;

  const double infinity = std::numeric_limits<double>::infinity();

  // --- vectors ------------------------------------------------------------
  {
    const Vec3 x{1, 0, 0};
    const Vec3 y{0, 1, 0};
    check_near(fem::optics::dot(x, y), 0.0, 1e-15, "orthogonal vectors have a zero dot product");
    const Vec3 z = fem::optics::cross(x, y);
    check(z.x == 0.0 && z.y == 0.0 && z.z == 1.0, "x cross y is z");
    check_near(fem::optics::norm({3, 4, 0}), 5.0, 1e-15, "the norm is the Euclidean length");
    check_invalid([] { (void)fem::optics::normalized({0, 0, 0}); },
                  "the zero vector cannot be normalized");
  }

  // --- Snell's law at a planar interface ----------------------------------
  {
    const double incidence = radians(45.0);
    const Ray ray{{0, 0, -1}, {std::sin(incidence), 0, std::cos(incidence)}};
    const Surface glass = Surface::plane({0, 0, 0}, {0, 0, 1}, 1.5);
    const auto result = trace(ray, {glass});

    check(result.status == TraceStatus::escaped, "the ray leaves the single interface");
    check(result.hits.size() == 1, "the ray hits the interface once");
    check(result.points.size() == result.hits.size() + 1, "one point per vertex");

    const double expected = std::asin(std::sin(incidence) / 1.5);
    const Vec3 outgoing = result.hits[0].outgoing;
    check_near(angle(outgoing, {0, 0, 1}), expected, 1e-10, "Snell's law at 45 degrees");
    check_near(outgoing.x, std::sin(expected), 1e-12, "the refracted ray keeps the x component");
    check_near(outgoing.z, std::cos(expected), 1e-12, "the refracted ray keeps the z component");
    check_near(result.optical_path_length, 1.0 / std::cos(incidence), 1e-12,
               "the optical path to the interface is sqrt(2) in air");
  }

  {
    // Glass to air, below the critical angle.
    TraceOptions options;
    options.initial_index = 1.5;
    const double incidence = radians(30.0);
    const Ray ray{{0, 0, 1}, {std::sin(incidence), 0, -std::cos(incidence)}};
    const Surface glass = Surface::plane({0, 0, 0}, {0, 0, 1}, 1.5);
    const auto result = trace(ray, {glass}, options);

    const double expected = std::asin(1.5 * std::sin(incidence));
    check_near(angle(result.hits[0].outgoing, {0, 0, -1}), expected, 1e-10,
               "glass to air refraction follows Snell's law");
    check(result.hits[0].outgoing.z < 0.0, "the refracted ray keeps travelling forward");
  }

  // --- total internal reflection ------------------------------------------
  {
    TraceOptions options;
    options.initial_index = 1.5;
    const double critical = std::asin(1.0 / 1.5);
    const double incidence = radians(45.0);
    check(incidence > critical, "45 degrees is beyond the critical angle");

    const Ray ray{{0, 0, 1}, {std::sin(incidence), 0, -std::cos(incidence)}};
    const Surface glass = Surface::plane({0, 0, 0}, {0, 0, 1}, 1.5);
    const auto result = trace(ray, {glass}, options);

    check(result.hits.size() == 1, "the ray hits the glass-air interface once");
    check_near(angle(result.hits[0].outgoing, {0, 0, 1}), incidence, 1e-12,
               "TIR reflects at the incidence angle");
    check(result.hits[0].outgoing.z > 0.0, "the reflected ray stays in the glass");

    // Just below the critical angle the ray refracts instead.
    const double below = radians(30.0);
    const Ray refracted_ray{{0, 0, 1}, {std::sin(below), 0, -std::cos(below)}};
    const auto refracted = trace(refracted_ray, {glass}, options);
    check(refracted.hits[0].outgoing.z < 0.0, "below the critical angle the ray exits");
    check_near(angle(refracted.hits[0].outgoing, {0, 0, -1}),
               std::asin(1.5 * std::sin(below)), 1e-10,
               "below the critical angle Snell's law still holds");
  }

  // --- ideal thin lens -----------------------------------------------------
  const Surface thin_lens = Surface::thin_lens({0, 0, 0}, {0, 0, 1}, 10.0, 5.0);
  {
    for (const double height : {0.5, 1.0, 2.0}) {
      const Ray ray{{height, 0, -1}, {0, 0, 1}};
      const auto result = trace(ray, {thin_lens});
      check(result.status == TraceStatus::escaped && result.hits.size() == 1,
            "a parallel ray crosses the thin lens once");
      const Vec3 direction = result.hits[0].outgoing;
      const double t = -result.hits[0].point.x / direction.x;
      const double focus = result.hits[0].point.z + t * direction.z;
      check_near(focus, 10.0, 1e-10, "parallel rays focus at the focal distance");
    }

    // A diverging lens focuses virtually, on the incoming side.
    const Surface diverging = Surface::thin_lens({0, 0, 0}, {0, 0, 1}, -10.0);
    const auto result = trace({{1.0, 0, -1}, {0, 0, 1}}, {diverging});
    const Vec3 direction = result.hits[0].outgoing;
    const double t = -result.hits[0].point.x / direction.x;
    check_near(result.hits[0].point.z + t * direction.z, -10.0, 1e-10,
               "the diverging lens has a virtual focus at -f");

    const auto blocked = trace({{6.0, 0, -1}, {0, 0, 1}}, {thin_lens});
    check(blocked.status == TraceStatus::blocked, "a ray outside the lens aperture is blocked");
  }

  // --- spherical (plano-convex) lens --------------------------------------
  {
    const double radius = 10.0;
    const double index = 1.5;
    const double thickness = 0.1;
    const Surface flat = Surface::plane({0, 0, 0}, {0, 0, 1}, index);
    const Surface curved =
        Surface::sphere({0, 0, thickness - radius}, radius, index, 1.0, 0.0, {0, 0, 1});
    // For a plano-convex lens with the plane first the second principal plane
    // sits at the curved vertex, so parallel rays focus at radius / (n - 1)
    // beyond it.
    const double expected_focus = thickness + radius / (index - 1.0);
    for (const double height : {0.02, 0.05}) {
      const Ray ray{{height, 0, -1}, {0, 0, 1}};
      const auto result = trace(ray, {flat, curved});
      check(result.hits.size() == 2, "the ray crosses both lens surfaces");
      const Vec3 direction = result.hits[1].outgoing;
      const double t = -result.hits[1].point.x / direction.x;
      const double focus = result.hits[1].point.z + t * direction.z;
      check_near(focus, expected_focus, 5e-3,
                 "the spherical lens focuses near the paraxial focus");
    }

    const auto result = trace({{0.05, 0, -1}, {0, 0, 1}}, {flat, curved});
    check_near(result.optical_path_length, 1.0 + index * result.hits[1].distance, 1e-12,
               "the optical path weights every segment by its medium index");

    // A biconvex lens built by the helper converges near R / (2 (n - 1)).
    const auto biconvex = make_spherical_lens({0, 0, 0}, {0, 0, 1}, radius, 0.2, index, 3.0);
    check(biconvex.size() == 2, "a biconvex lens has two surfaces");
    check_near(biconvex.front().center.z, radius - 0.2 / 2.0, 1e-12,
               "the front sphere is centred behind the front vertex");
    check_near(biconvex.back().center.z, -radius + 0.2 / 2.0, 1e-12,
               "the back sphere is centred before the back vertex");
    const auto focused = trace({{0.1, 0, -1}, {0, 0, 1}}, biconvex);
    const Vec3 direction = focused.hits.back().outgoing;
    const double t = -focused.hits.back().point.x / direction.x;
    check_near(focused.hits.back().point.z + t * direction.z, radius / (2.0 * (index - 1.0)),
               0.2, "the biconvex lens focuses near the thin-lens focal length");
  }

  // --- apertures -----------------------------------------------------------
  {
    const Surface stop = Surface::plane({0, 0, 0}, {0, 0, 1}, 1.0, 0.5);
    const auto blocked = trace({{1.0, 0, -1}, {0, 0, 1}}, {stop});
    check(blocked.status == TraceStatus::blocked, "a ray outside the aperture is blocked");
    check(blocked.hits.size() == 1 && blocked.hits[0].blocked,
          "the blocking hit is recorded");
    check(blocked.points.size() == 2, "the blocking point is a vertex");
    check_near(blocked.optical_path_length, 1.0, 1e-12, "the path to the stop counts");
    check_near(blocked.hits[0].outgoing.x, blocked.hits[0].incoming.x, 1e-15,
               "a blocked ray keeps its direction");

    const auto inside = trace({{0.25, 0, -1}, {0, 0, 1}}, {stop});
    check(inside.status == TraceStatus::escaped && !inside.hits[0].blocked,
          "a ray inside the aperture passes");

    const Surface spherical_stop = Surface::sphere({0, 0, 0}, 10.0, 1.0, 1.0, 0.0, {0, 0, 1});
    const auto blocked_sphere = trace({{5.0, 0, -20}, {0, 0, 1}}, {spherical_stop});
    check(blocked_sphere.status == TraceStatus::blocked,
          "the spherical aperture blocks off-axis rays");
  }

  // --- mirrors and interaction budget ------------------------------------
  {
    const Surface first = Surface::plane({0, 0, 0}, {0, 0, 1}, 1.0, infinity, 1.0);
    const Surface second = Surface::plane({0, 0, 1}, {0, 0, -1}, 1.0, infinity, 1.0);
    TraceOptions options;
    options.max_interactions = 5;
    const auto bouncing = trace({{0, 0, 0.5}, {0, 0, 1}}, {first, second}, options);
    check(bouncing.status == TraceStatus::exhausted, "a ray between mirrors is exhausted");
    check(bouncing.hits.size() == 5, "every interaction is recorded");
    check_near(bouncing.optical_path_length, 0.5 + 4.0, 1e-12,
               "the OPL accumulates every bounce");
    for (const auto &hit : bouncing.hits) {
      check(!hit.blocked, "a mirror hit is not a blocking hit");
    }
  }

  // --- rays that start inside a medium ------------------------------------
  {
    TraceOptions options;
    options.initial_index = 1.5;
    const Surface glass_sphere = Surface::sphere({0, 0, 0}, 1.0, 1.5);
    const auto exiting = trace({{0, 0, 0}, {1, 0, 0}}, {glass_sphere}, options);
    check(exiting.status == TraceStatus::escaped && exiting.hits.size() == 1,
          "a ray from the centre exits the sphere once");
    check_near(exiting.hits[0].distance, 1.0, 1e-12, "the exit is at the sphere radius");
    check_near(exiting.optical_path_length, 1.5, 1e-12, "the inside path uses the glass index");
  }

  // --- misses --------------------------------------------------------------
  {
    const Surface plane = Surface::plane({0, 0, 0}, {0, 0, 1});
    const auto parallel = trace({{0, 0, -1}, {0, 1, 0}}, {plane});
    check(parallel.status == TraceStatus::escaped && parallel.hits.empty(),
          "a ray parallel to the plane escapes");
    const auto tangent = trace({{0, 1, -1}, {0, 0, 1}}, {Surface::sphere({0, 0, 0}, 1.0)});
    check(tangent.status == TraceStatus::escaped && tangent.hits.empty(),
          "a ray tangent to the sphere escapes");
    const auto empty = trace({{0, 0, 0}, {0, 0, 1}}, {});
    check(empty.status == TraceStatus::escaped && empty.points.size() == 1,
          "an empty scene lets the ray escape");
  }

  // --- bundles -------------------------------------------------------------
  {
    const std::vector<Ray> rays = {
        {{0.5, 0, -1}, {0, 0, 1}},
        {{1.0, 0, -1}, {0, 0, 1}},
        {{1.5, 0, -1}, {0, 0, 1}},
    };
    const auto bundle = trace_bundle(rays, {thin_lens});
    check(bundle.size() == rays.size(), "one result per ray");
    for (const auto &result : bundle) {
      check(result.hits.size() == 1, "every bundle ray crosses the lens");
    }
  }

  // --- validation errors ---------------------------------------------------
  {
    const Surface good = Surface::plane({0, 0, 0}, {0, 0, 1});
    check_invalid([&] { (void)trace({{0, 0, 0}, {0, 0, 0}}, {good}); },
                  "a zero ray direction is rejected");
    check_invalid([&] {
      (void)trace({{std::numeric_limits<double>::quiet_NaN(), 0, 0}, {0, 0, 1}}, {good});
    }, "a non-finite origin is rejected");
    check_invalid([&] {
      (void)trace({{0, 0, 0}, {0, 0, 1}}, {Surface::plane({0, 0, 0}, {0, 0, 0})});
    }, "a zero plane normal is rejected");
    check_invalid([&] {
      (void)trace({{0, 0, 0}, {0, 0, 1}}, {Surface::sphere({0, 0, 0}, -1.0)});
    }, "a negative sphere radius is rejected");
    check_invalid([&] {
      (void)trace({{0, 0, 0}, {0, 0, 1}}, {Surface::sphere({0, 0, 0}, 0.0)});
    }, "a zero sphere radius is rejected");
    check_invalid([&] {
      (void)trace({{0, 0, 0}, {0, 0, 1}}, {Surface::plane({0, 0, 0}, {0, 0, 1}, 0.0)});
    }, "a zero refractive index is rejected");
    check_invalid([&] {
      (void)trace({{0, 0, 0}, {0, 0, 1}}, {Surface::plane({0, 0, 0}, {0, 0, 1}, 1.0, 0.0)});
    }, "a zero aperture radius is rejected");
    check_invalid([&] {
      (void)trace({{0, 0, 0}, {0, 0, 1}},
                  {Surface::plane({0, 0, 0}, {0, 0, 1}, 1.0, infinity, 1.5)});
    }, "a reflectivity above one is rejected");
    check_invalid([&] {
      (void)trace({{0, 0, 0}, {0, 0, 1}},
                  {Surface::plane({0, 0, 0}, {0, 0, 1}, 1.0, infinity, 0.5)});
    }, "a partial reflectivity is rejected by the sequential tracer");
    check_invalid([&] {
      Surface lens = Surface::sphere({0, 0, 0}, 1.0);
      lens.focal_length = 5.0;
      (void)trace({{0, 0, -2}, {0, 0, 1}}, {lens});
    }, "a focal length on a sphere is rejected");
    check_invalid([&] {
      TraceOptions options;
      options.max_interactions = 0;
      (void)trace({{0, 0, 0}, {0, 0, 1}}, {good}, options);
    }, "a zero interaction budget is rejected");
    check_invalid([&] {
      TraceOptions options;
      options.epsilon = -1.0;
      (void)trace({{0, 0, 0}, {0, 0, 1}}, {good}, options);
    }, "a negative epsilon is rejected");
    check_invalid([&] {
      TraceOptions options;
      options.initial_index = 0.0;
      (void)trace({{0, 0, 0}, {0, 0, 1}}, {good}, options);
    }, "a zero initial index is rejected");

    check_invalid([&] { (void)make_spherical_lens({0, 0, 0}, {0, 0, 0}, 10, 0.1, 1.5); },
                  "a zero lens axis is rejected");
    check_invalid([&] { (void)make_spherical_lens({0, 0, 0}, {0, 0, 1}, -10, 0.1, 1.5); },
                  "a negative lens radius is rejected");
    check_invalid([&] { (void)make_spherical_lens({0, 0, 0}, {0, 0, 1}, 10, 20, 1.5); },
                  "a lens thicker than its diameter is rejected");
  }

  return failures == 0 ? 0 : 1;
}
