// Verification of the VOF interface-capturing prototype.
//
// Case 1 (Zalesak's slotted disk): a disk of radius R = 0.15 centred at
// (0.5, 0.75) of the unit square, with a vertical slot of half-width 0.025 cut
// from its centre to the top, is advected for one full revolution in the
// prescribed rotating, divergence-free field
//
//     u(x, y) = omega (-(y - 0.5), x - 0.5),   omega = 2 pi  (period 1).
//
// The exact cell averages of the indicator function are computed analytically
// (circle-rectangle intersection), the initial field is their projection on
// FE_DGQ<2>(0), and after one revolution the test checks
// - the relative volume error is below 1%,
// - alpha stays in [0,1] everywhere,
// - the L1 shape error decreases with refinement (64^2 and 128^2 cells).
// It also checks that interface compression lowers the L1 error compared with
// plain upwind at the coarse level.
//
// Case 2 (dam-break smoke case): a liquid column (alpha = 1 for x < 0.3) is
// driven by the divergence-free vortex field u = curl(psi e_z) with
// psi = A sin(pi x) sin(pi y) (tangential to the square boundary). Checks: the
// volume is conserved, alpha stays in [0,1] and the column actually deforms.
// A real dam break needs a free-surface flow solve; this only exercises the
// transport in a prescribed incompressible field.
//
// Rejected inputs: wrong finite element, size mismatch, advance() before
// initialize(), an end time in the past and invalid options.

#include <fem/solvers/vof.h>

#include <deal.II/base/geometry_info.h>
#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/vector.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int failures = 0;

void check(const bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

template <typename Function>
void expect_throw(Function &&function, const std::string &needle, const std::string &what) {
  try {
    function();
  } catch (const std::exception &error) {
    const std::string message = error.what();
    if (message.find(needle) == std::string::npos) {
      std::cerr << "FAIL: " << what << ": exception '" << message << "' does not mention '"
                << needle << "'\n";
      ++failures;
    }
    return;
  }
  std::cerr << "FAIL: " << what << ": no exception was thrown\n";
  ++failures;
}

std::string to_string(const double value) {
  std::vector<char> buffer(64);
  const int length = std::snprintf(buffer.data(), buffer.size(), "%.6e", value);
  return std::string(buffer.data(), static_cast<std::size_t>(std::max(length, 0)));
}

constexpr double pi = 3.14159265358979323846;

// --- Exact cell averages of the slotted disk ---------------------------------

// Integral from -R to x of min(sqrt(R^2 - t^2), height)_+ dt: the area of the
// disk left of x and below the horizontal line at `height` (heights measured
// from the centre).
double partial_disk_area(const double x, const double height, const double radius) {
  const double clamped_x = std::clamp(x, -radius, radius);
  const double y = std::clamp(height, 0.0, radius);
  if (y <= 0.0) {
    return 0.0;
  }
  const double chord = std::sqrt(std::max(0.0, radius * radius - clamped_x * clamped_x));
  const double circle_quarter = pi * radius * radius / 4.0;
  const double primitive =
      0.5 * (clamped_x * chord + radius * radius * std::asin(clamped_x / radius)) + circle_quarter;
  if (y >= radius) {
    return primitive;
  }
  const double t1 = -std::sqrt(radius * radius - y * y);
  const double t2 = -t1;
  const double at_t1 = 0.5 * (t1 * y + radius * radius * std::asin(t1 / radius)) + circle_quarter;
  if (clamped_x <= t1) {
    return primitive;
  }
  if (clamped_x <= t2) {
    return at_t1 + y * (clamped_x - t1);
  }
  // Beyond t2 the chord is shorter than the height, so the clipped integral is
  // the full circle integral minus the cap between the chord and the height.
  const double primitive_t2 =
      0.5 * (t2 * y + radius * radius * std::asin(t2 / radius)) + circle_quarter;
  const double at_t2 = at_t1 + y * (t2 - t1);
  return primitive - (primitive_t2 - at_t2);
}

// Area of the disk (centre, radius) inside the axis-aligned rectangle.
double circle_rectangle_area(const dealii::Point<2> &centre, const double radius, const double x0,
                             const double x1, const double y0, const double y1) {
  const auto cumulative = [&](const double x, const double y) {
    return partial_disk_area(x - centre[0], y - centre[1], radius);
  };
  return cumulative(x1, y1) - cumulative(x0, y1) - cumulative(x1, y0) + cumulative(x0, y0);
}

double rectangle_overlap(const double ax0, const double ax1, const double ay0, const double ay1,
                         const double bx0, const double bx1, const double by0, const double by1) {
  const double width = std::min(ax1, bx1) - std::max(ax0, bx0);
  const double height = std::min(ay1, by1) - std::max(ay0, by0);
  if (width <= 0.0 || height <= 0.0) {
    return 0.0;
  }
  return width * height;
}

constexpr double disk_radius = 0.15;
constexpr double slot_half_width = 0.025;
const dealii::Point<2> disk_centre(0.5, 0.75);
const dealii::Point<2> rotation_centre(0.5, 0.5);

// Exact area fraction of the slotted disk in one axis-aligned cell.
template <typename Cell> double slotted_disk_fraction(const Cell &cell) {
  double x0 = std::numeric_limits<double>::max();
  double x1 = std::numeric_limits<double>::lowest();
  double y0 = x0;
  double y1 = x1;
  for (unsigned int v = 0; v < dealii::GeometryInfo<2>::vertices_per_cell; ++v) {
    x0 = std::min(x0, cell->vertex(v)[0]);
    x1 = std::max(x1, cell->vertex(v)[0]);
    y0 = std::min(y0, cell->vertex(v)[1]);
    y1 = std::max(y1, cell->vertex(v)[1]);
  }
  double area = circle_rectangle_area(disk_centre, disk_radius, x0, x1, y0, y1);
  // The slot removes everything above the disk centre within its width.
  const double slot_x0 = disk_centre[0] - slot_half_width;
  const double slot_x1 = disk_centre[0] + slot_half_width;
  const double slot_y0 = disk_centre[1];
  const double slot_y1 = disk_centre[1] + disk_radius;
  const double sx0 = std::max(x0, slot_x0);
  const double sx1 = std::min(x1, slot_x1);
  const double sy0 = std::max(y0, slot_y0);
  const double sy1 = std::min(y1, slot_y1);
  if (sx1 > sx0 && sy1 > sy0) {
    area -= circle_rectangle_area(disk_centre, disk_radius, sx0, sx1, sy0, sy1);
  }
  return area / cell->measure();
}

// --- Fields ------------------------------------------------------------------

dealii::Vector<double> field_from_cell_function(
    const dealii::DoFHandler<2> &dof_handler,
    const std::function<double(const dealii::DoFHandler<2>::active_cell_iterator &)> &fraction) {
  dealii::Vector<double> field(dof_handler.n_dofs());
  std::vector<dealii::types::global_dof_index> local(1);
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    cell->get_dof_indices(local);
    field[local[0]] = fraction(cell);
  }
  return field;
}

dealii::Tensor<1, 2> rotation_velocity(const dealii::Point<2> &point, const double) {
  const double omega = 2.0 * pi;
  return dealii::Tensor<1, 2>(
      {omega * -(point[1] - rotation_centre[1]), omega * (point[0] - rotation_centre[0])});
}

dealii::Tensor<1, 2> vortex_velocity(const dealii::Point<2> &point, const double) {
  const double amplitude = 0.1;
  return dealii::Tensor<1, 2>(
      {amplitude * pi * std::sin(pi * point[0]) * std::cos(pi * point[1]),
       -amplitude * pi * std::cos(pi * point[0]) * std::sin(pi * point[1])});
}

// --- Zalesak's disk ----------------------------------------------------------

struct ZalesakResult {
  double l1 = 0.0;
  double volume_error = 0.0;
  double min_alpha = 0.0;
  double max_alpha = 0.0;
  std::size_t clipped = 0;
  unsigned int steps = 0;
};

ZalesakResult run_zalesak(const unsigned int level, const double compression,
                          const std::string &name) {
  dealii::Triangulation<2> triangulation;
  dealii::GridGenerator::hyper_cube(triangulation, 0.0, 1.0);
  triangulation.refine_global(level);
  const dealii::FE_DGQ<2> fe(0);
  dealii::DoFHandler<2> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);

  const dealii::Vector<double> initial = field_from_cell_function(
      dof_handler, [](const auto &cell) { return slotted_disk_fraction(cell); });

  fem::VofAdvection<2> vof;
  vof.options().compression = compression;
  vof.initialize(dof_handler, initial);
  vof.advance(1.0, rotation_velocity);

  ZalesakResult result;
  const fem::VofAdvection<2>::Diagnostics diagnostics = vof.diagnostics();
  result.volume_error = diagnostics.volume_error;
  result.min_alpha = diagnostics.min_alpha;
  result.max_alpha = diagnostics.max_alpha;
  result.clipped = diagnostics.clipped;
  result.steps = vof.steps();
  const dealii::Vector<double> &alpha = vof.alpha();
  std::vector<dealii::types::global_dof_index> local(1);
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    cell->get_dof_indices(local);
    const double exact = slotted_disk_fraction(cell);
    result.l1 += std::abs(alpha[local[0]] - exact) * cell->measure();
  }

  std::cout << name << ": cells " << triangulation.n_active_cells() << ", steps " << result.steps
            << ", L1 " << to_string(result.l1) << ", volume error "
            << to_string(result.volume_error) << ", alpha in [" << to_string(result.min_alpha)
            << ", " << to_string(result.max_alpha) << "], clipped " << result.clipped << '\n';
  return result;
}

} // namespace

int main() {
  // --- Zalesak's slotted disk ----------------------------------------------
  const ZalesakResult coarse = run_zalesak(6, 2.0, "zalesak 64^2");
  const ZalesakResult fine = run_zalesak(7, 2.0, "zalesak 128^2");

  for (const auto *result : {&coarse, &fine}) {
    check(result->volume_error < 0.01,
          "zalesak: volume error " + to_string(result->volume_error) + " < 1%");
    check(result->min_alpha >= -1e-12 && result->max_alpha <= 1.0 + 1e-12,
          "zalesak: alpha stays in [0,1] (got [" + to_string(result->min_alpha) + ", " +
              to_string(result->max_alpha) + "])");
    check(result->clipped == 0,
          "zalesak: no cell needed clamping (" + std::to_string(result->clipped) + ")");
    check(result->steps > 0, "zalesak: at least one time step");
  }
  check(fine.l1 < coarse.l1, "zalesak: the L1 shape error decreases with refinement (" +
                                 to_string(fine.l1) + " < " + to_string(coarse.l1) + ")");

  // Interface compression must lower the L1 error of the plain upwind scheme.
  const ZalesakResult upwind = run_zalesak(6, 0.0, "zalesak 64^2 upwind");
  check(coarse.l1 < upwind.l1, "zalesak: compression lowers the L1 error (" + to_string(coarse.l1) +
                                   " < " + to_string(upwind.l1) + ")");

  // --- Dam-break smoke case in a divergence-free vortex --------------------
  {
    dealii::Triangulation<2> triangulation;
    dealii::GridGenerator::hyper_cube(triangulation, 0.0, 1.0);
    triangulation.refine_global(6);
    const dealii::FE_DGQ<2> fe(0);
    dealii::DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(fe);

    const dealii::Vector<double> initial =
        field_from_cell_function(dof_handler, [](const auto &cell) {
          double x0 = std::numeric_limits<double>::max();
          double x1 = std::numeric_limits<double>::lowest();
          double y0 = x0;
          double y1 = x1;
          for (unsigned int v = 0; v < dealii::GeometryInfo<2>::vertices_per_cell; ++v) {
            x0 = std::min(x0, cell->vertex(v)[0]);
            x1 = std::max(x1, cell->vertex(v)[0]);
            y0 = std::min(y0, cell->vertex(v)[1]);
            y1 = std::max(y1, cell->vertex(v)[1]);
          }
          return rectangle_overlap(x0, x1, y0, y1, 0.0, 0.3, 0.0, 1.0) / cell->measure();
        });

    fem::VofAdvection<2> vof;
    vof.initialize(dof_handler, initial);
    vof.advance(1.0, vortex_velocity);
    const fem::VofAdvection<2>::Diagnostics diagnostics = vof.diagnostics();
    check(diagnostics.volume_error < 1e-12,
          "dam break: the closed vortex field conserves the volume (" +
              to_string(diagnostics.volume_error) + ")");
    check(diagnostics.min_alpha >= -1e-12 && diagnostics.max_alpha <= 1.0 + 1e-12,
          "dam break: alpha stays in [0,1]");
    check(diagnostics.clipped == 0, "dam break: no cell needed clamping");

    const dealii::Vector<double> &alpha = vof.alpha();
    double deformation = 0.0;
    for (std::size_t dof = 0; dof < alpha.size(); ++dof) {
      deformation = std::max(deformation, std::abs(alpha[dof] - initial[dof]));
    }
    check(deformation > 0.1,
          "dam break: the column deforms (max change " + to_string(deformation) + ")");
    std::cout << "dam break: steps " << vof.steps() << ", volume error "
              << to_string(diagnostics.volume_error) << ", max change " << to_string(deformation)
              << '\n';
  }

  // --- Rejected inputs -----------------------------------------------------
  {
    dealii::Triangulation<2> triangulation;
    dealii::GridGenerator::hyper_cube(triangulation, 0.0, 1.0);
    dealii::DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(dealii::FE_Q<2>(1));
    const dealii::Vector<double> alpha(dof_handler.n_dofs());
    fem::VofAdvection<2> vof;
    expect_throw([&] { vof.initialize(dof_handler, alpha); }, "FE_DGQ", "wrong finite element");
  }
  {
    dealii::Triangulation<2> triangulation;
    dealii::GridGenerator::hyper_cube(triangulation, 0.0, 1.0);
    dealii::DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(dealii::FE_DGQ<2>(0));
    const dealii::Vector<double> alpha(dof_handler.n_dofs() + 1);
    fem::VofAdvection<2> vof;
    expect_throw([&] { vof.initialize(dof_handler, alpha); }, "values", "size mismatch");
  }
  {
    fem::VofAdvection<2> vof;
    expect_throw([&] { vof.advance(1.0, rotation_velocity); }, "initialize",
                 "advance() before initialize()");
  }
  {
    dealii::Triangulation<2> triangulation;
    dealii::GridGenerator::hyper_cube(triangulation, 0.0, 1.0);
    dealii::DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(dealii::FE_DGQ<2>(0));
    const dealii::Vector<double> alpha(dof_handler.n_dofs());
    fem::VofAdvection<2> vof;
    vof.initialize(dof_handler, alpha);
    vof.advance(1.0, rotation_velocity);
    expect_throw([&] { vof.advance(0.5, rotation_velocity); }, "before the current time",
                 "end time in the past");
  }
  {
    dealii::Triangulation<2> triangulation;
    dealii::GridGenerator::hyper_cube(triangulation, 0.0, 1.0);
    dealii::DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(dealii::FE_DGQ<2>(0));
    const dealii::Vector<double> alpha(dof_handler.n_dofs());
    fem::VofAdvection<2> vof;
    vof.initialize(dof_handler, alpha);
    vof.options().cfl = 0.0;
    expect_throw([&] { vof.advance(1.0, rotation_velocity); }, "cfl", "invalid CFL");
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all VOF checks passed\n";
  return 0;
}
