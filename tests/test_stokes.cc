// Verification of the deal.II Stokes backend.
//
// Benchmark: 2D Poiseuille flow in a channel [0, L] x [0, H] driven by a
// constant body force f, with no-slip walls and the exact fully developed
// velocity profile imposed at the inlet, plus a zero-pressure outlet. The
// exact solution is
//
//   u_x(y) = f / (2 mu) y (H - y),   u_y = 0,   p = 0,
//
// which is polynomial (quadratic velocity, constant pressure) and therefore
// represented exactly by Taylor-Hood Q2/Q1 (and P2/P1) elements: the discrete
// solution must match the exact one to solver precision on every refinement.
// The test checks the L2 velocity error (recomputing it from the solution
// vector on a rebuilt DoFHandler), the pressure and discrete divergence
// norms, and the outflow (mass conservation). It also solves a no-flow
// regression case and exercises the input validation.

#include <fem/io/mesh_reader.h>
#include <fem/solvers/stokes.h>

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/vector.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <set>
#include <sstream>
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
  std::ostringstream stream;
  stream.precision(17);
  stream << value;
  return stream.str();
}

std::string read_file(const std::filesystem::path &path) {
  std::ifstream input(path);
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

/// A channel mesh on disk plus the boundary ids the solver will see after
/// reading the file back, classified by geometry.
struct ChannelMesh {
  std::string path;
  std::map<std::string, unsigned int> boundary; // "left", "right", "bottom", "top"
  bool simplex = false;
};

/// Writes a [0, L] x [0, H] channel with nx x ny cells, as quadrilaterals or
/// triangles, in Gmsh MSH 2.2 with named boundaries (1 = left, 2 = right,
/// 3 = bottom, 4 = top, 5 = domain). GridOut's MSH 1.0 output loses boundary
/// ids, so the file is written by hand like in the structural verification
/// test. The ids are then classified by geometry after reading the file back.
ChannelMesh write_channel_mesh(const std::filesystem::path &path, const unsigned int nx,
                               const unsigned int ny, const double length, const double height,
                               const bool simplex) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);
  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };

  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n5\n"
         "1 1 \"left\"\n"
         "1 2 \"right\"\n"
         "1 3 \"bottom\"\n"
         "1 4 \"top\"\n"
         "2 5 \"domain\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << height * j / ny << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_cells = nx * ny * (simplex ? 2U : 1U);
  const unsigned int n_lines = 2 * nx + 2 * ny;
  out << "$Elements\n" << n_cells + n_lines << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 3); // bottom
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, ny), node(i + 1, ny), 4); // top
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(node(0, j), node(0, j + 1), 1); // left
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(node(nx, j), node(nx, j + 1), 2); // right
  }

  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      const unsigned int a = node(i, j);
      const unsigned int b = node(i + 1, j);
      const unsigned int c = node(i + 1, j + 1);
      const unsigned int d = node(i, j + 1);
      if (simplex) {
        out << element++ << " 2 2 5 0 " << a << ' ' << b << ' ' << c << '\n';
        out << element++ << " 2 2 5 0 " << a << ' ' << c << ' ' << d << '\n';
      } else {
        out << element++ << " 3 2 5 0 " << a << ' ' << b << ' ' << c << ' ' << d << '\n';
      }
    }
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }

  ChannelMesh mesh;
  mesh.path = path.string();
  mesh.simplex = simplex;

  dealii::Triangulation<2> read_back;
  fem::MeshReader<2> reader(read_back);
  reader.read(mesh.path);
  for (const auto &cell : read_back.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary()) {
        continue;
      }
      const dealii::Point<2> center = cell->face(face)->center();
      const unsigned int id = static_cast<unsigned int>(cell->face(face)->boundary_id());
      if (std::abs(center[0]) < 1e-12) {
        mesh.boundary["left"] = id;
      } else if (std::abs(center[0] - length) < 1e-12) {
        mesh.boundary["right"] = id;
      } else if (std::abs(center[1]) < 1e-12) {
        mesh.boundary["bottom"] = id;
      } else if (std::abs(center[1] - height) < 1e-12) {
        mesh.boundary["top"] = id;
      }
    }
  }
  std::set<unsigned int> distinct;
  for (const auto &[side, id] : mesh.boundary) {
    distinct.insert(id);
  }
  if (mesh.boundary.size() != 4 || distinct.size() != 4) {
    throw std::runtime_error("channel mesh does not have four distinct boundaries");
  }
  return mesh;
}

std::string boundary_name(const ChannelMesh &mesh, const std::string &side) {
  return "boundary_" + std::to_string(mesh.boundary.at(side));
}

/// Study of the body-force-driven Poiseuille benchmark: exact parabolic
/// inflow on the left, zero-pressure outlet on the right, no-slip walls.
fem::Study poiseuille_study(const ChannelMesh &mesh, const double viscosity,
                            const double body_force, const double peak,
                            const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::cfd;
  study.mesh_path = mesh.path;
  study.materials["domain"] = "dynamic_viscosity=" + to_string(viscosity) + " Pa s";
  study.boundary_conditions[boundary_name(mesh, "left")] = "inlet=" + to_string(peak);
  study.boundary_conditions[boundary_name(mesh, "right")] = "outlet";
  study.boundary_conditions[boundary_name(mesh, "bottom")] = "wall";
  study.boundary_conditions[boundary_name(mesh, "top")] = "no_slip";
  study.solver_parameters["degree"] = "2";
  study.solver_parameters["body_force"] = to_string(body_force) + ",0";
  study.solver_parameters["output"] = output.string();
  return study;
}

/// L2 error of the discrete velocity against u_x(y) = f/(2 mu) y (H - y),
/// u_y = 0. Rebuilds the DoFHandler the solver used (same mesh file, same
/// Taylor-Hood element) so the solution vector can be post-processed.
double velocity_l2_error(const ChannelMesh &mesh, const std::vector<double> &solution,
                         const unsigned int degree, const double viscosity, const double body_force,
                         const double height) {
  dealii::Triangulation<2> triangulation;
  fem::MeshReader<2> reader(triangulation);
  reader.read(mesh.path);

  std::unique_ptr<dealii::FiniteElement<2>> velocity_fe;
  std::unique_ptr<dealii::FiniteElement<2>> pressure_fe;
  std::unique_ptr<dealii::Quadrature<2>> quadrature;
  std::unique_ptr<dealii::Mapping<2>> mapping;
  if (mesh.simplex) {
    velocity_fe = std::make_unique<dealii::FE_SimplexP<2>>(degree);
    pressure_fe = std::make_unique<dealii::FE_SimplexP<2>>(degree - 1);
    quadrature = std::make_unique<dealii::QGaussSimplex<2>>(degree + 1);
    mapping = std::make_unique<dealii::MappingFE<2>>(dealii::FE_SimplexP<2>(1));
  } else {
    velocity_fe = std::make_unique<dealii::FE_Q<2>>(degree);
    pressure_fe = std::make_unique<dealii::FE_Q<2>>(degree - 1);
    quadrature = std::make_unique<dealii::QGauss<2>>(degree + 1);
    mapping = std::make_unique<dealii::MappingQ<2>>(1);
  }
  const dealii::FESystem<2> fe(*velocity_fe, 2, *pressure_fe, 1);

  dealii::DoFHandler<2> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);
  if (dof_handler.n_dofs() != solution.size()) {
    throw std::runtime_error("solution vector does not match the rebuilt DoFHandler (" +
                             std::to_string(solution.size()) + " vs " +
                             std::to_string(dof_handler.n_dofs()) + ")");
  }

  dealii::Vector<double> discrete(solution.size());
  std::copy(solution.begin(), solution.end(), discrete.begin());

  dealii::FEValues<2> fe_values(*mapping, fe, *quadrature,
                                dealii::update_values | dealii::update_quadrature_points |
                                    dealii::update_JxW_values);
  const dealii::FEValuesExtractors::Vector velocity(0);
  std::vector<dealii::Tensor<1, 2>> velocity_values(fe_values.n_quadrature_points);

  double square = 0.0;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    fe_values.reinit(cell);
    fe_values[velocity].get_function_values(discrete, velocity_values);
    for (unsigned int q = 0; q < velocity_values.size(); ++q) {
      const double y = fe_values.quadrature_point(q)[1];
      const double exact = body_force / (2.0 * viscosity) * y * (height - y);
      const double difference_x = velocity_values[q][0] - exact;
      const double difference_y = velocity_values[q][1];
      square += (difference_x * difference_x + difference_y * difference_y) * fe_values.JxW(q);
    }
  }
  return std::sqrt(square);
}

/// Runs the Poiseuille benchmark on @p mesh and checks the solution.
void check_poiseuille(const std::string &name, const ChannelMesh &mesh, const unsigned int degree,
                      const double viscosity, const double body_force, const double length,
                      const double height, const std::filesystem::path &output) {
  const double peak = body_force * height * height / (8.0 * viscosity);
  const fem::Study study = poiseuille_study(mesh, viscosity, body_force, peak, output);

  fem::Stokes<2> solver;
  check(solver.info().id == "dealii-stokes", name + ": backend id");
  check(solver.info().engine == "dealii", name + ": backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, name + ": execution model");
  check(solver.info().supports(fem::ModuleId::cfd), name + ": supports cfd");
  check(!solver.info().supports(fem::ModuleId::thermal), name + ": cfd only");
  check(solver.status() == "idle", name + ": initial status is idle");

  solver.prepare(study);
  check(solver.status() == "prepared", name + ": status after prepare");
  solver.run();
  check(solver.status() == "solved", name + ": status after run");

  check(std::abs(solver.viscosity() - viscosity) < 1e-15, name + ": viscosity is read");
  check(solver.n_dofs() == solver.solution().size(), name + ": solution size matches n_dofs()");

  const double exact_flux = body_force / (2.0 * viscosity) * height * height * height / 6.0;
  const double exact_norm =
      std::sqrt(length * (body_force / (2.0 * viscosity)) * (body_force / (2.0 * viscosity)) *
                height * height * height * height * height / 30.0);

  check(std::abs(solver.outflow() - exact_flux) <= 1e-9 * exact_flux,
        name + ": outflow " + to_string(solver.outflow()) + " matches the exact flux " +
            to_string(exact_flux));
  check(std::abs(solver.velocity_l2_norm() - exact_norm) <= 1e-9 * exact_norm,
        name + ": velocity L2 norm " + to_string(solver.velocity_l2_norm()) +
            " matches the exact norm " + to_string(exact_norm));
  check(solver.pressure_l2_norm() < 1e-8,
        name + ": pressure is zero (L2 norm " + to_string(solver.pressure_l2_norm()) + ")");
  check(solver.divergence_l2_norm() < 1e-8, name + ": discrete divergence vanishes (L2 norm " +
                                                to_string(solver.divergence_l2_norm()) + ")");

  const double error =
      velocity_l2_error(mesh, solver.solution(), degree, viscosity, body_force, height);
  check(error <= 1e-9 * exact_norm,
        name + ": L2 velocity error " + to_string(error) + " is at solver precision");
  std::cout << name << ": L2 velocity error " << error << ", divergence "
            << solver.divergence_l2_norm() << ", pressure " << solver.pressure_l2_norm()
            << ", outflow " << solver.outflow() << '\n';

  check(std::filesystem::exists(output), name + ": VTU file exists");
  const std::string vtu = read_file(output);
  check(vtu.find("velocity") != std::string::npos, name + ": VTU has the velocity field");
  check(vtu.find("pressure") != std::string::npos, name + ": VTU has the pressure field");
  check(vtu.find("velocity_magnitude") != std::string::npos,
        name + ": VTU has the velocity magnitude field");
}

} // namespace

int main() {
  const std::filesystem::path temp = std::filesystem::temp_directory_path();
  const double length = 4.0;
  const double height = 1.0;
  const double viscosity = 0.1;
  const double body_force = 1.0;

  // --- Poiseuille benchmark, two refinements, quad and simplex meshes ------
  const ChannelMesh coarse =
      write_channel_mesh(temp / "fem_test_stokes_coarse.msh", 8, 2, length, height, false);
  check_poiseuille("poiseuille quad coarse", coarse, 2, viscosity, body_force, length, height,
                   temp / "fem_test_stokes_coarse.vtu");

  const ChannelMesh fine =
      write_channel_mesh(temp / "fem_test_stokes_fine.msh", 16, 4, length, height, false);
  check_poiseuille("poiseuille quad fine", fine, 2, viscosity, body_force, length, height,
                   temp / "fem_test_stokes_fine.vtu");

  const ChannelMesh simplex =
      write_channel_mesh(temp / "fem_test_stokes_simplex.msh", 8, 2, length, height, true);
  check_poiseuille("poiseuille simplex", simplex, 2, viscosity, body_force, length, height,
                   temp / "fem_test_stokes_simplex.vtu");

  // --- No-flow regression: walls all around, no body force -----------------
  {
    fem::Study study;
    study.module = fem::ModuleId::cfd;
    study.mesh_path = coarse.path;
    study.materials["domain"] = "mu=0.1";
    study.solver_parameters["output"] = (temp / "fem_test_stokes_noflow.vtu").string();

    fem::Stokes<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "no-flow: status after run");
    check(solver.velocity_l2_norm() < 1e-12, "no-flow: velocity is zero");
    check(solver.pressure_l2_norm() < 1e-10, "no-flow: pressure is zero");
    check(solver.divergence_l2_norm() < 1e-12, "no-flow: divergence is zero");

    // `mu=` is an alias of dynamic_viscosity.
    check(std::abs(solver.viscosity() - 0.1) < 1e-15, "no-flow: mu alias is accepted");
  }

  // --- Rejected inputs -----------------------------------------------------
  {
    fem::Study broken =
        poiseuille_study(coarse, viscosity, body_force, 1.25, temp / "fem_test_stokes_broken.vtu");
    broken.materials.clear();
    broken.materials["steel"] = "dynamic_viscosity=0.1";
    expect_throw(
        [&] {
          fem::Stokes<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "domain", "missing domain material");
  }
  {
    fem::Study broken =
        poiseuille_study(coarse, viscosity, body_force, 1.25, temp / "fem_test_stokes_broken.vtu");
    broken.materials["domain"] = "density=1000";
    expect_throw(
        [&] {
          fem::Stokes<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown property", "unknown material property");
  }
  {
    fem::Study broken =
        poiseuille_study(coarse, viscosity, body_force, 1.25, temp / "fem_test_stokes_broken.vtu");
    broken.materials["domain"] = "dynamic_viscosity=0";
    expect_throw(
        [&] {
          fem::Stokes<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "positive", "non-positive viscosity");
  }
  {
    fem::Study broken =
        poiseuille_study(coarse, viscosity, body_force, 1.25, temp / "fem_test_stokes_broken.vtu");
    broken.solver_parameters["degree"] = "1";
    expect_throw(
        [&] {
          fem::Stokes<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "at least 2", "degree below Taylor-Hood");
  }
  {
    fem::Study broken =
        poiseuille_study(coarse, viscosity, body_force, 1.25, temp / "fem_test_stokes_broken.vtu");
    broken.solver_parameters["body_force"] = "1,0,0";
    expect_throw(
        [&] {
          fem::Stokes<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "body_force", "too many body force components");
  }
  {
    fem::Study broken =
        poiseuille_study(coarse, viscosity, body_force, 1.25, temp / "fem_test_stokes_broken.vtu");
    broken.boundary_conditions["boundary_99"] = "wall";
    expect_throw(
        [&] {
          fem::Stokes<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown boundary", "unknown boundary name");
  }
  {
    fem::Study broken =
        poiseuille_study(coarse, viscosity, body_force, 1.25, temp / "fem_test_stokes_broken.vtu");
    broken.boundary_conditions[boundary_name(coarse, "top")] = "teleport";
    expect_throw(
        [&] {
          fem::Stokes<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unsupported condition", "unknown boundary condition");
  }
  {
    fem::Study broken =
        poiseuille_study(coarse, viscosity, body_force, 1.25, temp / "fem_test_stokes_broken.vtu");
    broken.module = fem::ModuleId::thermal;
    expect_throw(
        [&] {
          fem::Stokes<2> backend;
          backend.prepare(broken);
        },
        "does not support module", "module mismatch");
  }
  {
    fem::Stokes<2> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all Stokes checks passed\n";
  return 0;
}
