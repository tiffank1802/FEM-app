// Verification of the deal.II FSI backend.
//
// Case: a 2D channel [0, L] x [0, H] with a Stokes flow driven by a parabolic
// inlet and a zero-pressure outlet, sitting on an elastic block
// [0, L] x [-Hs, 0] that is fixed at its bottom and slides vertically along
// its sides (fixed-x). The fluid and solid meshes match node to node on the
// interface y = 0, so the partitioned coupling exchanges the interface
// displacement (solid -> fluid mesh motion) and the fluid traction
// (fluid -> solid) without projection.
//
// The test checks the coupling convergence (iterations, residual, interface
// displacement continuity), the fluid mass conservation (outflow equals the
// inlet flux), the VTU fields, a pinned regression value and the input
// validation.

#include <fem/io/mesh_reader.h>
#include <fem/solvers/fsi.h>

#include <deal.II/grid/tria.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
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

/// A two-block channel mesh on disk plus the boundary ids the solver sees
/// after reading it back, classified by geometry.
struct TwoBlockMesh {
  std::string path;
  std::map<std::string, unsigned int> boundary; // inlet, outlet, top, bottom, solid_left, solid_right
};

/// Writes [0, L] x [-Hs, H] with the fluid block above y = 0 and the solid
/// block below, nx x (ny_fluid + ny_solid) quadrilaterals, in Gmsh MSH 2.2 with
/// distinct physical tags per boundary. Boundary ids are classified by
/// geometry after reading the file back (GridIn may renumber physical tags).
TwoBlockMesh write_two_block_mesh(const std::filesystem::path &path, const unsigned int nx,
                                  const unsigned int ny_fluid, const unsigned int ny_solid,
                                  const double length, const double height_fluid,
                                  const double height_solid) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);

  const unsigned int n_rows = ny_fluid + ny_solid;
  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };
  const auto y = [&](const unsigned int j) {
    if (j <= ny_solid) {
      return -height_solid + height_solid * j / ny_solid;
    }
    return height_fluid * (j - ny_solid) / ny_fluid;
  };

  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n8\n"
         "1 10 \"inlet\"\n"
         "1 11 \"outlet\"\n"
         "1 12 \"top\"\n"
         "1 13 \"bottom\"\n"
         "1 14 \"solid_left\"\n"
         "1 15 \"solid_right\"\n"
         "2 1 \"fluid\"\n"
         "2 2 \"solid\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (n_rows + 1) << '\n';
  for (unsigned int j = 0; j <= n_rows; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << y(j) << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_lines = 2 * nx + 2 * n_rows;
  const unsigned int n_quads = nx * n_rows;
  out << "$Elements\n" << n_lines + n_quads << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 13); // bottom
  }
  for (unsigned int j = 0; j < ny_solid; ++j) {
    line(node(0, j), node(0, j + 1), 14); // solid left
    line(node(nx, j), node(nx, j + 1), 15); // solid right
  }
  for (unsigned int j = ny_solid; j < n_rows; ++j) {
    line(node(0, j), node(0, j + 1), 10); // fluid inlet
    line(node(nx, j), node(nx, j + 1), 11); // fluid outlet
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, n_rows), node(i + 1, n_rows), 12); // top
  }
  for (unsigned int j = 0; j < n_rows; ++j) {
    const unsigned int physical = j < ny_solid ? 2 : 1;
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 " << physical << " 0 " << node(i, j) << ' ' << node(i + 1, j)
          << ' ' << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }

  TwoBlockMesh mesh;
  mesh.path = path.string();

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
      const bool fluid_side = center[1] > 0.0;
      if (std::abs(center[1] - height_fluid) < 1e-12) {
        mesh.boundary["top"] = id;
      } else if (std::abs(center[1] + height_solid) < 1e-12) {
        mesh.boundary["bottom"] = id;
      } else if (std::abs(center[0]) < 1e-12) {
        mesh.boundary[fluid_side ? "inlet" : "solid_left"] = id;
      } else if (std::abs(center[0] - length) < 1e-12) {
        mesh.boundary[fluid_side ? "outlet" : "solid_right"] = id;
      }
    }
  }
  std::set<unsigned int> distinct;
  for (const auto &[side, id] : mesh.boundary) {
    distinct.insert(id);
  }
  if (mesh.boundary.size() != 6 || distinct.size() != 6) {
    throw std::runtime_error("two-block mesh does not have six distinct boundaries");
  }
  return mesh;
}

std::string boundary_name(const TwoBlockMesh &mesh, const std::string &side) {
  return "boundary_" + std::to_string(mesh.boundary.at(side));
}

fem::Study fsi_study(const TwoBlockMesh &mesh, const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::multiphysics;
  study.mesh_path = mesh.path;
  study.materials["fluid"] = "dynamic_viscosity=0.1 Pa s";
  study.materials["solid"] = "E=5000 Pa;nu=0.3;rho=1000 kg/m3";
  study.boundary_conditions[boundary_name(mesh, "inlet")] = "inlet=1";
  study.boundary_conditions[boundary_name(mesh, "outlet")] = "outlet";
  study.boundary_conditions[boundary_name(mesh, "top")] = "wall";
  study.boundary_conditions[boundary_name(mesh, "bottom")] = "fixed";
  study.boundary_conditions[boundary_name(mesh, "solid_left")] = "fixed-x";
  study.boundary_conditions[boundary_name(mesh, "solid_right")] = "fixed-x";
  study.solver_parameters["tolerance"] = "1e-9";
  study.solver_parameters["max_coupling_iterations"] = "50";
  study.solver_parameters["output"] = output.string();
  return study;
}

} // namespace

int main() {
  const std::filesystem::path temp = std::filesystem::temp_directory_path();
  const double length = 4.0;
  const double height_fluid = 1.0;
  const double height_solid = 0.5;
  const double inlet_peak = 1.0;

  const TwoBlockMesh mesh = write_two_block_mesh(temp / "fem_test_fsi.msh", 8, 2, 2, length,
                                                 height_fluid, height_solid);
  const std::filesystem::path output = temp / "fem_test_fsi.vtu";
  const std::filesystem::path solid_output = temp / "fem_test_fsi_solid.vtu";

  fem::Study study = fsi_study(mesh, output);

  fem::FluidStructureInteraction<2> solver;
  check(solver.info().id == "dealii-fsi", "backend id");
  check(solver.info().engine == "dealii", "backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, "execution model");
  check(solver.info().supports(fem::ModuleId::multiphysics), "supports multiphysics");
  check(!solver.info().supports(fem::ModuleId::cfd), "multiphysics only");
  check(solver.status() == "idle", "initial status is idle");

  solver.prepare(study);
  check(solver.status() == "prepared", "status after prepare");
  solver.run();
  check(solver.status() == "solved", "status after run");

  // Coupling: at least two sub-iterations for a loaded case, converged below
  // the tolerance. The residual is the relative interface increment, i.e. the
  // interface displacement continuity error between the solid and the fluid.
  check(solver.coupling_iterations() >= 2, "coupling took at least two iterations");
  check(solver.coupling_iterations() <= 50, "coupling stayed below the iteration cap");
  check(solver.coupling_residual() <= 1e-9,
        "coupling residual " + to_string(solver.coupling_residual()) + " is below the tolerance");

  // The pressure pushes the elastic bottom down: a positive interface
  // displacement. Regression value.
  check(solver.interface_displacement() > 0.0, "interface displacement is positive");
  const double expected_interface_displacement = 1.0968590123113677e-4; // pinned regression
  check(std::abs(solver.interface_displacement() - expected_interface_displacement) <=
            1e-4 * expected_interface_displacement,
        "interface displacement " + to_string(solver.interface_displacement()) +
            " matches the regression value " + to_string(expected_interface_displacement));

  // Mass conservation of the fluid: net outflow equals the inlet flux
  // integral 4 s (1 - s) over the height, i.e. 2/3 * peak * H, within the
  // discretization error of the coarse mesh.
  const double exact_flux = 2.0 / 3.0 * inlet_peak * height_fluid;
  check(std::abs(solver.outflow() - exact_flux) <= 1e-3 * exact_flux,
        "outflow " + to_string(solver.outflow()) + " matches the inlet flux " +
            to_string(exact_flux));

  check(solver.fluid_velocity_l2_norm() > 0.0, "fluid velocity norm is positive");
  check(solver.solid_strain_energy() > 0.0, "solid strain energy is positive");
  check(solver.output_path() == output.string(), "backend reports the fluid VTU path");
  check(solver.solid_output_path() == solid_output.string(),
        "backend reports the solid VTU path");

  check(std::filesystem::exists(output), "fluid VTU file exists");
  const std::string fluid_vtu = read_file(output);
  check(fluid_vtu.find("velocity") != std::string::npos, "fluid VTU has the velocity field");
  check(fluid_vtu.find("pressure") != std::string::npos, "fluid VTU has the pressure field");
  check(fluid_vtu.find("velocity_magnitude") != std::string::npos,
        "fluid VTU has the velocity magnitude field");
  check(std::filesystem::exists(solid_output), "solid VTU file exists");
  const std::string solid_vtu = read_file(solid_output);
  check(solid_vtu.find("displacement") != std::string::npos,
        "solid VTU has the displacement field");

  std::cout << "fsi: coupling iterations " << solver.coupling_iterations()
            << ", residual " << solver.coupling_residual() << ", interface displacement "
            << solver.interface_displacement() << ", outflow " << solver.outflow()
            << ", fluid |u| " << solver.fluid_velocity_l2_norm() << ", solid energy "
            << solver.solid_strain_energy() << '\n';

  // --- Fixed relaxation converges to the same equilibrium. ----------------
  {
    fem::Study fixed = study;
    fixed.solver_parameters["relaxation"] = "fixed";
    fixed.solver_parameters["relaxation_factor"] = "0.7";
    fixed.solver_parameters["output"] = (temp / "fem_test_fsi_fixed.vtu").string();

    fem::FluidStructureInteraction<2> backend;
    backend.prepare(fixed);
    backend.run();
    check(backend.coupling_iterations() >= 2, "fixed relaxation iterates");
    check(backend.coupling_residual() <= 1e-9, "fixed relaxation converges");
    check(std::abs(backend.interface_displacement() - solver.interface_displacement()) <=
              1e-6 * solver.interface_displacement(),
          "fixed relaxation reaches the same interface displacement as Aitken");
  }

  // --- No flow, no load: the solid does not move and the coupling converges
  // in one sub-iteration. -------------------------------------------------
  {
    fem::Study unloaded = study;
    unloaded.boundary_conditions[boundary_name(mesh, "inlet")] = "wall";
    unloaded.solver_parameters["output"] = (temp / "fem_test_fsi_unloaded.vtu").string();

    fem::FluidStructureInteraction<2> backend;
    backend.prepare(unloaded);
    backend.run();
    check(backend.coupling_iterations() == 1, "unloaded coupling converges in one iteration");
    check(backend.interface_displacement() < 1e-14, "unloaded interface does not move");
    check(backend.outflow() == 0.0, "unloaded outflow is zero");
  }

  // --- Non-convergence is reported. ---------------------------------------
  {
    fem::Study capped = study;
    capped.solver_parameters["max_coupling_iterations"] = "1";
    capped.solver_parameters["tolerance"] = "1e-12";
    capped.solver_parameters["output"] = (temp / "fem_test_fsi_capped.vtu").string();
    expect_throw(
        [&] {
          fem::FluidStructureInteraction<2> backend;
          backend.prepare(capped);
          backend.run();
        },
        "converge", "coupling iteration cap");
  }

  // --- Rejected inputs -----------------------------------------------------
  {
    fem::Study broken = study;
    broken.materials.erase("fluid");
    expect_throw(
        [&] {
          fem::FluidStructureInteraction<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "fluid", "missing fluid material");
  }
  {
    fem::Study broken = study;
    broken.materials.erase("solid");
    expect_throw(
        [&] {
          fem::FluidStructureInteraction<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "solid", "missing solid material");
  }
  {
    fem::Study broken = study;
    broken.materials["fluid"] = "density=1000";
    expect_throw(
        [&] {
          fem::FluidStructureInteraction<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown property", "unknown fluid property");
  }
  {
    fem::Study broken = study;
    broken.boundary_conditions[boundary_name(mesh, "inlet")] = "fixed-y";
    expect_throw(
        [&] {
          fem::FluidStructureInteraction<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "fluid boundary", "solid condition on a fluid boundary");
  }
  {
    fem::Study broken = study;
    broken.boundary_conditions["does_not_exist"] = "wall";
    expect_throw(
        [&] {
          fem::FluidStructureInteraction<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown boundary", "unknown boundary name");
  }
  {
    fem::Study broken = study;
    broken.module = fem::ModuleId::cfd;
    expect_throw(
        [&] {
          fem::FluidStructureInteraction<2> backend;
          backend.prepare(broken);
        },
        "does not support module", "module mismatch");
  }
  {
    fem::FluidStructureInteraction<2> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all FSI checks passed\n";
  return 0;
}
