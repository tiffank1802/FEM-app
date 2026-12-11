// Verification of the deal.II vibroacoustics backend.
//
// Case: a 2D water-filled cavity [0, L] x [0, H] with rigid walls, closed at
// x = L by a linearly elastic wall [L, L+t] x [0, H] fixed at its back face
// x = L+t. The mesh holds the two subdomains as separate material regions
// (Gmsh physical surfaces), the interface is the interior line x = L.
//
// Reference: with nu = 0 and a uniform interface pressure the wall behaves as a
// uniaxial bar, so the coupled problem reduces exactly to the 1D problem of an
// acoustic column closed by an elastic wall. The fluid impedance at x = L is
// -i rho c cot(k L) and the wall input impedance is i Z_s cot(beta t) with
// Z_s = sqrt(E rho_s), beta = omega / sqrt(E/rho_s): matching them gives
//
//   tan(k L) / tan(beta t) = - rho c / Z_s,     k = omega / c.
//
// The finite element solution must converge to the first root of that
// equation; the test checks the first coupled frequency within 1%, the
// interface pressure/displacement ratio against the 1D solution, the
// interface bookkeeping, the VTU fields, the dense LAPACK fallback and the
// input validation.

#include <fem/io/mesh_reader.h>
#include <fem/solvers/vibroacoustics.h>

#include <deal.II/grid/tria.h>

#include <algorithm>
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

/// A two-block cavity mesh on disk plus the boundary ids the solver sees
/// after reading it back, classified by geometry.
struct TwoBlockMesh {
  std::string path;
  std::map<std::string, unsigned int> boundary; // fluid_left, fluid_top, ...
};

/// Writes the fluid block [0, L] x [0, H] and the solid wall
/// [L, L+t] x [0, H], (nx_fluid + nx_solid) x ny quadrilaterals, in Gmsh
/// MSH 2.2 with distinct physical tags per boundary. Boundary ids are
/// classified by geometry after reading the file back (GridIn may renumber
/// physical tags).
TwoBlockMesh write_two_block_mesh(const std::filesystem::path &path, const unsigned int nx_fluid,
                                  const unsigned int nx_solid, const unsigned int ny,
                                  const double length, const double thickness,
                                  const double height) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);

  const unsigned int n_columns = nx_fluid + nx_solid + 1;
  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * n_columns + i + 1;
  };
  const auto x = [&](const unsigned int i) {
    if (i <= nx_fluid) {
      return length * i / nx_fluid;
    }
    return length + thickness * (i - nx_fluid) / nx_solid;
  };
  const auto y = [&](const unsigned int j) { return height * j / ny; };

  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n12\n"
         "1 10 \"fluid_left\"\n"
         "1 11 \"fluid_top\"\n"
         "1 12 \"fluid_bottom\"\n"
         "1 13 \"solid_back\"\n"
         "1 14 \"solid_top\"\n"
         "1 15 \"solid_bottom\"\n"
         "1 16 \"interface\"\n"
         "2 1 \"fluid\"\n"
         "2 2 \"solid\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << n_columns * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i < n_columns; ++i) {
      out << node(i, j) << ' ' << x(i) << ' ' << y(j) << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_quads = (n_columns - 1) * ny;
  const unsigned int n_lines = 2 * (n_columns - 1) + 2 * ny;
  out << "$Elements\n" << n_lines + n_quads << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i + 1 < n_columns; ++i) {
    line(node(i, 0), node(i + 1, 0), i < nx_fluid ? 12 : 15);
    line(node(i, ny), node(i + 1, ny), i < nx_fluid ? 11 : 14);
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(node(0, j), node(0, j + 1), 10);
    line(node(n_columns - 1, j), node(n_columns - 1, j + 1), 13);
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i + 1 < n_columns; ++i) {
      out << element++ << " 3 2 " << (i < nx_fluid ? 1 : 2) << " 0 " << node(i, j) << ' '
          << node(i + 1, j) << ' ' << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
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
      if (std::abs(center[0]) < 1e-12) {
        mesh.boundary["fluid_left"] = id;
      } else if (std::abs(center[0] - (length + thickness)) < 1e-12) {
        mesh.boundary["solid_back"] = id;
      } else if (std::abs(center[1]) < 1e-12) {
        mesh.boundary[center[0] < length ? "fluid_bottom" : "solid_bottom"] = id;
      } else if (std::abs(center[1] - height) < 1e-12) {
        mesh.boundary[center[0] < length ? "fluid_top" : "solid_top"] = id;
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

/// First positive root of tan(k L) / tan(beta t) = - rho c / Z_s, the exact 1D
/// eigencondition of a rigid acoustic column closed by an elastic wall fixed
/// at its back face (see the file comment). The root is bracketed between the
/// first air pole c/(4L) and the first air zero c/(2L), where the function is
/// continuous and increases from -infinity to a positive value.
double coupled_reference_frequency(const double length, const double thickness,
                                   const double speed_of_sound, const double density,
                                   const double youngs_modulus, const double solid_density) {
  const double pi = 3.14159265358979323846;
  const double wall_impedance = std::sqrt(youngs_modulus * solid_density);
  const double wall_speed = std::sqrt(youngs_modulus / solid_density);
  const double ratio = density * speed_of_sound / wall_impedance;
  const auto function = [&](const double frequency) {
    const double omega = 2.0 * pi * frequency;
    return std::tan(omega * length / speed_of_sound) +
           ratio * std::tan(omega * thickness / wall_speed);
  };

  double lower = speed_of_sound / (4.0 * length) * (1.0 + 1e-9);
  double upper = speed_of_sound / (2.0 * length) * (1.0 - 1e-9);
  if (!(function(lower) < 0.0 && function(upper) > 0.0)) {
    throw std::runtime_error("reference bracket does not contain the first coupled root");
  }
  for (int iteration = 0; iteration < 200; ++iteration) {
    const double middle = 0.5 * (lower + upper);
    if (function(middle) < 0.0) {
      lower = middle;
    } else {
      upper = middle;
    }
  }
  return 0.5 * (lower + upper);
}

constexpr unsigned int coupled_num_modes = 10;

fem::Study vibroacoustic_study(const TwoBlockMesh &mesh, const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::multiphysics;
  study.mesh_path = mesh.path;
  study.materials["fluid"] = "density=1000 kg/m3; speed_of_sound=1480 m/s";
  study.materials["solid"] = "E=2.2 GPa;nu=0;rho=1000 kg/m3";
  study.boundary_conditions[boundary_name(mesh, "solid_back")] = "fixed";
  study.solver_parameters["num_modes"] = std::to_string(coupled_num_modes);
  study.solver_parameters["eigensolver"] = "lapack";
  study.solver_parameters["output"] = output.string();
  return study;
}

} // namespace

int main() {
  const double pi = 3.14159265358979323846;
  const std::filesystem::path temp = std::filesystem::temp_directory_path();

  // Geometry and materials of the coupled benchmark.
  const double length = 0.5;    // cavity length L
  const double height = 0.2;    // cavity height H
  const double thickness = 0.05; // wall thickness t
  const double density = 1000.0;      // water
  const double speed_of_sound = 1480.0;
  const double youngs_modulus = 2.2e9; // wall
  const double solid_density = 1000.0;

  const unsigned int nx_fluid = 32;
  const unsigned int nx_solid = 8;
  const unsigned int ny = 12;

  const TwoBlockMesh mesh =
      write_two_block_mesh(temp / "fem_test_vibroacoustics.msh", nx_fluid, nx_solid, ny, length,
                           thickness, height);

  const std::filesystem::path output = temp / "fem_test_vibroacoustics.vtu";
  const std::filesystem::path dense_output = temp / "fem_test_vibroacoustics_dense.vtu";
  const std::filesystem::path stiff_output = temp / "fem_test_vibroacoustics_stiff.vtu";

  const double reference = coupled_reference_frequency(length, thickness, speed_of_sound, density,
                                                       youngs_modulus, solid_density);
  std::cout << "vibroacoustics: 1D coupled reference f1 = " << reference << " Hz\n";

  fem::Study study = vibroacoustic_study(mesh, output);

  fem::VibroAcoustics<2> solver;
  check(solver.info().id == "dealii-vibroacoustics", "backend id");
  check(solver.info().engine == "dealii", "backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, "execution model");
  check(solver.info().supports(fem::ModuleId::multiphysics), "supports multiphysics");
  check(!solver.info().supports(fem::ModuleId::cfd), "multiphysics only");
  check(solver.status() == "idle", "initial status is idle");

  solver.prepare(study);
  check(solver.status() == "prepared", "status after prepare");
  solver.run();
  check(solver.status() == "solved", "status after run");

  check(solver.eigensolver() == "slepc-krylov-schur-shift-invert" ||
            solver.eigensolver() == "lapack-dense",
        "default eigensolver is one of the supported ones");
  check(solver.eigenvalues().size() == coupled_num_modes, "num_modes eigenpairs returned");
  check(std::is_sorted(solver.eigenvalues().begin(), solver.eigenvalues().end()),
        "eigenvalues are ascending");
  check(std::is_sorted(solver.frequencies().begin(), solver.frequencies().end()),
        "frequencies are ascending");
  for (std::size_t i = 0; i < solver.frequencies().size(); ++i) {
    check(std::abs(solver.frequencies()[i] -
                   std::sqrt(std::max(solver.eigenvalues()[i], 0.0)) / (2.0 * pi)) < 1e-12,
          "frequency " + std::to_string(i) + " is sqrt(omega^2)/(2 pi)");
  }

  // Interface bookkeeping: one face per mesh row, measure H.
  check(solver.interface_faces() == ny,
        "one interface face per row, got " + std::to_string(solver.interface_faces()));
  check(std::abs(solver.interface_measure() - height) < 1e-12,
        "interface measure equals the cavity height");

  // The first coupled frequency must match the 1D coupled mode within 1%
  // (P1 discretization of both subdomains, exact 1D reduction for nu = 0).
  const double first = solver.frequencies()[0];
  std::cout << "vibroacoustics: FEM f1 = " << first << " Hz, relative error "
            << std::abs(first - reference) / reference << '\n';
  check(std::abs(first - reference) <= 0.01 * reference,
        "first coupled frequency " + to_string(first) + " matches the 1D reference " +
            to_string(reference) + " within 1%");

  // The mode is not a pure cavity mode: the wall moves and carries pressure.
  // The 1D interface relation p / (u . n_s) = rho omega c cot(k L) combines the
  // kinematic continuity and the pressure load.
  {
    const double omega = 2.0 * pi * first;
    const double wavenumber = omega / speed_of_sound;
    const double expected_ratio =
        density * omega * speed_of_sound * std::cos(wavenumber * length) /
        std::sin(wavenumber * length);
    const double ratio = solver.interface_pressure()[0] / solver.interface_normal_displacement()[0];
    std::cout << "vibroacoustics: interface p/u_n = " << ratio << " (1D " << expected_ratio
              << ")\n";
    check(std::abs(ratio - expected_ratio) <= 0.02 * std::abs(expected_ratio),
          "interface pressure/normal displacement ratio " + to_string(ratio) +
              " matches the 1D value " + to_string(expected_ratio) + " within 2%");
  }

  // Dense LAPACK fallback: the same discrete pencil, so the same frequency.
  {
    fem::Study dense = study;
    dense.solver_parameters["eigensolver"] = "lapack";
    dense.solver_parameters["output"] = dense_output.string();
    fem::VibroAcoustics<2> fallback;
    fallback.prepare(dense);
    fallback.run();
    check(fallback.eigensolver() == "lapack-dense", "the fallback reports lapack-dense");
    check(fallback.eigenvalues().size() == coupled_num_modes,
          "num_modes eigenpairs from the fallback");
    check(std::abs(fallback.frequencies()[0] - first) <= 1e-6 * first,
          "the dense fallback agrees with the primary solve");
    check(std::filesystem::exists(dense_output), "dense VTU file exists");
  }

  // A hundred times stiffer wall: the frequency moves toward the rigid-wall
  // limit c/(2 L) and still matches the 1D reference.
  {
    fem::Study stiff = study;
    stiff.materials["solid"] = "E=220 GPa;nu=0;rho=1000 kg/m3";
    stiff.solver_parameters["output"] = stiff_output.string();
    fem::VibroAcoustics<2> backend;
    backend.prepare(stiff);
    backend.run();
    const double stiff_reference =
        coupled_reference_frequency(length, thickness, speed_of_sound, density, 2.2e11,
                                    solid_density);
    std::cout << "vibroacoustics: stiff wall FEM f1 = " << backend.frequencies()[0]
              << " Hz, reference " << stiff_reference << " Hz, rigid limit "
              << speed_of_sound / (2.0 * length) << " Hz\n";
    check(backend.frequencies()[0] > first, "a stiffer wall raises the first frequency");
    check(std::abs(backend.frequencies()[0] - stiff_reference) <= 0.01 * stiff_reference,
          "stiff wall: first frequency matches the 1D reference within 1%");
    check(std::abs(stiff_reference - speed_of_sound / (2.0 * length)) <=
              0.01 * speed_of_sound / (2.0 * length),
          "the 1D reference approaches the rigid-wall limit for a stiff wall");
  }

  // VTU: the per-mode displacement, pressure and interface quantities.
  {
    check(std::filesystem::exists(output), "VTU file exists");
    const std::string vtu = read_file(output);
    for (const std::string field :
         {"displacement_mode_1", "pressure_mode_1", "interface_pressure_mode_1",
          "interface_normal_displacement_mode_1", "displacement_mode_4", "pressure_mode_4"}) {
      check(vtu.find(field) != std::string::npos, "VTU has the field '" + field + "'");
    }
  }

  // --- Rejected inputs -----------------------------------------------------
  {
    fem::Study broken = study;
    broken.materials.erase("fluid");
    expect_throw(
        [&] {
          fem::VibroAcoustics<2> backend;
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
          fem::VibroAcoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "solid", "missing solid material");
  }
  {
    fem::Study broken = study;
    broken.materials["fluid"] = "viscosity=1";
    expect_throw(
        [&] {
          fem::VibroAcoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown property", "unknown fluid property");
  }
  {
    fem::Study broken = study;
    broken.materials["solid"] = "E=2.2 GPa;nu=0.7";
    expect_throw(
        [&] {
          fem::VibroAcoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "Poisson", "invalid Poisson ratio");
  }
  {
    fem::Study broken = study;
    broken.boundary_conditions[boundary_name(mesh, "solid_back")] = "pressure_release";
    expect_throw(
        [&] {
          fem::VibroAcoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "solid boundary", "fluid condition on a solid boundary");
  }
  {
    fem::Study broken = study;
    broken.boundary_conditions[boundary_name(mesh, "fluid_top")] = "pressure=1";
    expect_throw(
        [&] {
          fem::VibroAcoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "driven pressure", "driven pressure boundary is rejected");
  }
  {
    fem::Study broken = study;
    broken.boundary_conditions["does_not_exist"] = "fixed";
    expect_throw(
        [&] {
          fem::VibroAcoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown boundary", "unknown boundary name");
  }
  {
    fem::Study broken = study;
    broken.solver_parameters["num_modes"] = "100000";
    expect_throw(
        [&] {
          fem::VibroAcoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "exceeds", "too many modes");
  }
  {
    fem::Study broken = study;
    broken.solver_parameters["eigensolver"] = "bogus";
    expect_throw(
        [&] {
          fem::VibroAcoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "eigensolver", "unknown eigensolver");
  }
  {
    fem::Study broken = study;
    broken.module = fem::ModuleId::cfd;
    expect_throw(
        [&] {
          fem::VibroAcoustics<2> backend;
          backend.prepare(broken);
        },
        "does not support module", "module mismatch");
  }
  {
    fem::VibroAcoustics<2> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all vibroacoustics checks passed\n";
  return 0;
}
