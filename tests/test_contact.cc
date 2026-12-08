#include <fem/solvers/contact.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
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

std::string read_file(const std::filesystem::path &path) {
  std::ifstream input(path);
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

/// Numbers between the first '>' after @p position and the closing
/// </DataArray> tag.
std::vector<double> parse_data_array(const std::string &vtu, const std::size_t position) {
  const std::size_t start = vtu.find('>', position);
  const std::size_t end = vtu.find("</DataArray>", start);
  if (start == std::string::npos || end == std::string::npos) {
    return {};
  }
  std::istringstream stream(vtu.substr(start + 1, end - start - 1));
  std::vector<double> values;
  double value = 0.0;
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

/// Numbers of the DataArray named @p name in a VTU file.
std::vector<double> data_array(const std::string &vtu, const std::string &name) {
  const std::string marker = "Name=\"" + name + "\"";
  const std::size_t position = vtu.find(marker);
  if (position == std::string::npos) {
    return {};
  }
  return parse_data_array(vtu, position);
}

/// Numbers of the (unnamed) DataArray inside the <Points> block.
std::vector<double> points_array(const std::string &vtu) {
  const std::size_t points = vtu.find("<Points>");
  const std::size_t position =
      points == std::string::npos ? std::string::npos : vtu.find("<DataArray", points);
  if (position == std::string::npos) {
    return {};
  }
  return parse_data_array(vtu, position);
}

/// Components @p component of the point field @p values at the point closest
/// to (x, y); fields are stored point by point with @p n_components entries.
double field_at(const std::vector<double> &points, const std::vector<double> &values,
                const unsigned int n_components, const unsigned int component, const double x,
                const double y) {
  std::size_t best = 0;
  double best_distance = std::numeric_limits<double>::infinity();
  for (std::size_t point = 0; point < points.size() / 3; ++point) {
    const double dx = points[3 * point] - x;
    const double dy = points[3 * point + 1] - y;
    const double distance = dx * dx + dy * dy;
    if (distance < best_distance) {
      best_distance = distance;
      best = point;
    }
  }
  if (best_distance > 1e-12) {
    throw std::runtime_error("no VTU point at (" + std::to_string(x) + ", " + std::to_string(y) +
                             ")");
  }
  return values[best * n_components + component];
}

/// Structured quad block [0, lx] x [0, ly] as Gmsh MSH 2.2 ASCII.
///
/// Boundary physical tags: 1 = bottom, 2 = right, 3 = top left of the split,
/// 4 = left and 5 = top right of the split. Top segments `i >= split_index`
/// are tagged 5, the others 3. The domain is tagged 1.
///
/// With @p bottom_dip > 0 the bottom edge is V-shaped, dipping by that amount
/// at x = lx / 2: the contact boundary is then not planar and the rigid plane
/// must be inferred from its outermost point.
std::string block_mesh_text(const unsigned int nx, const unsigned int ny, const double lx,
                            const double ly, const unsigned int split_index,
                            const double bottom_dip = 0.0) {
  std::ostringstream out;
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  const unsigned int nodes_x = nx + 1;
  const auto node = [&](const unsigned int i, const unsigned int j) { return 1 + i + nodes_x * j; };

  const auto y_of = [&](const unsigned int i, const unsigned int j) {
    const double t = static_cast<double>(j) / ny;
    const double bottom = -bottom_dip * (1.0 - std::abs(2.0 * i / nx - 1.0));
    return (1.0 - t) * bottom + t * ly;
  };
  out << "$Nodes\n" << nodes_x * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << lx * i / nx << ' ' << y_of(i, j) << " 0\n";
    }
  }
  out << "$EndNodes\n";

  out << "$Elements\n" << nx * ny + 2 * nx + 2 * ny << '\n';
  unsigned int id = 1;
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      out << id++ << " 3 2 1 1 " << node(i, j) << ' ' << node(i + 1, j) << ' ' << node(i + 1, j + 1)
          << ' ' << node(i, j + 1) << '\n';
    }
  }
  const auto line = [&](const unsigned int tag, const unsigned int a, const unsigned int b) {
    out << id++ << " 1 2 " << tag << ' ' << tag << ' ' << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < nx; ++i) {
    line(1, node(i, 0), node(i + 1, 0));
    const unsigned int top_tag = i >= split_index ? 5 : 3;
    line(top_tag, node(i, ny), node(i + 1, ny));
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(2, node(nx, j), node(nx, j + 1));
    line(4, node(0, j), node(0, j + 1));
  }
  out << "$EndElements\n";
  return out.str();
}

/// Structured hex block [0, lx] x [0, ly] x [0, lz] as Gmsh MSH 2.2 ASCII.
///
/// Boundary physical tags: 1 = bottom (z = 0), 2 = top (z = lz), 3 = x = 0,
/// 4 = x = lx, 5 = y = 0, 6 = y = ly. The domain is tagged 1.
std::string hex_block_mesh_text(const unsigned int nx, const unsigned int ny, const unsigned int nz,
                                const double lx, const double ly, const double lz) {
  std::ostringstream out;
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  const unsigned int nodes_x = nx + 1;
  const unsigned int nodes_y = ny + 1;
  const auto node = [&](const unsigned int i, const unsigned int j, const unsigned int k) {
    return 1 + i + nodes_x * (j + nodes_y * k);
  };

  out << "$Nodes\n" << nodes_x * nodes_y * (nz + 1) << '\n';
  for (unsigned int k = 0; k <= nz; ++k) {
    for (unsigned int j = 0; j <= ny; ++j) {
      for (unsigned int i = 0; i <= nx; ++i) {
        out << node(i, j, k) << ' ' << lx * i / nx << ' ' << ly * j / ny << ' ' << lz * k / nz
            << '\n';
      }
    }
  }
  out << "$EndNodes\n";

  const unsigned int hexes = nx * ny * nz;
  const unsigned int faces = 2 * (ny * nz + nx * nz + nx * ny);
  out << "$Elements\n" << hexes + faces << '\n';
  unsigned int id = 1;
  for (unsigned int k = 0; k < nz; ++k) {
    for (unsigned int j = 0; j < ny; ++j) {
      for (unsigned int i = 0; i < nx; ++i) {
        out << id++ << " 5 2 1 1 " << node(i, j, k) << ' ' << node(i + 1, j, k) << ' '
            << node(i + 1, j + 1, k) << ' ' << node(i, j + 1, k) << ' ' << node(i, j, k + 1) << ' '
            << node(i + 1, j, k + 1) << ' ' << node(i + 1, j + 1, k + 1) << ' '
            << node(i, j + 1, k + 1) << '\n';
      }
    }
  }
  const auto quad = [&](const unsigned int tag, const unsigned int a, const unsigned int b,
                        const unsigned int c, const unsigned int d) {
    out << id++ << " 3 2 " << tag << ' ' << tag << ' ' << a << ' ' << b << ' ' << c << ' ' << d
        << '\n';
  };
  for (unsigned int k = 0; k < nz; ++k) {
    for (unsigned int j = 0; j < ny; ++j) {
      quad(3, node(0, j, k), node(0, j, k + 1), node(0, j + 1, k + 1), node(0, j + 1, k));
      quad(4, node(nx, j, k), node(nx, j + 1, k), node(nx, j + 1, k + 1), node(nx, j, k + 1));
    }
  }
  for (unsigned int k = 0; k < nz; ++k) {
    for (unsigned int i = 0; i < nx; ++i) {
      quad(5, node(i, 0, k), node(i + 1, 0, k), node(i + 1, 0, k + 1), node(i, 0, k + 1));
      quad(6, node(i, ny, k), node(i, ny, k + 1), node(i + 1, ny, k + 1), node(i + 1, ny, k));
    }
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      quad(1, node(i, j, 0), node(i, j + 1, 0), node(i + 1, j + 1, 0), node(i + 1, j, 0));
      quad(2, node(i, j, nz), node(i + 1, j, nz), node(i + 1, j + 1, nz), node(i, j + 1, nz));
    }
  }
  out << "$EndElements\n";
  return out.str();
}

/// Study shared by the block cases: elastic block, contact on the bottom.
/// Callers add the supports that remove the tangential rigid-body modes and
/// the external loads.
fem::Study block_study(const std::filesystem::path &mesh, const std::string &output) {
  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = mesh.string();
  study.materials["domain"] = "E=1000;nu=0.3";
  study.boundary_conditions["boundary_1"] = "contact"; // bottom
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["load_steps"] = "3";
  study.solver_parameters["penalty"] = "10000";
  study.solver_parameters["contact_tolerance"] = "1e-8";
  study.solver_parameters["output"] = output;
  return study;
}

} // namespace

int main() {
  const std::filesystem::path temp_dir = std::filesystem::temp_directory_path();

  // ---------------------------------------------------------------------------
  // 2d quad block pressed uniformly onto a rigid plane.
  // ---------------------------------------------------------------------------
  {
    const std::filesystem::path mesh = temp_dir / "fem_test_contact_block.msh";
    {
      std::ofstream out(mesh);
      out << block_mesh_text(8, 8, 10.0, 10.0, /*split_index=*/8);
      check(static_cast<bool>(out), "block mesh written");
    }
    fem::Study study = block_study(mesh, (temp_dir / "fem_test_contact_block.vtu").string());
    study.boundary_conditions["boundary_4"] = "fixed-x";      // left, symmetry
    study.boundary_conditions["boundary_3"] = "traction=-10"; // top, compression

    fem::ContactMechanics<2> solver;
    check(solver.info().id == "dealii-contact", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::static_structural),
          "backend supports static_structural");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(study);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after run");
    check(solver.contact_iterations() > 0, "contact iterations are reported");
    check(solver.minimum_gap() >= -1e-8, "no penetration");
    // Top traction 10 MPa over a 10 mm edge.
    check(std::abs(solver.contact_force() - 100.0) <= 1e-6 * 100.0,
          "reaction equals the applied load");
    check(std::abs(solver.maximum_contact_pressure() - 10.0) <= 1e-4 * 10.0,
          "uniform contact pressure equals the applied traction");

    const std::string vtu = read_file(study.solver_parameters.at("output"));
    check(!vtu.empty(), "VTU file is not empty");
    check(vtu.find("displacement") != std::string::npos, "VTU has the displacement field");
    check(vtu.find("von_mises") != std::string::npos, "VTU has the von Mises field");
    check(vtu.find("contact_pressure") != std::string::npos, "VTU has the contact pressure field");

    const auto points = points_array(vtu);
    const auto displacement = data_array(vtu, "displacement");
    const std::size_t n_points = points.size() / 3;
    check(!points.empty() && displacement.size() % n_points == 0,
          "VTU displacement has a whole number of components per point");
    const auto n_components = static_cast<unsigned int>(displacement.size() / n_points);
    // Plane-strain uniaxial stress: eps_yy = -P (1 - nu^2) / E.
    const double expected_uy = -10.0 * 10.0 * (1.0 - 0.3 * 0.3) / 1000.0;
    const double uy = field_at(points, displacement, n_components, 1, 5.0, 10.0);
    check(std::abs(uy - expected_uy) <= 1e-6 * std::abs(expected_uy),
          "top displacement matches the plane-strain uniaxial solution");
  }

  // ---------------------------------------------------------------------------
  // 2d quad block with an eccentric strip load and a right-edge tangential
  // anchor: the far left lifts off (partial active set).
  // ---------------------------------------------------------------------------
  {
    const std::filesystem::path mesh = temp_dir / "fem_test_contact_partial.msh";
    {
      std::ofstream out(mesh);
      out << block_mesh_text(8, 8, 10.0, 10.0, /*split_index=*/7);
      check(static_cast<bool>(out), "partial block mesh written");
    }
    fem::Study study = block_study(mesh, (temp_dir / "fem_test_contact_partial.vtu").string());
    study.materials["domain"] = "E=210000;nu=0.3";
    study.boundary_conditions["boundary_2"] = "fixed-x";      // right, tangential anchor
    study.boundary_conditions["boundary_5"] = "traction=-10"; // top right strip

    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "partial contact solves");
    check(solver.minimum_gap() >= -1e-8, "partial contact: no penetration");
    // 10 MPa over a 1.25 mm strip.
    check(std::abs(solver.contact_force() - 12.5) <= 1e-6 * 12.5,
          "partial contact: reaction equals the applied load");
    check(solver.maximum_contact_pressure() > 1.5 * 12.5 / 10.0,
          "partial contact: pressure concentrates under the load");

    const std::string vtu = read_file(study.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto pressure = data_array(vtu, "contact_pressure");
    check(!pressure.empty() && pressure.size() == points.size() / 3,
          "VTU contact pressure has one value per point");
    // The far left lifts off: the active set deactivates it.
    check(std::abs(field_at(points, pressure, 1, 0, 0.0, 0.0)) <= 1e-9,
          "partial contact: left edge is separated");
    check(field_at(points, pressure, 1, 0, 10.0, 0.0) > 0.0,
          "partial contact: right edge carries pressure");
  }

  // ---------------------------------------------------------------------------
  // 2d block with a V-shaped bottom: the contact boundary is not planar, the
  // rigid plane is inferred from its outermost point and only the apex region
  // stays in contact.
  // ---------------------------------------------------------------------------
  {
    const std::filesystem::path mesh = temp_dir / "fem_test_contact_v.msh";
    {
      std::ofstream out(mesh);
      out << block_mesh_text(8, 8, 10.0, 10.0, /*split_index=*/8, /*bottom_dip=*/2.0);
      check(static_cast<bool>(out), "V block mesh written");
    }
    fem::Study study = block_study(mesh, (temp_dir / "fem_test_contact_v.vtu").string());
    study.boundary_conditions["boundary_4"] = "fixed-x";      // left, symmetry
    study.boundary_conditions["boundary_3"] = "traction=-10"; // top, compression

    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "V contact solves");
    check(solver.minimum_gap() >= -1e-8, "V contact: no penetration");
    check(std::abs(solver.contact_force() - 100.0) <= 1e-6 * 100.0,
          "V contact: reaction equals the applied load");

    const std::string vtu = read_file(study.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto pressure = data_array(vtu, "contact_pressure");
    check(!pressure.empty() && pressure.size() == points.size() / 3,
          "V contact: VTU has contact pressure");
    // The outer parts of the V are above the plane and separate.
    check(field_at(points, pressure, 1, 0, 0.0, 0.0) <= 1e-9, "V contact: left end is separated");
    check(field_at(points, pressure, 1, 0, 10.0, 0.0) <= 1e-9, "V contact: right end is separated");
    check(field_at(points, pressure, 1, 0, 5.0, -2.0) > 0.0, "V contact: apex carries pressure");
  }

  // ---------------------------------------------------------------------------
  // 3d hex block pressed uniformly onto a rigid plane.
  // ---------------------------------------------------------------------------
  {
    const std::filesystem::path mesh = temp_dir / "fem_test_contact_hex.msh";
    {
      std::ofstream out(mesh);
      out << hex_block_mesh_text(2, 2, 2, 10.0, 10.0, 10.0);
      check(static_cast<bool>(out), "hex mesh written");
    }
    fem::Study study = block_study(mesh, (temp_dir / "fem_test_contact_hex.vtu").string());
    study.boundary_conditions["boundary_3"] = "fixed-x";      // x = 0, symmetry
    study.boundary_conditions["boundary_5"] = "fixed-y";      // y = 0, symmetry
    study.boundary_conditions["boundary_2"] = "traction=-10"; // top, compression

    fem::ContactMechanics<3> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "3d contact solves");
    check(solver.minimum_gap() >= -1e-8, "3d contact: no penetration");
    // 10 MPa over the 10 x 10 mm top face.
    check(std::abs(solver.contact_force() - 1000.0) <= 1e-6 * 1000.0,
          "3d contact: reaction equals the applied load");
  }

  // ---------------------------------------------------------------------------
  // 2d simplex block (fixture): the same backend runs on triangles.
  // ---------------------------------------------------------------------------
  {
    fem::Study study;
    study.module = fem::ModuleId::static_structural;
    study.mesh_path = (std::filesystem::path(FIXTURE_DIR) / "2d/square.msh").string();
    study.materials["domain"] = "E=1000;nu=0.3";
    study.boundary_conditions["boundary_1"] = "contact";      // bottom
    study.boundary_conditions["boundary_3"] = "traction=-10"; // top
    study.boundary_conditions["boundary_4"] = "fixed-x";      // left, symmetry
    study.solver_parameters["penalty"] = "10000";
    study.solver_parameters["contact_tolerance"] = "1e-8";
    study.solver_parameters["output"] = (temp_dir / "fem_test_contact_simplex.vtu").string();

    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "2d simplex contact solves");
    check(solver.minimum_gap() >= -1e-8, "2d simplex contact: no penetration");
    check(std::abs(solver.contact_force() - 10.0) <= 1e-6 * 10.0,
          "2d simplex contact: reaction equals the applied load");
  }

  // ---------------------------------------------------------------------------
  // Invalid inputs are rejected with an explanatory message.
  // ---------------------------------------------------------------------------
  const std::filesystem::path valid_mesh = temp_dir / "fem_test_contact_block.msh";
  {
    fem::Study broken = block_study(valid_mesh, "unused.vtu");
    broken.materials["domain"] = "E=1000;nu=0.3;yield_stress=200";
    expect_throw(
        [&] {
          fem::ContactMechanics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown property", "unknown material property");
  }
  {
    fem::Study broken = block_study(valid_mesh, "unused.vtu");
    broken.boundary_conditions["boundary_1"] = "fixed";
    expect_throw(
        [&] {
          fem::ContactMechanics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "contact", "missing contact boundary");
  }
  {
    fem::ContactMechanics<2> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }
  {
    fem::Study broken = block_study(valid_mesh, "unused.vtu");
    broken.module = fem::ModuleId::modal;
    expect_throw(
        [&] {
          fem::ContactMechanics<2> backend;
          backend.prepare(broken);
        },
        "does not support", "module not supported by the backend");
  }

  return failures == 0 ? 0 : 1;
}
