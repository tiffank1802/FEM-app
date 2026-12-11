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

/// Structured quad block [0, lx] x [0, ly] as Gmsh MSH 2.2 ASCII.
///
/// Boundary physical tags: 1 = bottom, 2 = right, 3 = top left of the split,
/// 4 = left and 5 = top right of the split. Top segments `i >= split_index`
/// are tagged 5, the others 3. The domain is tagged 1.
std::string block_mesh_text(const unsigned int nx, const unsigned int ny, const double lx,
                            const double ly, const unsigned int split_index) {
  std::ostringstream out;
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  const unsigned int nodes_x = nx + 1;
  const auto node = [&](const unsigned int i, const unsigned int j) { return 1 + i + nodes_x * j; };

  out << "$Nodes\n" << nodes_x * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << lx * i / nx << ' ' << ly * j / ny << " 0\n";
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

/// Two disconnected structured quad blocks, `[0, lx] x [0, lower_height]`
/// (material 1) and `[0, lx] x [lower_height + gap, lower_height + gap +
/// upper_height]` (material 2), as Gmsh MSH 2.2 ASCII.
///
/// Boundary tags: 1 = lower bottom, 2 = lower top (contact), 3 = lower left,
/// 4 = lower right, 5 = upper bottom (contact), 6 = upper top left of the
/// split, 7 = upper top right of the split, 8 = upper left, 9 = upper right.
std::string two_block_mesh_text(const unsigned int nx, const unsigned int ny, const double lx,
                                const double lower_height, const double gap,
                                const double upper_height, const unsigned int split_index) {
  std::ostringstream out;
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  const unsigned int nodes_x = nx + 1;
  const unsigned int nodes_per_block = nodes_x * (ny + 1);
  const auto lower_node = [&](const unsigned int i, const unsigned int j) {
    return 1 + i + nodes_x * j;
  };
  const auto upper_node = [&](const unsigned int i, const unsigned int j) {
    return nodes_per_block + 1 + i + nodes_x * j;
  };

  out << "$Nodes\n" << 2 * nodes_per_block << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << lower_node(i, j) << ' ' << lx * i / nx << ' ' << lower_height * j / ny << " 0\n";
    }
  }
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << upper_node(i, j) << ' ' << lx * i / nx << ' '
          << lower_height + gap + upper_height * j / ny << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int quads = 2 * nx * ny;
  const unsigned int lines = 2 * (2 * nx + 2 * ny);
  out << "$Elements\n" << quads + lines << '\n';
  unsigned int id = 1;
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      out << id++ << " 3 2 1 1 " << lower_node(i, j) << ' ' << lower_node(i + 1, j) << ' '
          << lower_node(i + 1, j + 1) << ' ' << lower_node(i, j + 1) << '\n';
    }
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      out << id++ << " 3 2 2 2 " << upper_node(i, j) << ' ' << upper_node(i + 1, j) << ' '
          << upper_node(i + 1, j + 1) << ' ' << upper_node(i, j + 1) << '\n';
    }
  }
  const auto line = [&](const unsigned int tag, const unsigned int a, const unsigned int b) {
    out << id++ << " 1 2 " << tag << ' ' << tag << ' ' << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < nx; ++i) {
    line(1, lower_node(i, 0), lower_node(i + 1, 0));
    line(2, lower_node(i, ny), lower_node(i + 1, ny));
    line(5, upper_node(i, 0), upper_node(i + 1, 0));
    const unsigned int top_tag = i >= split_index ? 7 : 6;
    line(top_tag, upper_node(i, ny), upper_node(i + 1, ny));
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(3, lower_node(0, j), lower_node(0, j + 1));
    line(4, lower_node(nx, j), lower_node(nx, j + 1));
    line(8, upper_node(0, j), upper_node(0, j + 1));
    line(9, upper_node(nx, j), upper_node(nx, j + 1));
  }
  out << "$EndElements\n";
  return out.str();
}

/// Block study: elastic block on a rigid plane, contact on the bottom.
fem::Study block_study(const std::filesystem::path &mesh, const std::string &output,
                       const double friction) {
  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = mesh.string();
  study.materials["domain"] = "E=1000;nu=0.3";
  study.boundary_conditions["boundary_1"] = "contact"; // bottom
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["load_steps"] = "3";
  study.solver_parameters["penalty"] = "10000";
  study.solver_parameters["contact_tolerance"] = "1e-8";
  study.solver_parameters["friction"] = std::to_string(friction);
  // The slip amount of a friction point converges at a structural-stiffness
  // rate, so the coupled active-set loop needs a generous iteration budget.
  study.solver_parameters["max_iterations"] = "2000";
  study.solver_parameters["output"] = output;
  return study;
}

double relative_error(const double value, const double reference) {
  return std::abs(value - reference) / std::max(std::abs(reference), 1e-30);
}

} // namespace

int main() {
  const std::filesystem::path temp_dir = std::filesystem::temp_directory_path();

  // ---------------------------------------------------------------------------
  // 2d quad block on a rigid plane, normal load N and tangential load F on the
  // right edge (no other tangential support: the friction force balances F).
  // Stick while F < mu N, slip when F exceeds mu N.
  // ---------------------------------------------------------------------------
  const std::filesystem::path block_mesh = temp_dir / "fem_test_contact_friction_block.msh";
  {
    std::ofstream out(block_mesh);
    out << block_mesh_text(8, 8, 10.0, 10.0, /*split_index=*/8);
    check(static_cast<bool>(out), "block mesh written");
  }

  double stick_slip = 0.0;
  double stick_friction = 0.0;
  {
    // N = 10 MPa * 10 mm = 100, F = 0.5 MPa * 10 mm = 5 << mu N = 30: the
    // interface sticks and the friction force balances the tangential load
    // exactly (the contact is the only tangential support).
    fem::Study study =
        block_study(block_mesh, (temp_dir / "fem_test_contact_friction_stick.vtu").string(), 0.3);
    study.boundary_conditions["boundary_3"] = "traction=-10"; // top, compression
    study.boundary_conditions["boundary_2"] = "traction=0.5"; // right, tangential

    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "stick: solved");
    check(solver.minimum_gap() >= -1e-8, "stick: no penetration");
    check(relative_error(solver.contact_force(), 100.0) <= 1e-6,
          "stick: normal reaction equals the applied load");
    stick_friction = solver.friction_force();
    check(relative_error(stick_friction, 5.0) <= 1e-2,
          "stick: friction force balances the applied tangential load");
    check(relative_error(solver.contact_resultant(1)[0], -5.0) <= 1e-2,
          "stick: tangential resultant is minus the applied load");
    check(stick_friction <= 30.0 * (1.0 + 1e-6), "stick: friction stays inside the cone");
    check(solver.sticking_pairs() > 0, "stick: contact points are sticking");
    // Contact edges carry (almost) no normal pressure, so their Coulomb cap
    // vanishes and they may slip locally even below the global limit.
    check(solver.sticking_pairs() >= solver.slipping_pairs(),
          "stick: most contact points are sticking");
    stick_slip = solver.maximum_slip();
    check(stick_slip <= 1e-2, "stick: tangential slip is small");

    const std::string vtu = read_file(study.solver_parameters.at("output"));
    check(!vtu.empty(), "stick: VTU file is not empty");
    check(!points_array(vtu).empty(), "stick: VTU has points");
    check(!data_array(vtu, "displacement").empty(), "stick: VTU has the displacement field");
    check(vtu.find("contact_pressure") != std::string::npos,
          "stick: VTU has the contact pressure field");
  }

  {
    // N = 100, F = 10 MPa * 10 mm = 100 >> mu N = 30: the interface slips and
    // the friction force saturates at the Coulomb cone. The left edge anchors
    // the block tangentially, as required when the slipping contact cannot
    // carry the tangential load by itself.
    fem::Study study =
        block_study(block_mesh, (temp_dir / "fem_test_contact_friction_slip.vtu").string(), 0.3);
    study.boundary_conditions["boundary_3"] = "traction=-10"; // top, compression
    study.boundary_conditions["boundary_2"] = "traction=10";  // right, tangential
    study.boundary_conditions["boundary_4"] = "fixed-x";      // left, anchor

    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "slip: solved");
    check(solver.minimum_gap() >= -1e-8, "slip: no penetration");
    check(relative_error(solver.contact_force(), 100.0) <= 1e-6,
          "slip: normal reaction equals the applied load");
    check(solver.friction_force() <= 30.0 * (1.0 + 1e-6), "slip: friction never exceeds mu N");
    check(solver.friction_force() >= 0.9 * 30.0, "slip: friction saturates close to mu N");
    check(solver.slipping_pairs() > 0, "slip: contact points are slipping");
    check(solver.maximum_slip() > 10.0 * stick_slip, "slip: sliding exceeds the stick case");
  }

  // ---------------------------------------------------------------------------
  // 2d two-body friction: the upper block is held tangentially only by the
  // interface friction, so the friction force balances its applied tangential
  // load and the two bodies exchange equal and opposite friction resultants.
  // ---------------------------------------------------------------------------
  {
    const std::filesystem::path mesh = temp_dir / "fem_test_contact_friction_two_block.msh";
    {
      std::ofstream out(mesh);
      out << two_block_mesh_text(8, 8, 10.0, 10.0, /*gap=*/0.2, 10.0, /*split_index=*/7);
      check(static_cast<bool>(out), "two-block mesh written");
    }

    fem::Study study;
    study.module = fem::ModuleId::static_structural;
    study.mesh_path = mesh.string();
    study.materials["material_1"] = "E=1000;nu=0.3";
    study.materials["material_2"] = "E=1000;nu=0.3";
    study.boundary_conditions["boundary_1"] = "fixed";   // lower bottom, anchors both components
    study.boundary_conditions["boundary_2"] = "contact"; // lower top
    study.boundary_conditions["boundary_5"] = "contact"; // upper bottom
    study.boundary_conditions["boundary_6"] = "traction=-10"; // normal load
    study.boundary_conditions["boundary_7"] = "traction=-10";
    study.boundary_conditions["boundary_9"] = "traction=2"; // tangential load
    study.solver_parameters["degree"] = "1";
    study.solver_parameters["load_steps"] = "3";
    study.solver_parameters["penalty"] = "10000";
    study.solver_parameters["contact_tolerance"] = "1e-8";
    study.solver_parameters["friction"] = "0.3";
    study.solver_parameters["max_iterations"] = "2000";
    study.solver_parameters["output"] = (temp_dir / "fem_contact_friction_two_block.vtu").string();

    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "two-body friction: solved");
    check(solver.minimum_gap() >= -1e-8, "two-body friction: no penetration");
    check(solver.slave_material() == 2, "two-body friction: the upper block is the slave");
    const auto lower = solver.contact_resultant(1);
    const auto upper = solver.contact_resultant(2);
    // N = 100 (10 MPa over 10 mm), F = 2 MPa over the 10 mm upper right edge.
    check(relative_error(solver.contact_force(), 100.0) <= 1e-6,
          "two-body friction: normal reaction equals the applied load");
    check(relative_error(upper[0], -20.0) <= 1e-3,
          "two-body friction: friction balances the upper tangential load");
    check(std::abs(lower[0] + upper[0]) <= 1e-3 * 20.0,
          "two-body friction: friction resultants are equal and opposite");
    check(relative_error(std::abs(lower[0]), 20.0) <= 1e-3,
          "two-body friction: the lower body carries the friction force");
    check(relative_error(solver.friction_force(), 20.0) <= 1e-3,
          "two-body friction: transmitted friction force");
    check(solver.sticking_pairs() > 0 && solver.sticking_pairs() >= solver.slipping_pairs(),
          "two-body friction: interface mostly sticks");
    check(solver.maximum_slip() <= 1e-2, "two-body friction: interface slip is small");
  }

  // ---------------------------------------------------------------------------
  // 3d hex block on a rigid plane with a tangential side load: exercises the
  // two tangent directions of a 3d contact pair.
  // ---------------------------------------------------------------------------
  {
    const std::filesystem::path mesh = temp_dir / "fem_test_contact_friction_hex.msh";
    {
      std::ofstream out(mesh);
      out << hex_block_mesh_text(2, 2, 2, 10.0, 10.0, 10.0);
      check(static_cast<bool>(out), "hex mesh written");
    }
    fem::Study study = block_study(mesh, (temp_dir / "fem_test_contact_friction_hex.vtu").string(),
                                   /*friction=*/0.3);
    study.boundary_conditions["boundary_2"] = "traction=-10"; // top, compression
    study.boundary_conditions["boundary_4"] = "traction=1";   // x = lx, tangential

    fem::ContactMechanics<3> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "3d friction: solved");
    check(solver.minimum_gap() >= -1e-8, "3d friction: no penetration");
    // N = 10 MPa * 100 mm^2 = 1000, F = 1 MPa * 100 mm^2 = 100 < mu N.
    check(relative_error(solver.contact_force(), 1000.0) <= 1e-6,
          "3d friction: normal reaction equals the applied load");
    check(relative_error(solver.friction_force(), 100.0) <= 1e-2,
          "3d friction: friction balances the applied tangential load");
    check(relative_error(solver.contact_resultant(1)[0], -100.0) <= 1e-2,
          "3d friction: tangential resultant is minus the applied load");
    check(solver.sticking_pairs() > 0, "3d friction: contact points stick");
  }

  // ---------------------------------------------------------------------------
  // Invalid friction parameters are rejected with an explanatory message.
  // ---------------------------------------------------------------------------
  {
    fem::Study broken =
        block_study(block_mesh, (temp_dir / "fem_test_contact_friction_bad.vtu").string(), -0.1);
    broken.boundary_conditions["boundary_3"] = "traction=-10";
    try {
      fem::ContactMechanics<2> backend;
      backend.prepare(broken);
      backend.run();
      std::cerr << "FAIL: negative friction coefficient: no exception was thrown\n";
      ++failures;
    } catch (const std::exception &error) {
      if (std::string(error.what()).find("friction") == std::string::npos) {
        std::cerr << "FAIL: negative friction coefficient: exception '" << error.what()
                  << "' does not mention 'friction'\n";
        ++failures;
      }
    }
  }

  if (failures == 0) {
    std::cout << "contact friction tests passed\n";
  }
  return failures == 0 ? 0 : 1;
}
