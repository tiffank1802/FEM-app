#include <fem/solvers/contact.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <numbers>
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

/// Components @p component of the point field @p values at the point closest
/// to (x, y); fields are stored point by point with @p n_components entries.
double field_at(const std::vector<double> &points, const std::vector<double> &values,
                const unsigned int n_components, const unsigned int component, const double x,
                const double y, const double z = 0.0) {
  std::size_t best = 0;
  double best_distance = std::numeric_limits<double>::infinity();
  for (std::size_t point = 0; point < points.size() / 3; ++point) {
    const double dx = points[3 * point] - x;
    const double dy = points[3 * point + 1] - y;
    const double dz = points[3 * point + 2] - z;
    const double distance = dx * dx + dy * dy + dz * dz;
    if (distance < best_distance) {
      best_distance = distance;
      best = point;
    }
  }
  if (best_distance > 1e-12) {
    throw std::runtime_error("no VTU point at (" + std::to_string(x) + ", " + std::to_string(y) +
                             ", " + std::to_string(z) + ")");
  }
  return values[best * n_components + component];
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
                                const double upper_height, const unsigned int split_index,
                                const double upper_x0 = 0.0, const double upper_width = -1.0) {
  const double upper_lx = upper_width < 0.0 ? lx : upper_width;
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
      out << upper_node(i, j) << ' ' << upper_x0 + upper_lx * i / nx << ' '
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

/// Two disconnected quad blocks for a Hertz-like line contact: a flat lower
/// block `[0, lx] x [-lower_height, 0]` (material 1) and an upper block whose
/// bottom edge is the parabola `gap + x^2 / (2 radius)` and whose top is flat
/// (material 2). The upper block's bottom edge is the contact surface.
///
/// Boundary tags: 1 = lower bottom, 2 = lower top (contact), 3 = lower left,
/// 4 = lower right, 5 = upper bottom (contact), 6 = upper top, 8 = upper left,
/// 9 = upper right.
std::string hertz_mesh_text(const unsigned int nx, const unsigned int ny, const double lx,
                            const double lower_height, const double gap,
                            const double upper_height, const double radius,
                            const double loaded_fraction) {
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
  const auto x_of = [&](const unsigned int i) { return lx * i / nx; };
  const auto bottom_of = [&](const unsigned int i) {
    return gap + x_of(i) * x_of(i) / (2.0 * radius);
  };
  const double top = gap + upper_height + lx * lx / (2.0 * radius);

  out << "$Nodes\n" << 2 * nodes_per_block << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << lower_node(i, j) << ' ' << x_of(i) << ' ' << -lower_height + lower_height * j / ny
          << " 0\n";
    }
  }
  for (unsigned int j = 0; j <= ny; ++j) {
    const double t = static_cast<double>(j) / ny;
    for (unsigned int i = 0; i <= nx; ++i) {
      out << upper_node(i, j) << ' ' << x_of(i) << ' '
          << (1.0 - t) * bottom_of(i) + t * top << " 0\n";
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
    line(i < loaded_fraction * nx ? 6 : 7, upper_node(i, ny), upper_node(i + 1, ny));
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

/// Two disconnected structured hex blocks, `[0, lx] x [0, ly] x [0, hz]`
/// (material 1) and the same block shifted up by `hz + gap` (material 2), as
/// Gmsh MSH 2.2 ASCII.
///
/// Boundary tags of each block: bottom, top, x = 0, x = lx, y = 0, y = ly,
/// numbered 1-6 for the lower block and 7-12 for the upper one.
std::string two_hex_block_mesh_text(const unsigned int nx, const unsigned int ny,
                                    const unsigned int nz, const double lx, const double ly,
                                    const double hz, const double gap) {
  std::ostringstream out;
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  const unsigned int nodes_x = nx + 1;
  const unsigned int nodes_y = ny + 1;
  const unsigned int nodes_z = nz + 1;
  const unsigned int nodes_per_block = nodes_x * nodes_y * nodes_z;
  const auto node = [&](const unsigned int i, const unsigned int j, const unsigned int k) {
    return 1 + i + nodes_x * (j + nodes_y * k);
  };
  const auto upper = [&](const unsigned int i, const unsigned int j, const unsigned int k) {
    return nodes_per_block + node(i, j, k);
  };

  out << "$Nodes\n" << 2 * nodes_per_block << '\n';
  for (unsigned int k = 0; k < nodes_z; ++k) {
    for (unsigned int j = 0; j < nodes_y; ++j) {
      for (unsigned int i = 0; i < nodes_x; ++i) {
        out << node(i, j, k) << ' ' << lx * i / nx << ' ' << ly * j / ny << ' ' << hz * k / nz
            << '\n';
      }
    }
  }
  for (unsigned int k = 0; k < nodes_z; ++k) {
    for (unsigned int j = 0; j < nodes_y; ++j) {
      for (unsigned int i = 0; i < nodes_x; ++i) {
        out << upper(i, j, k) << ' ' << lx * i / nx << ' ' << ly * j / ny << ' '
            << hz + gap + hz * k / nz << '\n';
      }
    }
  }
  out << "$EndNodes\n";

  const unsigned int hexes = 2 * nx * ny * nz;
  const unsigned int quads = 2 * 2 * (nx * ny + ny * nz + nx * nz);
  out << "$Elements\n" << hexes + quads << '\n';
  unsigned int id = 1;
  const auto hex = [&](const unsigned int material, const unsigned int i, const unsigned int j,
                       const unsigned int k, const auto &index) {
    out << id++ << " 5 2 " << material << ' ' << material << ' ' << index(i, j, k) << ' '
        << index(i + 1, j, k) << ' ' << index(i + 1, j + 1, k) << ' ' << index(i, j + 1, k) << ' '
        << index(i, j, k + 1) << ' ' << index(i + 1, j, k + 1) << ' ' << index(i + 1, j + 1, k + 1)
        << ' ' << index(i, j + 1, k + 1) << '\n';
  };
  for (unsigned int k = 0; k < nz; ++k) {
    for (unsigned int j = 0; j < ny; ++j) {
      for (unsigned int i = 0; i < nx; ++i) {
        hex(1, i, j, k, node);
        hex(2, i, j, k, upper);
      }
    }
  }
  const auto quad = [&](const unsigned int tag, const unsigned int a, const unsigned int b,
                        const unsigned int c, const unsigned int d) {
    out << id++ << " 3 2 " << tag << ' ' << tag << ' ' << a << ' ' << b << ' ' << c << ' ' << d
        << '\n';
  };
  for (unsigned int block = 0; block < 2; ++block) {
    const auto index = [&](const unsigned int i, const unsigned int j, const unsigned int k) {
      return block == 0 ? node(i, j, k) : upper(i, j, k);
    };
    const unsigned int offset = 6 * block;
    for (unsigned int j = 0; j < ny; ++j) {
      for (unsigned int i = 0; i < nx; ++i) {
        quad(1 + offset, index(i, j, 0), index(i, j + 1, 0), index(i + 1, j + 1, 0),
             index(i + 1, j, 0));
        quad(2 + offset, index(i, j, nz), index(i + 1, j, nz), index(i + 1, j + 1, nz),
             index(i, j + 1, nz));
      }
    }
    for (unsigned int k = 0; k < nz; ++k) {
      for (unsigned int j = 0; j < ny; ++j) {
        quad(3 + offset, index(0, j, k), index(0, j, k + 1), index(0, j + 1, k + 1),
             index(0, j + 1, k));
        quad(4 + offset, index(nx, j, k), index(nx, j + 1, k), index(nx, j + 1, k + 1),
             index(nx, j, k + 1));
      }
      for (unsigned int i = 0; i < nx; ++i) {
        quad(5 + offset, index(i, 0, k), index(i + 1, 0, k), index(i + 1, 0, k + 1),
             index(i, 0, k + 1));
        quad(6 + offset, index(i, ny, k), index(i, ny, k + 1), index(i + 1, ny, k + 1),
             index(i + 1, ny, k));
      }
    }
  }
  out << "$EndElements\n";
  return out.str();
}

/// Study of the two-block mesh: lower block fixed at its bottom, both
/// interface surfaces in contact, symmetry `fixed-x` on the left edges.
fem::Study two_block_study(const std::filesystem::path &mesh, const std::string &output) {
  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = mesh.string();
  study.materials["material_1"] = "E=1000;nu=0.3";
  study.materials["material_2"] = "E=1000;nu=0.3";
  study.boundary_conditions["boundary_1"] = "fixed-y"; // lower bottom
  study.boundary_conditions["boundary_2"] = "contact"; // lower top
  study.boundary_conditions["boundary_3"] = "fixed-x"; // lower left, symmetry
  study.boundary_conditions["boundary_5"] = "contact"; // upper bottom
  study.boundary_conditions["boundary_6"] = "traction=-10"; // 10 MPa over 10 mm
  study.boundary_conditions["boundary_7"] = "traction=-10";
  study.boundary_conditions["boundary_8"] = "fixed-x"; // upper left, symmetry
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["load_steps"] = "3";
  study.solver_parameters["penalty"] = "10000";
  study.solver_parameters["contact_tolerance"] = "1e-8";
  study.solver_parameters["output"] = output;
  return study;
}

void check_resultants(const fem::ContactMechanics<2> &solver, const double load,
                      const std::string &what) {
  const auto lower = solver.contact_resultant(1);
  const auto upper = solver.contact_resultant(2);
  check(std::abs(lower[1] + upper[1]) <= 1e-6 * load,
        what + ": contact resultants are equal and opposite");
  check(std::abs(std::abs(lower[1]) - load) <= 1e-3 * load &&
            std::abs(std::abs(upper[1]) - load) <= 1e-3 * load,
        what + ": each contact resultant carries the applied load");
  check(std::abs(solver.contact_force() - load) <= 1e-2 * load,
        what + ": transmitted contact force equals the applied load");
}

} // namespace

int main() {
  const std::filesystem::path temp_dir = std::filesystem::temp_directory_path();
  const std::filesystem::path mesh = temp_dir / "fem_test_contact_two_block.msh";
  {
    std::ofstream out(mesh);
    out << two_block_mesh_text(8, 8, 10.0, 10.0, /*gap=*/0.2, 10.0, /*split_index=*/7);
    check(static_cast<bool>(out), "two-block mesh written");
  }

  // -------------------------------------------------------------------------
  // Uniform compression of two identical blocks: patch test. The contact
  // pressure is the applied traction and the blocks shorten like two bars in
  // series (plane strain uniaxial stress).
  // -------------------------------------------------------------------------
  {
    fem::Study study = two_block_study(mesh, (temp_dir / "fem_contact_two_block.vtu").string());
    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "uniform: solved");
    check(solver.slave_material() == 2, "uniform: the upper block is the default slave");
    check(solver.minimum_gap() >= -1e-8, "uniform: no penetration");
    check_resultants(solver, 100.0, "uniform");
    check(std::abs(solver.maximum_contact_pressure() - 10.0) <= 1e-4 * 10.0,
          "uniform: contact pressure equals the applied traction");
    check(solver.force_imbalance() <= 1e-8 * 100.0, "uniform: saddle-point residual is small");

    const std::string vtu = read_file(study.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto displacement = data_array(vtu, "displacement");
    const auto pressure = data_array(vtu, "contact_pressure");
    check(!points.empty() && !displacement.empty(), "uniform: VTU has displacement");
    check(pressure.size() == points.size() / 3, "uniform: VTU has one pressure per point");
    const unsigned int n_components =
        static_cast<unsigned int>(displacement.size() / (points.size() / 3));
    // Total shortening: close the 0.2 mm gap plus P (1 - nu^2) / E over both
    // 10 mm blocks.
    const double expected_uy = -0.2 - 10.0 * (1.0 - 0.3 * 0.3) / 1000.0 * 20.0;
    const double uy = field_at(points, displacement, n_components, 1, 5.0, 20.2);
    check(std::abs(uy - expected_uy) <= 1e-4 * std::abs(expected_uy),
          "uniform: top displacement matches two plane-strain bars in series");
    check(std::abs(field_at(points, pressure, 1, 0, 5.0, 10.2) - 10.0) <= 1e-4 * 10.0,
          "uniform: interface pressure is uniform");
    check(std::abs(field_at(points, pressure, 1, 0, 5.0, 10.0)) <= 1e-9,
          "uniform: master surface carries no pressure output");
  }

  // -------------------------------------------------------------------------
  // Uniform compression of blocks with different moduli: the pressure is
  // still uniform (frictionless contact), the shortening is the sum of the
  // two bar compliances.
  // -------------------------------------------------------------------------
  {
    fem::Study study =
        two_block_study(mesh, (temp_dir / "fem_contact_two_block_mixed.vtu").string());
    study.materials["material_1"] = "E=1000;nu=0.3";
    study.materials["material_2"] = "E=2000;nu=0.3";
    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "mixed: solved");
    check(solver.minimum_gap() >= -1e-8, "mixed: no penetration");
    check_resultants(solver, 100.0, "mixed");
    check(std::abs(solver.maximum_contact_pressure() - 10.0) <= 1e-4 * 10.0,
          "mixed: contact pressure equals the applied traction");

    const std::string vtu = read_file(study.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto displacement = data_array(vtu, "displacement");
    const unsigned int n_components =
        static_cast<unsigned int>(displacement.size() / (points.size() / 3));
    const double expected_uy =
        -0.2 - 10.0 * (1.0 - 0.3 * 0.3) * (10.0 / 1000.0 + 10.0 / 2000.0);
    const double uy = field_at(points, displacement, n_components, 1, 5.0, 20.2);
    check(std::abs(uy - expected_uy) <= 1e-4 * std::abs(expected_uy),
          "mixed: top displacement matches two bars in series");
  }

  // -------------------------------------------------------------------------
  // Punch: a narrow upper block pressed onto a wide lower block. Contact is
  // confined to the punch footprint and the pressure concentrates at its
  // edge, but the resultants still balance.
  // -------------------------------------------------------------------------
  {
    const std::filesystem::path punch_mesh = temp_dir / "fem_test_contact_punch.msh";
    {
      std::ofstream out(punch_mesh);
      out << two_block_mesh_text(8, 8, 10.0, 10.0, /*gap=*/0.2, 10.0, /*split_index=*/8,
                                 /*upper_x0=*/0.0, /*upper_width=*/2.0);
      check(static_cast<bool>(out), "punch mesh written");
    }
    fem::Study study =
        two_block_study(punch_mesh, (temp_dir / "fem_contact_punch.vtu").string());
    study.boundary_conditions.erase("boundary_7"); // whole top is tag 6
    study.solver_parameters["slave_material"] = "2";
    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "punch: solved");
    check(solver.minimum_gap() >= -1e-8, "punch: no penetration");
    // 10 MPa over the 2 mm punch.
    check_resultants(solver, 20.0, "punch");
    check(solver.maximum_contact_pressure() > 20.0 / 2.0,
          "punch: pressure concentrates under the punch");

    const std::string vtu = read_file(study.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto pressure = data_array(vtu, "contact_pressure");
    check(!pressure.empty() && pressure.size() == points.size() / 3,
          "punch: VTU has contact pressure");
    check(field_at(points, pressure, 1, 0, 0.0, 10.2) > 0.0,
          "punch: centre of the footprint carries pressure");
  }

  // -------------------------------------------------------------------------
  // Hertz-like line contact: a parabolic upper block pressed on a flat lower
  // block. The peak pressure and the contact half-width follow the 2d Hertz
  // solution for a parabolic indenter on a half-space.
  // -------------------------------------------------------------------------
  {
    const double radius = 100.0;     // mm
    const double traction = 10.0;    // MPa, applied over the loaded strip
    const double loaded_width = 10.0; // mm
    const double width = 100.0;      // mm, mesh width
    const double load = traction * loaded_width; // N/mm
    const double youngs = 1000.0;
    const double nu = 0.3;
    const double effective_modulus = youngs / (2.0 * (1.0 - nu * nu));
    const double half_width = std::sqrt(4.0 * load * radius / (std::numbers::pi * effective_modulus));
    const double peak_pressure = 2.0 * load / (std::numbers::pi * half_width);

    const std::filesystem::path hertz_mesh = temp_dir / "fem_test_contact_hertz.msh";
    {
      std::ofstream out(hertz_mesh);
      out << hertz_mesh_text(160, 20, width, 100.0, /*gap=*/0.05, 100.0, radius,
                             /*loaded_fraction=*/0.1);
      check(static_cast<bool>(out), "Hertz mesh written");
    }
    fem::Study study;
    study.module = fem::ModuleId::static_structural;
    study.mesh_path = hertz_mesh.string();
    study.materials["material_1"] = "E=1000;nu=0.3";
    study.materials["material_2"] = "E=1000;nu=0.3";
    study.boundary_conditions["boundary_1"] = "fixed-y";
    study.boundary_conditions["boundary_2"] = "contact";
    study.boundary_conditions["boundary_3"] = "fixed-x";
    study.boundary_conditions["boundary_5"] = "contact";
    study.boundary_conditions["boundary_6"] = "traction=-10"; // 10 MPa over 10 mm
    study.boundary_conditions.erase("boundary_7");
    study.boundary_conditions["boundary_8"] = "fixed-x";
    study.solver_parameters["degree"] = "1";
    study.solver_parameters["load_steps"] = "5";
    study.solver_parameters["max_iterations"] = "100";
    study.solver_parameters["penalty"] = "10000";
    study.solver_parameters["contact_tolerance"] = "1e-8";
    study.solver_parameters["output"] = (temp_dir / "fem_contact_hertz.vtu").string();
    fem::ContactMechanics<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "Hertz: solved");
    check(solver.minimum_gap() >= -1e-8, "Hertz: no penetration");
    check_resultants(solver, load, "Hertz");

    const std::string vtu = read_file(study.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto pressure = data_array(vtu, "contact_pressure");
    check(!pressure.empty() && pressure.size() == points.size() / 3,
          "Hertz: VTU has contact pressure");
    // Profile of the slave surface (above the interface): peak pressure and
    // the extent of the significantly loaded region.
    double numeric_peak = 0.0;
    double numeric_half_width = 0.0;
    for (std::size_t point = 0; point < points.size() / 3; ++point) {
      if (points[3 * point + 1] < 0.03) {
        continue;
      }
      numeric_peak = std::max(numeric_peak, pressure[point]);
      if (pressure[point] > 0.05 * peak_pressure) {
        numeric_half_width = std::max(numeric_half_width, points[3 * point]);
      }
    }
    // The prototype node-to-surface lumping and the finite block sizes make
    // the numerical pressure flatter than the half-space Hertz solution, so
    // this only asserts the right order of magnitude and contact extent.
    check(numeric_peak >= 0.5 * peak_pressure && numeric_peak <= 2.0 * peak_pressure,
          "Hertz: peak pressure has the reference order of magnitude");
    check(numeric_half_width >= 0.5 * half_width && numeric_half_width <= 2.0 * half_width,
          "Hertz: contact half-width has the reference order of magnitude");
  }

  // -------------------------------------------------------------------------
  // 3d: two hex blocks pressed together, uniform compression. The contact
  // pressure is the applied traction and the blocks shorten like two
  // uni-axially stressed bars in series.
  // -------------------------------------------------------------------------
  {
    const std::filesystem::path hex_mesh = temp_dir / "fem_test_contact_two_hex.msh";
    {
      std::ofstream out(hex_mesh);
      out << two_hex_block_mesh_text(4, 4, 4, 10.0, 10.0, 10.0, /*gap=*/0.2);
      check(static_cast<bool>(out), "two-hex-block mesh written");
    }
    fem::Study study;
    study.module = fem::ModuleId::static_structural;
    study.mesh_path = hex_mesh.string();
    study.materials["material_1"] = "E=1000;nu=0.3";
    study.materials["material_2"] = "E=1000;nu=0.3";
    study.boundary_conditions["boundary_1"] = "fixed-z";
    study.boundary_conditions["boundary_2"] = "contact";
    study.boundary_conditions["boundary_3"] = "fixed-x";
    study.boundary_conditions["boundary_5"] = "fixed-y";
    study.boundary_conditions["boundary_7"] = "contact";
    study.boundary_conditions["boundary_8"] = "traction=-10";
    study.boundary_conditions["boundary_9"] = "fixed-x";
    study.boundary_conditions["boundary_11"] = "fixed-y";
    study.solver_parameters["degree"] = "1";
    study.solver_parameters["load_steps"] = "3";
    study.solver_parameters["penalty"] = "10000";
    study.solver_parameters["contact_tolerance"] = "1e-8";
    study.solver_parameters["output"] = (temp_dir / "fem_contact_two_hex.vtu").string();

    fem::ContactMechanics<3> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "3d: solved");
    check(solver.slave_material() == 2, "3d: the upper block is the default slave");
    check(solver.minimum_gap() >= -1e-8, "3d: no penetration");
    const auto lower = solver.contact_resultant(1);
    const auto upper = solver.contact_resultant(2);
    // 10 MPa over the 10 x 10 mm interface.
    check(std::abs(lower[2] + upper[2]) <= 1e-6 * 1000.0,
          "3d: contact resultants are equal and opposite");
    check(std::abs(std::abs(upper[2]) - 1000.0) <= 1e-3 * 1000.0,
          "3d: contact resultant equals the applied load");
    check(std::abs(solver.maximum_contact_pressure() - 10.0) <= 1e-4 * 10.0,
          "3d: contact pressure equals the applied traction");

    const std::string vtu = read_file(study.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto displacement = data_array(vtu, "displacement");
    const unsigned int n_components =
        static_cast<unsigned int>(displacement.size() / (points.size() / 3));
    const double expected_uz = -0.2 - 10.0 / 1000.0 * 20.0;
    const double uz = field_at(points, displacement, n_components, 2, 5.0, 5.0, 20.2);
    check(std::abs(uz - expected_uz) <= 1e-4 * std::abs(expected_uz),
          "3d: top displacement matches two bars in series");
  }

  return failures == 0 ? 0 : 1;
}
