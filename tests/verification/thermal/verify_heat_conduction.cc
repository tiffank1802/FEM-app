// Verification case for the deal.II steady heat-conduction solver (THM-ANA-03).
//
// 2D Laplace benchmark on the unit square: T = 0 on three sides and T = 1 on
// the fourth (top). The analytical solution is the classical Fourier sine
// series (see README.md). The program generates a sequence of uniformly
// refined structured meshes, runs the solver on both the hypercube (FE_Q) and
// simplex (FE_SimplexP) paths, computes the L2 temperature error against the
// series with high-order quadrature and writes conduction_quad.csv /
// conduction_simplex.csv with the columns h, error, order.
//
// Expected order: 1 for P1 in L2. The Dirichlet data jumps at the two corners
// of the hot side, so the solution behaves like the polar angle there
// (T ~ (2/pi) theta plus a smooth remainder) and does not belong to H^1. The
// P1 L2 error is therefore limited to O(h); the naive smooth-solution
// expectation O(h^2) does not apply to this case.
//
// Usage: verify_heat_conduction <output-directory>
//
// The program writes the meshes, the VTU fields and the CSV tables to the
// output directory and exits nonzero when a built-in tolerance fails.

#include <fem/solvers/heat_transfer.h>
#include <fem/study/study.h>

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double pi = std::numbers::pi;
int failures = 0;

void check(const bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

std::string to_string(const double value) {
  std::ostringstream stream;
  stream << std::setprecision(17) << value;
  return stream.str();
}

std::string read_file(const std::filesystem::path &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open '" + path.string() + "'");
  }
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

template <typename Number> std::vector<Number> parse_numbers(const std::string &text) {
  std::istringstream stream(text);
  std::vector<Number> values;
  Number value{};
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

/// Content of the <DataArray> called @p name.
std::string data_array_by_name(const std::string &vtu, const std::string &name) {
  const auto position = vtu.find("Name=\"" + name + "\"");
  if (position == std::string::npos) {
    throw std::runtime_error("VTU has no data array named '" + name + "'");
  }
  const auto content_begin = vtu.find('>', position);
  const auto content_end = vtu.find("</DataArray>", content_begin);
  if (content_begin == std::string::npos || content_end == std::string::npos) {
    throw std::runtime_error("VTU data array '" + name + "' is truncated");
  }
  return vtu.substr(content_begin + 1, content_end - content_begin - 1);
}

/// Content of the <Points> coordinate array (it carries no Name attribute).
std::string points_array(const std::string &vtu) {
  const auto points = vtu.find("<Points>");
  const auto array = points == std::string::npos ? points : vtu.find("<DataArray", points);
  if (array == std::string::npos) {
    throw std::runtime_error("VTU has no <Points> data array");
  }
  const auto content_begin = vtu.find('>', array);
  const auto content_end = vtu.find("</DataArray>", content_begin);
  if (content_begin == std::string::npos || content_end == std::string::npos) {
    throw std::runtime_error("VTU <Points> data array is truncated");
  }
  return vtu.substr(content_begin + 1, content_end - content_begin - 1);
}

/// The plain-text VTU written by HeatTransfer: vertex coordinates,
/// temperature per vertex and the cell connectivity.
struct VtuData {
  std::vector<double> points;      // three components per vertex
  std::vector<double> temperature; // one component per vertex
  std::vector<long long> connectivity;
  std::vector<long long> offsets;
  std::vector<long long> types;
};

VtuData read_vtu(const std::filesystem::path &path) {
  const std::string vtu = read_file(path);
  VtuData data;
  data.points = parse_numbers<double>(points_array(vtu));
  data.temperature = parse_numbers<double>(data_array_by_name(vtu, "temperature"));
  data.connectivity = parse_numbers<long long>(data_array_by_name(vtu, "connectivity"));
  data.offsets = parse_numbers<long long>(data_array_by_name(vtu, "offsets"));
  data.types = parse_numbers<long long>(data_array_by_name(vtu, "types"));

  if (data.points.size() != 3 * data.temperature.size()) {
    throw std::runtime_error(path.string() + ": expected one 3d point per temperature value");
  }
  if (data.offsets.size() != data.types.size() || data.offsets.empty()) {
    throw std::runtime_error(path.string() + ": inconsistent cell offsets/types");
  }
  if (data.offsets.back() != static_cast<long long>(data.connectivity.size())) {
    throw std::runtime_error(path.string() + ": connectivity size does not match offsets");
  }
  return data;
}

/// Gauss-Legendre point and weight on [0, 1].
struct GaussPoint {
  double point;
  double weight;
};

const std::array<GaussPoint, 4> gauss4 = {{
    {0.06943184420297371, 0.1739274225687269},
    {0.33000947820757187, 0.3260725774312731},
    {0.6699905217924281, 0.3260725774312731},
    {0.9305681557970262, 0.1739274225687269},
}};

const std::array<GaussPoint, 3> gauss3 = {{
    {0.1127016653792583, 5.0 / 18.0},
    {0.5, 8.0 / 18.0},
    {0.8872983346207417, 5.0 / 18.0},
}};

/// Exact temperature of the benchmark at (x, y):
///
///   T(x, y) = sum_{n odd} 4/(n pi) sin(n pi x) sinh(n pi y) / sinh(n pi)
///
/// This is the Fourier sine series of the solution with T = 0 on y = 0,
/// x = 0, x = 1 and T = 1 on y = 1 (see README.md).
///
/// The sinh ratio is evaluated in the stable exponential form
///
///   sinh(a y)/sinh(a) = exp(-a (1-y)) (1 - exp(-2 a y)) / (1 - exp(-2 a))
///
/// with a = n pi, so no term overflows for any n. Terms decay like
/// exp(-a (1-y)); the sum stops once a term is below 1e-18 and the geometric
/// tail bound |term| / (1 - exp(-pi (1-y))) is negligible.
double exact_temperature(const double x, const double y) {
  if (1.0 - y < 1e-12) {
    return 1.0;
  }
  double total = 0.0;
  for (unsigned int k = 0; k < 1000000; ++k) {
    const unsigned int n = 2 * k + 1;
    const double a = n * pi;
    const double ratio =
        std::exp(-a * (1.0 - y)) * (1.0 - std::exp(-2.0 * a * y)) / (1.0 - std::exp(-2.0 * a));
    const double term = 4.0 / a * std::sin(a * x) * ratio;
    total += term;
    if (std::abs(term) < 1e-18 && a * (1.0 - y) > 40.0) {
      break;
    }
  }
  return total;
}

/// Integral of (T_h - T_exact)^2 over one triangle, collapsed Gauss rule.
double integrate_triangle(const std::array<std::array<double, 2>, 3> &points,
                          const std::array<double, 3> &temperature) {
  const double twice_area = std::abs((points[1][0] - points[0][0]) * (points[2][1] - points[0][1]) -
                                     (points[2][0] - points[0][0]) * (points[1][1] - points[0][1]));
  double sum = 0.0;
  for (const auto &gx : gauss4) {
    for (const auto &gy : gauss4) {
      const double xi = gx.point;
      const double eta = gy.point;
      // Collapsed coordinates: lambda_1 = xi, lambda_2 = eta (1 - xi),
      // lambda_0 = (1 - xi) (1 - eta).
      const double l0 = (1.0 - xi) * (1.0 - eta);
      const double l1 = xi;
      const double l2 = eta * (1.0 - xi);
      const double x = l0 * points[0][0] + l1 * points[1][0] + l2 * points[2][0];
      const double y = l0 * points[0][1] + l1 * points[1][1] + l2 * points[2][1];
      const double interpolated = l0 * temperature[0] + l1 * temperature[1] + l2 * temperature[2];
      const double jxw = twice_area * (1.0 - xi) * gx.weight * gy.weight;
      const double error = interpolated - exact_temperature(x, y);
      sum += error * error * jxw;
    }
  }
  return sum;
}

/// Integral of (T_h - T_exact)^2 over one quadrilateral, 3x3 Gauss rule with
/// the bilinear map.
double integrate_quad(const std::array<std::array<double, 2>, 4> &points,
                      const std::array<double, 4> &temperature) {
  double sum = 0.0;
  for (const auto &gx : gauss3) {
    for (const auto &gy : gauss3) {
      const double xi = gx.point;
      const double eta = gy.point;
      const std::array<double, 4> shape = {
          {(1.0 - xi) * (1.0 - eta), xi * (1.0 - eta), xi * eta, (1.0 - xi) * eta}};
      const std::array<double, 4> dxi = {{-(1.0 - eta), (1.0 - eta), eta, -eta}};
      const std::array<double, 4> deta = {{-(1.0 - xi), -xi, xi, (1.0 - xi)}};

      double x = 0.0;
      double y = 0.0;
      double dx_dxi = 0.0;
      double dy_dxi = 0.0;
      double dx_deta = 0.0;
      double dy_deta = 0.0;
      double interpolated = 0.0;
      for (std::size_t i = 0; i < 4; ++i) {
        x += shape[i] * points[i][0];
        y += shape[i] * points[i][1];
        dx_dxi += dxi[i] * points[i][0];
        dy_dxi += dxi[i] * points[i][1];
        dx_deta += deta[i] * points[i][0];
        dy_deta += deta[i] * points[i][1];
        interpolated += shape[i] * temperature[i];
      }
      const double jacobian = std::abs(dx_dxi * dy_deta - dx_deta * dy_dxi);
      const double error = interpolated - exact_temperature(x, y);
      sum += error * error * jacobian * gx.weight * gy.weight;
    }
  }
  return sum;
}

/// L2 norm of T_h - T_exact over all cells of the VTU.
double l2_error(const VtuData &vtu) {
  double error_squared = 0.0;
  for (std::size_t cell = 0; cell < vtu.types.size(); ++cell) {
    const auto begin = cell == 0 ? 0 : static_cast<std::size_t>(vtu.offsets[cell - 1]);
    const auto end = static_cast<std::size_t>(vtu.offsets[cell]);
    const std::size_t n_vertices = end - begin;

    std::array<std::array<double, 2>, 4> points{};
    std::array<double, 4> temperature{};
    for (std::size_t vertex = 0; vertex < n_vertices; ++vertex) {
      const auto index = static_cast<std::size_t>(vtu.connectivity[begin + vertex]);
      points[vertex] = {{vtu.points[3 * index], vtu.points[3 * index + 1]}};
      temperature[vertex] = vtu.temperature[index];
    }

    // VTK cell types: 5 = triangle, 9 = quad.
    if (vtu.types[cell] == 5 && n_vertices == 3) {
      const std::array<std::array<double, 2>, 3> triangle_points = {
          {points[0], points[1], points[2]}};
      const std::array<double, 3> triangle_temperature = {
          {temperature[0], temperature[1], temperature[2]}};
      error_squared += integrate_triangle(triangle_points, triangle_temperature);
    } else if (vtu.types[cell] == 9 && n_vertices == 4) {
      error_squared += integrate_quad(points, temperature);
    } else {
      throw std::runtime_error("unsupported VTU cell (type " + std::to_string(vtu.types[cell]) +
                               ", " + std::to_string(n_vertices) + " vertices)");
    }
  }
  return std::sqrt(error_squared);
}

/// Structured unit-square mesh in Gmsh MSH 2.2 ASCII format.
///
/// Boundary ids: 1 = bottom (y = 0), 2 = right (x = 1), 3 = top (y = 1),
/// 4 = left (x = 0). The domain material id is 1. With @p triangles each grid
/// cell is split into two right triangles, otherwise it is one quad.
void write_unit_square(const std::filesystem::path &path, const unsigned int n,
                       const bool triangles) {
  const auto node = [n](const unsigned int i, const unsigned int j) { return j * (n + 1) + i + 1; };

  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out << std::setprecision(17);
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n5\n"
      << "1 1 \"bottom\"\n"
      << "1 2 \"right\"\n"
      << "1 3 \"top\"\n"
      << "1 4 \"left\"\n"
      << "2 1 \"domain\"\n"
      << "$EndPhysicalNames\n";

  out << "$Nodes\n" << (n + 1) * (n + 1) << '\n';
  for (unsigned int j = 0; j <= n; ++j) {
    for (unsigned int i = 0; i <= n; ++i) {
      out << node(i, j) << ' ' << static_cast<double>(i) / n << ' ' << static_cast<double>(j) / n
          << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int cells_per_cell = triangles ? 2U : 1U;
  const unsigned int n_lines = 4 * n;
  out << "$Elements\n" << n * n * cells_per_cell + n_lines << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < n; ++i) {
    line(node(i, 0), node(i + 1, 0), 1); // bottom
    line(node(n, i), node(n, i + 1), 2); // right
    line(node(i + 1, n), node(i, n), 3); // top
    line(node(0, i + 1), node(0, i), 4); // left
  }

  for (unsigned int j = 0; j < n; ++j) {
    for (unsigned int i = 0; i < n; ++i) {
      const unsigned int a = node(i, j);
      const unsigned int b = node(i + 1, j);
      const unsigned int c = node(i + 1, j + 1);
      const unsigned int d = node(i, j + 1);
      if (triangles) {
        out << element++ << " 2 2 1 0 " << a << ' ' << b << ' ' << c << '\n';
        out << element++ << " 2 2 1 0 " << a << ' ' << c << ' ' << d << '\n';
      } else {
        out << element++ << " 3 2 1 0 " << a << ' ' << b << ' ' << c << ' ' << d << '\n';
      }
    }
  }
  out << "$EndElements\n";
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }
}

/// Runs one benchmark level and returns its L2 temperature error.
double run_level(const unsigned int n, const bool triangles,
                 const std::filesystem::path &output_dir) {
  const std::string stem = std::string(triangles ? "simplex" : "quad") + "_" + std::to_string(n);
  const std::filesystem::path mesh = output_dir / (stem + ".msh");
  write_unit_square(mesh, n, triangles);

  fem::Study study;
  study.module = fem::ModuleId::thermal;
  study.mesh_path = mesh.string();
  study.materials["domain"] = "thermal_conductivity=1.0";
  study.boundary_conditions["boundary_1"] = "fixed";         // y = 0
  study.boundary_conditions["boundary_2"] = "fixed";         // x = 1
  study.boundary_conditions["boundary_3"] = "temperature=1"; // y = 1
  study.boundary_conditions["boundary_4"] = "fixed";         // x = 0
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["tolerance"] = "1e-12";
  study.solver_parameters["output"] = (output_dir / (stem + ".vtu")).string();

  fem::HeatTransfer<2> solver;
  solver.prepare(study);
  solver.run();
  check(solver.status() == "solved", stem + ": solver status after run is 'solved'");
  check(solver.iterations() > 0, stem + ": CG took at least one iteration");

  return l2_error(read_vtu(output_dir / (stem + ".vtu")));
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 2) {
    std::cerr << "usage: verify_heat_conduction <output-directory>\n";
    return 2;
  }
  const std::filesystem::path output_dir = argv[1];
  std::filesystem::create_directories(output_dir);

  const std::vector<unsigned int> levels = {4, 8, 16, 32, 64};
  for (const bool triangles : {false, true}) {
    const std::string name = triangles ? "conduction_simplex" : "conduction_quad";
    std::ofstream csv(output_dir / (name + ".csv"));
    if (!csv) {
      throw std::runtime_error("cannot open output CSV for '" + name + "'");
    }
    csv << std::setprecision(17);
    csv << "h,error,order\n";

    double previous_h = 0.0;
    double previous_error = 0.0;
    for (const unsigned int n : levels) {
      const double h = 1.0 / n;
      const double error = run_level(n, triangles, output_dir);
      check(std::isfinite(error) && error > 0.0, name + ": L2 error is positive");

      csv << h << ',' << error << ',';
      if (previous_error > 0.0) {
        check(error < previous_error, name + ": error decreases with refinement");
        const double order = std::log(previous_error / error) / std::log(previous_h / h);
        csv << order;
        // The corner data jump limits the P1 L2 rate to 1 (see README.md).
        check(order > 0.9,
              name + ": observed order is at least first order (got " + to_string(order) + ")");
      }
      csv << '\n';
      previous_h = h;
      previous_error = error;
    }
    check(csv.good(), name + ": convergence CSV written");
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all heat conduction verification checks passed\n";
  return 0;
}
