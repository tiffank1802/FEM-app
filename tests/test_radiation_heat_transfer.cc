// Tests of the surface-to-surface radiation capability of the deal.II heat
// transfer backend (see docs/verification.md, thermal section).
//
// 1. Two parallel plates with F = 1 against the analytical gray exchange
//    q = sigma (T1^4 - T2^4) / (1/eps1 + 1/eps2 - 1):
//    - the radiosity solve is fed the exact view-factor matrix of two
//      infinite plates,
//    - the Monte Carlo ray tracer recovers F = 1 on a rectangle whose side
//      walls reflect specularly (every ray launched from the top plate
//      reaches the bottom plate and vice versa).
// 2. Square cavity: every view-factor row sums to one and the computed
//    exchange satisfies reciprocity A_i F_ij = A_j F_ji (aggregated by
//    boundary).
// 3. Coupled conduction-radiation energy balance of a full backend run, on a
//    1D slab with a volumetric source where the exact solution is known:
//    T(y) = T_bottom + (f - q) y / k - f y^2 / (2k), with the radiative
//    boundary condition q = eps sigma (T_top^4 - T_bottom^4) (the top sees
//    only the black bottom wall because the side walls mirror). The Q2
//    solution represents it exactly, so the reactions of the backend must
//    match the analytical energy balance. A second run checks the hot/cold
//    cavity: surface temperatures between the Dirichlet values, enclosure
//    energy conservation and the VTU contents.

#include <fem/io/mesh_reader.h>
#include <fem/solvers/heat_transfer.h>
#include <fem/solvers/radiation.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/tria.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

int failures = 0;

void check(const bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

void check_close(const double value, const double expected, const double tolerance,
                 const std::string &what) {
  const double scale = std::max(std::abs(expected), 1e-30);
  check(std::abs(value - expected) <= tolerance * scale,
        what + ": got " + std::to_string(value) + ", expected " +
            std::to_string(expected));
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
  return std::string(std::istreambuf_iterator<char>(input),
                     std::istreambuf_iterator<char>());
}

/// Values of the VTU <DataArray> called @p name.
std::vector<double> parse_data_array(const std::string &vtu, const std::string &name) {
  const std::string needle = "Name=\"" + name + "\"";
  const auto name_position = vtu.find(needle);
  if (name_position == std::string::npos) {
    throw std::runtime_error("VTU has no data array named '" + name + "'");
  }
  const auto content_begin = vtu.find('>', name_position);
  const auto content_end = vtu.find("</DataArray>", content_begin);
  if (content_begin == std::string::npos || content_end == std::string::npos) {
    throw std::runtime_error("VTU data array '" + name + "' is truncated");
  }
  std::istringstream stream(
      vtu.substr(content_begin + 1, content_end - content_begin - 1));
  std::vector<double> values;
  double value = 0.0;
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

/// Boundary id of the first boundary face whose vertices all satisfy
/// @p on_face.
template <int dim>
dealii::types::boundary_id
find_boundary(const dealii::Triangulation<dim> &triangulation,
              const std::function<bool(const dealii::Point<dim> &)> &on_face) {
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (const unsigned int face_no : cell->face_indices()) {
      const auto face = cell->face(face_no);
      if (!face->at_boundary()) {
        continue;
      }
      bool matches = true;
      for (unsigned int v = 0; v < face->n_vertices(); ++v) {
        if (!on_face(face->vertex(v))) {
          matches = false;
          break;
        }
      }
      if (matches) {
        return face->boundary_id();
      }
    }
  }
  throw std::runtime_error("no boundary face matches");
}

template <int dim>
std::string write_mesh(const std::filesystem::path &path,
                       const dealii::Triangulation<dim> &triangulation) {
  std::ofstream output(path);
  if (!output) {
    throw std::runtime_error("cannot open '" + path.string() + "'");
  }
  dealii::GridOut grid_out;
  // Keep the boundary indicators: without explicit boundary faces they are
  // lost in the MSH round trip.
  grid_out.set_flags(dealii::GridOutFlags::Msh(/*write_faces=*/true,
                                              /*write_lines=*/true));
  grid_out.write_msh(triangulation, output);
  return path.string();
}

/// Row sum of a view-factor result, environment included.
double row_sum(const fem::ViewFactorResult &view, const std::size_t row) {
  double sum = view.environment[row];
  for (std::size_t j = 0; j < view.size(); ++j) {
    sum += view.view_factor(row, j);
  }
  return sum;
}

/// Analytical radiosities of the two parallel plates (F = 1), solved exactly.
std::array<double, 2> two_plate_radiosities(const double t1, const double t2,
                                            const double eps1, const double eps2) {
  const double sigma = fem::stefan_boltzmann;
  const double e1 = sigma * std::pow(t1, 4.0);
  const double e2 = sigma * std::pow(t2, 4.0);
  const double j1 = (eps1 * e1 + (1.0 - eps1) * eps2 * e2) /
                    (1.0 - (1.0 - eps1) * (1.0 - eps2));
  const double j2 = eps2 * e2 + (1.0 - eps2) * j1;
  return {j1, j2};
}

void check_two_plate_radiosity() {
  const double sigma = fem::stefan_boltzmann;
  const double t1 = 400.0;
  const double t2 = 300.0;

  // Gray plates, F = 1.
  {
    fem::GrayEnclosure enclosure;
    enclosure.emissivity = {0.8, 0.8};
    enclosure.temperature = {t1, t2};
    enclosure.view_factors = {0.0, 1.0, 1.0, 0.0};
    const fem::RadiositySolution result = fem::solve_gray_enclosure(enclosure);
    const double expected = sigma * (std::pow(t1, 4) - std::pow(t2, 4)) /
                            (1.0 / 0.8 + 1.0 / 0.8 - 1.0);
    check_close(result.net_flux[0], expected, 1e-10,
                "two plates: net flux of the hot plate");
    check(std::abs(result.net_flux[0] + result.net_flux[1]) <=
              1e-10 * std::abs(result.net_flux[0]),
          "two plates: equal areas exchange opposite fluxes");

    const auto [j1, j2] = two_plate_radiosities(t1, t2, 0.8, 0.8);
    check_close(result.radiosity[0], j1, 1e-10, "two plates: hot radiosity");
    check_close(result.radiosity[1], j2, 1e-10, "two plates: cold radiosity");
  }

  // One black plate: q = eps sigma (T1^4 - T2^4) on the gray side.
  {
    fem::GrayEnclosure enclosure;
    enclosure.emissivity = {1.0, 0.5};
    enclosure.temperature = {t1, t2};
    enclosure.view_factors = {0.0, 1.0, 1.0, 0.0};
    const fem::RadiositySolution result = fem::solve_gray_enclosure(enclosure);
    const double expected = sigma * (std::pow(t1, 4) - std::pow(t2, 4)) / 2.0;
    check_close(result.net_flux[0], expected, 1e-10,
                "two plates: black-to-gray exchange");
  }

  // Both plates black: the Stefan-Boltzmann difference exactly.
  {
    fem::GrayEnclosure enclosure;
    enclosure.emissivity = {1.0, 1.0};
    enclosure.temperature = {t1, t2};
    enclosure.view_factors = {0.0, 1.0, 1.0, 0.0};
    const fem::RadiositySolution result = fem::solve_gray_enclosure(enclosure);
    check_close(result.net_flux[0], sigma * (std::pow(t1, 4) - std::pow(t2, 4)),
                1e-12, "two plates: black-body exchange");
    check_close(result.irradiation[0], sigma * std::pow(t2, 4), 1e-12,
                "two plates: irradiation of the hot plate");
  }

  // Environment exchange: a single gray surface facing a black environment
  // at T_env, F_env = 1: q = eps sigma (T^4 - T_env^4).
  {
    fem::GrayEnclosure enclosure;
    enclosure.emissivity = {0.6};
    enclosure.temperature = {350.0};
    enclosure.view_factors = {0.0};
    enclosure.environment_view_factors = {1.0};
    enclosure.environment_temperature = 280.0;
    const fem::RadiositySolution result = fem::solve_gray_enclosure(enclosure);
    check_close(result.net_flux[0],
                0.6 * sigma * (std::pow(350.0, 4) - std::pow(280.0, 4)), 1e-10,
                "environment: net flux of a gray surface");
  }

  // Monte Carlo view factors on a rectangle: the side walls are specular, so
  // every ray from the top plate reaches the bottom plate and vice versa.
  dealii::Triangulation<2> triangulation;
  dealii::GridGenerator::subdivided_hyper_rectangle(
      triangulation, {8, 2}, dealii::Point<2>(0.0, 0.0),
      dealii::Point<2>(4.0, 1.0), /*colorize=*/true);
  const auto bottom = find_boundary<2>(
      triangulation, [](const dealii::Point<2> &point) { return point[1] == 0.0; });
  const auto top = find_boundary<2>(
      triangulation, [](const dealii::Point<2> &point) { return point[1] == 1.0; });

  fem::ViewFactorOptions options;
  options.rays = 2000;
  options.seed = 7;
  const fem::ViewFactorResult view =
      fem::compute_view_factors(triangulation, {bottom, top}, {}, options);
  check(view.size() == 16, "plates: 8 + 8 absorbing faces");
  for (std::size_t i = 0; i < view.size(); ++i) {
    check(std::abs(row_sum(view, i) - 1.0) < 1e-12,
          "plates: view-factor row " + std::to_string(i) + " sums to one");
    check(view.environment[i] == 0.0,
          "plates: no ray escapes a closed rectangle");
    for (std::size_t j = 0; j < view.size(); ++j) {
      if (view.boundary_ids[i] == view.boundary_ids[j]) {
        check(view.view_factor(i, j) == 0.0,
              "plates: a flat plate does not see itself");
      }
    }
  }
}

void check_square_cavity_view_factors() {
  dealii::Triangulation<2> triangulation;
  dealii::GridGenerator::subdivided_hyper_cube(triangulation, 4, 0.0, 1.0,
                                               /*colorize=*/true);

  fem::ViewFactorOptions options;
  options.rays = 20000;
  const fem::ViewFactorResult view =
      fem::compute_view_factors(triangulation, {0, 1, 2, 3}, {}, options);
  check(view.size() == 16, "cavity: 4 x 4 boundary faces");

  for (std::size_t i = 0; i < view.size(); ++i) {
    check(std::abs(row_sum(view, i) - 1.0) < 1e-12,
          "cavity: view-factor row " + std::to_string(i) + " sums to one");
  }

  // Reciprocity aggregated by boundary: A_I F_IJ = A_J F_JI.
  std::map<dealii::types::boundary_id, double> area;
  std::map<std::pair<dealii::types::boundary_id, dealii::types::boundary_id>,
           double>
      exchange;
  for (std::size_t i = 0; i < view.size(); ++i) {
    area[view.boundary_ids[i]] += view.areas[i];
    for (std::size_t j = 0; j < view.size(); ++j) {
      exchange[{view.boundary_ids[i], view.boundary_ids[j]}] +=
          view.areas[i] * view.view_factor(i, j);
    }
  }
  std::size_t checked = 0;
  for (const auto &[pair, value] : exchange) {
    const auto &[from, to] = pair;
    if (from >= to) {
      continue;
    }
    const double reverse = exchange[{to, from}];
    const double scale = std::max({std::abs(value), std::abs(reverse), 1e-12});
    check(std::abs(value - reverse) <= 0.05 * scale,
          "cavity: reciprocity A_" + std::to_string(from) + " F_" +
              std::to_string(from) + std::to_string(to) + " = A_" +
              std::to_string(to) + " F_" + std::to_string(to) +
              std::to_string(from) + " (" + std::to_string(value) + " vs " +
              std::to_string(reverse) + ")");
    ++checked;
  }
  check(checked == 6, "cavity: six boundary pairs checked");

  // The same geometry in 3D: a cube with all six sides absorbing.
  dealii::Triangulation<3> cube;
  dealii::GridGenerator::subdivided_hyper_cube(cube, 2, 0.0, 1.0,
                                              /*colorize=*/true);
  fem::ViewFactorOptions cube_options;
  cube_options.rays = 1000;
  const fem::ViewFactorResult cube_view = fem::compute_view_factors(
      cube, {0, 1, 2, 3, 4, 5}, {}, cube_options);
  check(cube_view.size() == 24, "3d cavity: 6 x 4 boundary faces");
  for (std::size_t i = 0; i < cube_view.size(); ++i) {
    check(std::abs(row_sum(cube_view, i) - 1.0) < 1e-12,
          "3d cavity: view-factor row " + std::to_string(i) + " sums to one");
  }
}

/// Hot/cold cavity: the radiating walls settle between the Dirichlet walls,
/// the closed enclosure exchanges no net energy and the VTU carries both
/// fields.
void check_hot_cold_cavity() {
  const std::filesystem::path directory = std::filesystem::temp_directory_path();
  const std::filesystem::path mesh_path =
      directory / "fem_test_radiation_cavity.msh";
  const std::filesystem::path output_path =
      directory / "fem_test_radiation_cavity.vtu";

  dealii::Triangulation<2> triangulation;
  dealii::GridGenerator::subdivided_hyper_cube(triangulation, 4, 0.0, 1.0,
                                               /*colorize=*/true);
  write_mesh(mesh_path, triangulation);

  fem::MeshReader<2> reader(triangulation);
  const fem::MeshMeta meta = reader.read(mesh_path.string());
  const auto name_of = [&meta](const dealii::types::boundary_id id) {
    const auto found = meta.boundary_names.find(static_cast<unsigned int>(id));
    if (found == meta.boundary_names.end()) {
      throw std::runtime_error("mesh metadata has no boundary " +
                              std::to_string(id));
    }
    return found->second;
  };
  const auto left_id = find_boundary<2>(
      triangulation, [](const dealii::Point<2> &point) { return point[0] == 0.0; });
  const auto right_id = find_boundary<2>(
      triangulation, [](const dealii::Point<2> &point) { return point[0] == 1.0; });
  const auto bottom_id = find_boundary<2>(
      triangulation, [](const dealii::Point<2> &point) { return point[1] == 0.0; });
  const auto top_id = find_boundary<2>(
      triangulation, [](const dealii::Point<2> &point) { return point[1] == 1.0; });
  const std::string left = name_of(left_id);
  const std::string right = name_of(right_id);
  const std::string bottom = name_of(bottom_id);
  const std::string top = name_of(top_id);
  check(left != right && left != bottom && left != top && right != bottom &&
            right != top && bottom != top,
        "cavity: the four sides keep distinct boundary names after the MSH round trip");

  const double hot = 500.0;
  const double cold = 300.0;

  fem::Study study;
  study.module = fem::ModuleId::thermal;
  study.mesh_path = mesh_path.string();
  study.materials["domain"] = "thermal_conductivity=1.0; emissivity=0.8";
  study.boundary_conditions[left] = "temperature=" + std::to_string(hot);
  study.boundary_conditions[right] = "temperature=" + std::to_string(cold);
  study.boundary_conditions[bottom] = "radiation";
  study.boundary_conditions[top] = "radiation";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["rays"] = "20000";
  study.solver_parameters["radiation_tolerance"] = "1e-10";
  study.solver_parameters["tolerance"] = "1e-12";
  study.solver_parameters["output"] = output_path.string();

  fem::HeatTransfer<2> solver;
  solver.prepare(study);
  solver.run();
  check(solver.status() == "solved", "cavity: status after run");

  const fem::SurfaceRadiation &radiation = solver.radiation();
  check(radiation.size() == 16, "cavity: 4 faces per side");
  check(radiation.iterations >= 1, "cavity: at least one radiation iteration");
  check(radiation.residual < 1e-10, "cavity: radiation converged");

  for (std::size_t s = 0; s < radiation.size(); ++s) {
    if (radiation.emissivity[s] >= 1.0) {
      continue; // Dirichlet walls are pinned
    }
    check(radiation.temperatures[s] > cold &&
              radiation.temperatures[s] < hot,
          "cavity: radiating wall " + std::to_string(s) +
              " between the Dirichlet walls (" +
              std::to_string(radiation.temperatures[s]) + ")");
  }

  // Energy of the radiosity solve. The Monte Carlo view factors have exact
  // row sums but only approximate reciprocity, so the area-weighted net
  // fluxes cancel to the Monte Carlo accuracy (measured ~0.2 percent).
  double net_exchange = 0.0;
  double absolute_exchange = 0.0;
  for (std::size_t s = 0; s < radiation.size(); ++s) {
    const double flow = radiation.areas[s] * radiation.net_fluxes[s];
    net_exchange += flow;
    absolute_exchange += std::abs(flow);
  }
  check(std::abs(net_exchange) <= 0.02 * absolute_exchange,
        "cavity: the enclosure exchanges no net energy (net " +
            std::to_string(net_exchange) + ", absolute " +
            std::to_string(absolute_exchange) + ")");

  // VTU: temperature and the cell radiative flux.
  const std::string vtu = read_file(output_path);
  const std::vector<double> temperature = parse_data_array(vtu, "temperature");
  const std::vector<double> flux = parse_data_array(vtu, "radiative_heat_flux");
  check(!temperature.empty(), "cavity: VTU has the temperature");
  check(flux.size() == temperature.size(),
        "cavity: VTU has one radiative flux value per temperature point");
  const auto [minimum, maximum] =
      std::minmax_element(temperature.begin(), temperature.end());
  check(*minimum >= cold - 1e-6 && *maximum <= hot + 1e-6,
        "cavity: VTU temperatures within the Dirichlet range");

  // A radiating surface without any Dirichlet anchor is rejected.
  {
    fem::Study broken = study;
    broken.boundary_conditions.erase(left);
    broken.boundary_conditions.erase(right);
    expect_throw(
        [&] {
          fem::HeatTransfer<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "Dirichlet", "cavity: no Dirichlet boundary");
  }

  // Invalid emissivities are rejected.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "emissivity=1.5";
    expect_throw(
        [&] {
          fem::HeatTransfer<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "emissivity", "cavity: emissivity above one");
  }

  // A zero ray count is rejected.
  {
    fem::Study broken = study;
    broken.solver_parameters["rays"] = "0";
    expect_throw(
        [&] {
          fem::HeatTransfer<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "rays", "cavity: zero rays");
  }
}

/// 1D conduction-radiation balance with a volumetric source.
///
/// A slab of unit thickness between a black Dirichlet wall at T_bottom
/// (y = 0) and a gray radiating wall at the top (y = 1); the side walls
/// mirror, so the top only sees the bottom and the view factor is exactly 1.
/// With a uniform source f:
///
///     T(y) = T_bottom + (f - q) y / k - f y^2 / (2 k),
///     q    = eps sigma (T_top^4 - T_bottom^4),
///     T_top = T_bottom + f / (2 k) - q / k.
///
/// The Q2 element represents this quadratic exactly, so the backend
/// temperature, net flux and reactions must match the analytical values.
void check_conduction_radiation_balance() {
  const std::filesystem::path directory = std::filesystem::temp_directory_path();
  const std::filesystem::path mesh_path =
      directory / "fem_test_radiation_balance.msh";
  const std::filesystem::path output_path =
      directory / "fem_test_radiation_balance.vtu";

  dealii::Triangulation<2> triangulation;
  dealii::GridGenerator::subdivided_hyper_cube(triangulation, 4, 0.0, 1.0,
                                               /*colorize=*/true);
  write_mesh(mesh_path, triangulation);

  fem::MeshReader<2> reader(triangulation);
  const fem::MeshMeta meta = reader.read(mesh_path.string());
  const auto name_of = [&meta](const dealii::types::boundary_id id) {
    const auto found = meta.boundary_names.find(static_cast<unsigned int>(id));
    if (found == meta.boundary_names.end()) {
      throw std::runtime_error("mesh metadata has no boundary " +
                              std::to_string(id));
    }
    return found->second;
  };
  const auto bottom_id = find_boundary<2>(
      triangulation, [](const dealii::Point<2> &point) { return point[1] == 0.0; });
  const auto top_id = find_boundary<2>(
      triangulation, [](const dealii::Point<2> &point) { return point[1] == 1.0; });

  const double conductivity = 1.0;
  const double emissivity = 0.8;
  const double source = 100.0; // W/m^3, domain volume 1
  const double bottom_temperature = 300.0;

  fem::Study study;
  study.module = fem::ModuleId::thermal;
  study.mesh_path = mesh_path.string();
  study.materials["domain"] =
      "thermal_conductivity=" + std::to_string(conductivity) +
      "; emissivity=" + std::to_string(emissivity);
  study.boundary_conditions[name_of(bottom_id)] =
      "temperature=" + std::to_string(bottom_temperature);
  study.boundary_conditions[name_of(top_id)] = "radiation";
  study.solver_parameters["degree"] = "2";
  study.solver_parameters["rays"] = "20000";
  study.solver_parameters["source"] = std::to_string(source);
  study.solver_parameters["radiation_tolerance"] = "1e-10";
  study.solver_parameters["tolerance"] = "1e-12";
  study.solver_parameters["output"] = output_path.string();

  fem::HeatTransfer<2> solver;
  solver.prepare(study);
  solver.run();
  check(solver.status() == "solved", "balance: status after run");

  // Analytical top temperature: bisection of
  // T - T_bottom - f / (2 k) + q(T) / k = 0 on [T_bottom, T_bottom + f / 2k].
  const auto radiative_flux = [&](const double temperature) {
    return emissivity * fem::stefan_boltzmann *
           (std::pow(temperature, 4.0) - std::pow(bottom_temperature, 4.0));
  };
  const auto residual = [&](const double temperature) {
    return temperature - bottom_temperature - source / (2.0 * conductivity) +
           radiative_flux(temperature) / conductivity;
  };
  double lower = bottom_temperature;
  double upper = bottom_temperature + source / (2.0 * conductivity);
  for (int i = 0; i < 200; ++i) {
    const double middle = 0.5 * (lower + upper);
    if (residual(middle) > 0.0) {
      upper = middle;
    } else {
      lower = middle;
    }
  }
  const double expected_top_temperature = 0.5 * (lower + upper);
  const double expected_flux = radiative_flux(expected_top_temperature);

  const fem::SurfaceRadiation &radiation = solver.radiation();
  check(radiation.size() == 8, "balance: 4 top + 4 bottom faces");
  for (std::size_t s = 0; s < radiation.size(); ++s) {
    if (radiation.emissivity[s] >= 1.0) {
      continue;
    }
    check_close(radiation.temperatures[s], expected_top_temperature, 1e-6,
                "balance: top temperature");
    check_close(radiation.net_fluxes[s], expected_flux, 1e-6,
                "balance: top radiative flux");
  }

  // Reactions: the top removes q, the bottom removes q - f (the source).
  const auto &flows = solver.boundary_heat_flows();
  check_close(flows.at(top_id), -expected_flux, 1e-6,
              "balance: top reaction");
  check_close(flows.at(bottom_id), expected_flux - source, 1e-6,
              "balance: bottom reaction");

  // The VTU carries both fields.
  const std::string vtu = read_file(output_path);
  check(!parse_data_array(vtu, "temperature").empty(),
        "balance: VTU has the temperature");
  check(!parse_data_array(vtu, "radiative_heat_flux").empty(),
        "balance: VTU has the radiative heat flux");
}

} // namespace

int main() {
  check_two_plate_radiosity();
  check_square_cavity_view_factors();
  check_hot_cold_cavity();
  check_conduction_radiation_balance();
  if (failures == 0) {
    std::cout << "radiation tests passed\n";
  }
  return failures == 0 ? 0 : 1;
}
