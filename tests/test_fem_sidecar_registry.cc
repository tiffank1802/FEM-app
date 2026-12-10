// Registry coverage test of the fem_sidecar executable.
//
// It runs the real binary twice:
//
// 1. on an empty watch folder, to read the startup listing: every solver
//    backend the sidecar registers must be listed, in registration order
//    (that order defines the module defaults, so it is a contract);
// 2. on one small study per newly registered backend, each selecting its
//    backend explicitly with the `backend=<id>` solver parameter. A backend
//    without a cheap case is listed in `skipped` with the reason.
//
// The studies run in one sidecar process, like real work: all backends share
// the process and must not disturb each other.

#include <fem/io/json.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

int failures = 0;

void check(bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

std::string read_file(const fs::path &path) {
  std::ifstream input(path);
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

void write_file(const fs::path &path, const std::string &content) {
  std::ofstream output(path);
  if (!output) {
    throw std::runtime_error("cannot write " + path.string());
  }
  output << content;
}

/// Quotes a path for the POSIX shell used by std::system.
std::string shell_quote(const std::string &value) {
  std::string quoted = "'";
  for (const char c : value) {
    if (c == '\'') {
      quoted += "'\\''";
    } else {
      quoted += c;
    }
  }
  quoted += "'";
  return quoted;
}

std::string json_escape(const std::string &value) {
  std::string escaped;
  for (const char c : value) {
    switch (c) {
    case '"':
      escaped += "\\\"";
      break;
    case '\\':
      escaped += "\\\\";
      break;
    case '\n':
      escaped += "\\n";
      break;
    default:
      escaped += c;
      break;
    }
  }
  return escaped;
}

fem::detail::JsonValue read_json(const fs::path &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open " + path.string());
  }
  std::ostringstream text;
  text << input.rdbuf();
  return fem::detail::JsonParser(text.str()).parse_document();
}

std::string string_member(const fem::detail::JsonValue &object, const char *key) {
  const auto *member = fem::detail::find_member(object, key);
  if (member == nullptr || member->type != fem::detail::JsonValue::Type::String) {
    return {};
  }
  return member->string_value;
}

/// Runs the sidecar once on @p watch_dir, with stdout and stderr in @p log.
int run_sidecar(const fs::path &watch_dir, const fs::path &log) {
  const std::string command = shell_quote(SIDECAR_BIN) + " --watch " +
                              shell_quote(watch_dir.string()) + " --once > " +
                              shell_quote(log.string()) + " 2>&1";
  return std::system(command.c_str());
}

/// The ids of the startup "solver backends:" line, in listing order.
std::vector<std::string> listed_backends(const std::string &log) {
  std::istringstream lines(log);
  std::string line;
  while (std::getline(lines, line)) {
    const std::string marker = "solver backends:";
    if (line.rfind(marker, 0) != 0) {
      continue;
    }
    std::istringstream ids(line.substr(marker.size()));
    std::vector<std::string> listing;
    std::string id;
    while (ids >> id) {
      listing.push_back(id);
    }
    return listing;
  }
  return {};
}

using Pairs = std::map<std::string, std::string>;

std::string map_json(const Pairs &entries) {
  std::string out = "{";
  bool first = true;
  for (const auto &[name, value] : entries) {
    if (!first) {
      out += ", ";
    }
    first = false;
    out += '"' + json_escape(name) + "\": \"" + json_escape(value) + '"';
  }
  out += "}";
  return out;
}

std::string study_json(const std::string &module, const std::string &mesh_path,
                       const Pairs &materials, const Pairs &boundary_conditions,
                       const Pairs &solver_parameters) {
  return "{\n  \"module\": \"" + module + "\",\n  \"mesh_path\": \"" + mesh_path +
         "\",\n  \"materials\": " + map_json(materials) +
         ",\n  \"boundary_conditions\": " + map_json(boundary_conditions) +
         ",\n  \"solver_parameters\": " + map_json(solver_parameters) + "\n}\n";
}

/// Writes a structured hexahedron grid as MSH 2.2.
///
/// Every side of the cube gets its own boundary id (x- = 1, x+ = 2, y- = 3,
/// y+ = 4, z- = 5, z+ = 6) and every cell material id 1, like the fixtures.
/// Hand-written because deal.II's MSH writer emits volume cells only, and the
/// two-phase and 3D magnetostatics backends need hypercube cells with named
/// boundaries.
void write_hex_cube_mesh(const fs::path &path, const unsigned int cells_per_direction) {
  const unsigned int n = cells_per_direction;
  const unsigned int axis = n + 1;
  const auto node = [axis](const unsigned int i, const unsigned int j, const unsigned int k) {
    return 1 + i + axis * (j + axis * k);
  };

  // Boundary quads as {vertices, boundary id}; vertices may be in any order
  // (deal.II matches them as a sorted set).
  std::vector<std::pair<std::array<unsigned int, 4>, unsigned int>> faces;
  for (unsigned int k = 0; k < n; ++k) {
    for (unsigned int j = 0; j < n; ++j) {
      faces.push_back({{node(0, j, k), node(0, j + 1, k), node(0, j + 1, k + 1),
                        node(0, j, k + 1)},
                       1});
      faces.push_back({{node(n, j, k), node(n, j + 1, k), node(n, j + 1, k + 1),
                        node(n, j, k + 1)},
                       2});
    }
  }
  for (unsigned int k = 0; k < n; ++k) {
    for (unsigned int i = 0; i < n; ++i) {
      faces.push_back({{node(i, 0, k), node(i + 1, 0, k), node(i + 1, 0, k + 1),
                        node(i, 0, k + 1)},
                       3});
      faces.push_back({{node(i, n, k), node(i + 1, n, k), node(i + 1, n, k + 1),
                        node(i, n, k + 1)},
                       4});
    }
  }
  for (unsigned int j = 0; j < n; ++j) {
    for (unsigned int i = 0; i < n; ++i) {
      faces.push_back({{node(i, j, 0), node(i + 1, j, 0), node(i + 1, j + 1, 0),
                        node(i, j + 1, 0)},
                       5});
      faces.push_back({{node(i, j, n), node(i + 1, j, n), node(i + 1, j + 1, n),
                        node(i, j + 1, n)},
                       6});
    }
  }

  std::ostringstream out;
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n" << axis * axis * axis << '\n';
  for (unsigned int k = 0; k < axis; ++k) {
    for (unsigned int j = 0; j < axis; ++j) {
      for (unsigned int i = 0; i < axis; ++i) {
        out << node(i, j, k) << ' ' << i << ' ' << j << ' ' << k << '\n';
      }
    }
  }
  out << "$EndNodes\n$Elements\n" << faces.size() + n * n * n << '\n';

  unsigned int element = 1;
  for (const auto &[vertices, boundary] : faces) {
    out << element++ << " 3 2 " << boundary << ' ' << boundary;
    for (const unsigned int vertex : vertices) {
      out << ' ' << vertex;
    }
    out << '\n';
  }
  // Hexahedra in Gmsh vertex order. deal.II's MSH reader stores
  // cell.vertices[{0,1,5,4,2,3,7,6}[i]] = gmsh[i]; that permutation is its own
  // inverse, so a lexicographic cell v0..v7 is written as g[i] = v[local[i]].
  for (unsigned int k = 0; k < n; ++k) {
    for (unsigned int j = 0; j < n; ++j) {
      for (unsigned int i = 0; i < n; ++i) {
        const std::array<unsigned int, 8> v = {
            node(i, j, k),         node(i + 1, j, k),     node(i, j + 1, k),
            node(i + 1, j + 1, k), node(i, j, k + 1),     node(i + 1, j, k + 1),
            node(i, j + 1, k + 1), node(i + 1, j + 1, k + 1)};
        const std::array<unsigned int, 8> gmsh = {v[0], v[1], v[5], v[4],
                                                 v[2], v[3], v[7], v[6]};
        out << element++ << " 5 2 1 1";
        for (const unsigned int vertex : gmsh) {
          out << ' ' << vertex;
        }
        out << '\n';
      }
    }
  }
  out << "$EndElements\n";

  std::ofstream output(path);
  if (!output) {
    throw std::runtime_error("cannot write " + path.string());
  }
  output << out.str();
}

/// One small study: its file stem, the backend it must select and its JSON.
struct Case {
  std::string name;
  std::string backend;
  std::string document;
};

/// A newly registered backend with no cheap case, and why.
struct Skipped {
  std::string backend;
  std::string reason;
};

} // namespace

int main() {
  const fs::path fixture_dir = FIXTURE_DIR;
  const fs::path work =
      fs::temp_directory_path() /
      ("fem_sidecar_registry_test_" +
       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  fs::remove_all(work);
  fs::create_directories(work);

  // The studies live in their own folder, and the sidecar resolves relative
  // mesh paths beside the study document, so the meshes go there too.
  const fs::path studies_dir = work / "studies";
  fs::create_directories(studies_dir);

  // Meshes: the two fixtures and a structured hexahedron grid (the two-phase
  // and 3D magnetostatics backends need hypercube cells; the fixtures are
  // simplicial).
  fs::copy_file(fixture_dir / "3d/plate_from_step.msh", studies_dir / "plate.msh");
  fs::copy_file(fixture_dir / "2d/square.msh", studies_dir / "square.msh");
  write_hex_cube_mesh(studies_dir / "cube.msh", 4);

  // ---- 1. The full registry listing -------------------------------------
  //
  // Registration order is the module-default order: the eleven original
  // backends first, then the rest of src/solvers. Keep this list in sync with
  // register_backends() in apps/fem_sidecar/main.cc.
  const std::vector<std::string> expected_backends = {
      "dealii-elasticity",       "dealii-thermal",        "dealii-modal",
      "dealii-acoustics",        "dealii-magnetostatics", "dealii-maxwell",
      "dealii-stokes",           "dealii-fsi",            "dealii-plasticity",
      "dealii-contact",          "dealii-cht",            "dealii-finite-strain",
      "dealii-magnetostatics-3d", "dealii-combustion",     "dealii-two-phase-flow",
      "dealii-parallel-elasticity", "dealii-parallel-thermal",
      "dealii-parallel-modal",   "dealii-parallel-acoustics",
      "dealii-parallel-magnetostatics", "dealii-parallel-maxwell",
      "dealii-parallel-stokes",  "dealii-parallel-contact",
      "dealii-parallel-plasticity", "dealii-parallel-cht",
  };

  const fs::path empty_dir = work / "empty";
  fs::create_directories(empty_dir);
  const fs::path listing_log = work / "listing.log";
  check(run_sidecar(empty_dir, listing_log) == 0, "the sidecar exits with 0 on an empty folder");

  const std::vector<std::string> listing = listed_backends(read_file(listing_log));
  check(listing == expected_backends,
        "the startup listing names all " + std::to_string(expected_backends.size()) +
            " backends in registration order (got " + std::to_string(listing.size()) + ")");
  if (listing != expected_backends) {
    for (std::size_t i = 0; i < std::max(listing.size(), expected_backends.size()); ++i) {
      const std::string got = i < listing.size() ? listing[i] : "<missing>";
      const std::string want = i < expected_backends.size() ? expected_backends[i] : "<none>";
      if (got != want) {
        std::cerr << "  at " << i << ": got '" << got << "', expected '" << want << "'\n";
      }
    }
  }

  // ---- 2. One small case per newly registered backend -------------------
  //
  // Every case sets backend=<id>, so it also proves the explicit selection:
  // without it the first backend of the module would run instead.
  const Pairs no_boundaries;

  std::vector<Case> cases;
  cases.push_back({"finite-strain", "dealii-finite-strain",
                   study_json("static_structural", "plate.msh",
                              {{"domain", "E=210000;nu=0.3"}},
                              {{"boundary_3", "fixed"}, {"boundary_4", "traction=10"}},
                              {{"backend", "dealii-finite-strain"}, {"degree", "1"},
                               {"load_steps", "1"}})});
  cases.push_back({"combustion", "dealii-combustion",
                   study_json("multiphysics", "plate.msh",
                              {{"gas", "thermal_conductivity=0.01"}}, no_boundaries,
                              {{"backend", "dealii-combustion"}, {"A", "10"},
                               {"Ea", "5000"}, {"Q", "500"},
                               {"initial_temperature", "300"}, {"initial_fuel", "1"},
                               {"time_step", "0.001"}, {"end_time", "0.001"},
                               {"degree", "1"}})});
  cases.push_back({"two-phase-flow", "dealii-two-phase-flow",
                   study_json("cfd", "cube.msh",
                              {{"domain", "permeability=1; viscosity_wetting=1 Pa s; "
                                           "viscosity_nonwetting=1 Pa s"}},
                              {{"boundary_1", "pressure=1; saturation=1"},
                               {"boundary_2", "pressure=0"},
                               {"boundary_3", "no_flow"},
                               {"boundary_4", "no_flow"},
                               {"boundary_5", "no_flow"},
                               {"boundary_6", "no_flow"}},
                              {{"backend", "dealii-two-phase-flow"}, {"end_time", "0.01"},
                               {"time_step", "0.005"}})});
  cases.push_back({"magnetostatics-3d", "dealii-magnetostatics-3d",
                   study_json("electromagnetics", "cube.msh",
                              {{"domain", "relative_permeability=1"}}, no_boundaries,
                              {{"backend", "dealii-magnetostatics-3d"},
                               {"current_density", "1"}, {"tolerance", "1e-10"}})});
  cases.push_back({"parallel-elasticity", "dealii-parallel-elasticity",
                   study_json("static_structural", "plate.msh",
                              {{"domain", "E=210000;nu=0.3"}},
                              {{"boundary_1", "fixed"}, {"boundary_2", "traction=100"}},
                              {{"backend", "dealii-parallel-elasticity"}, {"degree", "1"},
                               {"tolerance", "1e-12"}})});
  cases.push_back({"parallel-thermal", "dealii-parallel-thermal",
                   study_json("thermal", "plate.msh",
                              {{"domain", "thermal_conductivity=1"}},
                              {{"boundary_1", "fixed"}, {"boundary_2", "flux=10"}},
                              {{"backend", "dealii-parallel-thermal"}, {"degree", "1"},
                               {"tolerance", "1e-12"}})});
  cases.push_back({"parallel-modal", "dealii-parallel-modal",
                   study_json("modal", "plate.msh",
                              {{"domain", "E=210000;nu=0.3;rho=7.85e-9"}},
                              {{"boundary_1", "fixed"}},
                              {{"backend", "dealii-parallel-modal"}, {"degree", "1"},
                               {"num_modes", "1"}, {"tolerance", "1e-8"}})});
  cases.push_back({"parallel-acoustics", "dealii-parallel-acoustics",
                   study_json("acoustics", "cube.msh",
                              {{"domain", "speed_of_sound=343"}}, no_boundaries,
                              {{"backend", "dealii-parallel-acoustics"}, {"degree", "1"},
                               {"num_modes", "1"}})});
  cases.push_back({"parallel-magnetostatics", "dealii-parallel-magnetostatics",
                   study_json("electromagnetics", "square.msh",
                              {{"domain", "relative_permeability=1"}}, no_boundaries,
                              {{"backend", "dealii-parallel-magnetostatics"},
                               {"current_density", "1"}, {"degree", "1"},
                               {"tolerance", "1e-12"}})});
  cases.push_back({"parallel-maxwell", "dealii-parallel-maxwell",
                   study_json("electromagnetics", "square.msh",
                              {{"domain", "relative_permittivity=1;relative_permeability=1"}},
                              no_boundaries,
                              {{"backend", "dealii-parallel-maxwell"}, {"degree", "1"},
                               {"num_modes", "1"}})});
  cases.push_back({"parallel-stokes", "dealii-parallel-stokes",
                   study_json("cfd", "plate.msh",
                              {{"domain", "dynamic_viscosity=1"}},
                              {{"boundary_1", "wall"}, {"boundary_2", "wall"},
                               {"boundary_3", "inlet=1"}, {"boundary_4", "outlet"},
                               {"boundary_5", "wall"}, {"boundary_6", "wall"}},
                              {{"backend", "dealii-parallel-stokes"}, {"degree", "2"}})});
  cases.push_back({"parallel-plasticity", "dealii-parallel-plasticity",
                   study_json("static_structural", "plate.msh",
                              {{"domain", "E=210000;nu=0.3;yield_stress=200;hardening=2000"}},
                              {{"boundary_3", "fixed"}, {"boundary_4", "traction=300"}},
                              {{"backend", "dealii-parallel-plasticity"}, {"degree", "1"},
                               {"load_steps", "2"}, {"tolerance", "1e-10"}})});

  // No cheap case: both need a bespoke multi-region study, and each is
  // covered end-to-end by its own solver test in the container.
  const std::vector<Skipped> skipped = {
      {"dealii-parallel-contact",
       "needs a contact pair (contact boundary + opposing body); covered by solvers.mpi_contact"},
      {"dealii-parallel-cht",
       "needs a two-subdomain fluid/solid mesh; covered by solvers.mpi_cht"},
  };

  for (const Skipped &entry : skipped) {
    std::cout << "skip " << entry.backend << ": " << entry.reason << '\n';
  }

  for (const Case &test_case : cases) {
    write_file(studies_dir / (test_case.name + ".study.json"), test_case.document);
  }

  const fs::path run_log = work / "run.log";
  check(run_sidecar(studies_dir, run_log) == 0, "the sidecar exits with 0 after the study run");

  for (const Case &test_case : cases) {
    const std::string label = test_case.name + " (" + test_case.backend + ")";
    const fs::path result_path = studies_dir / (test_case.name + ".result.json");
    check(fs::exists(result_path), label + ": result document exists");
    if (!fs::exists(result_path)) {
      continue;
    }
    const auto result = read_json(result_path);
    const std::string status = string_member(result, "status");
    const std::string error = string_member(result, "error");
    check(status == "done", label + ": solved (status '" + status + "'" +
                                (error.empty() ? "" : ", error: " + error) + ")");
    check(string_member(result, "backend") == test_case.backend,
          label + ": the result names the selected backend, not the module default");
  }

  if (failures == 0) {
    fs::remove_all(work);
  } else {
    std::cerr << "artifacts kept in " << work << '\n';
  }
  return failures == 0 ? 0 : 1;
}
