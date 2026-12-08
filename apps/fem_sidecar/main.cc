// Headless sidecar for the SolidCraft FEM handoff.
//
// The SolidCraft plugin writes `<study>.study.json` (plus a STEP file) into a
// shared folder; see docs/solidcraft-integration.md. This program watches that
// folder, runs the deal.II backend selected for each study, records the outcome
// as `<study>.result.json` and renames the study to `.study.done.json` or
// `.study.failed.json`. The original study file is never deleted.

#include <deal.II/base/mpi.h>

#include <fem/backends/backend_registry.h>
#include <fem/runtime/study_runner.h>
#include <fem/solvers/acoustics.h>
#include <fem/solvers/conjugate_heat_transfer.h>
#include <fem/solvers/contact.h>
#include <fem/solvers/fsi.h>
#include <fem/solvers/heat_transfer.h>
#include <fem/solvers/linear_elasticity.h>
#include <fem/solvers/magnetostatics.h>
#include <fem/solvers/maxwell.h>
#include <fem/solvers/modal_analysis.h>
#include <fem/solvers/plasticity.h>
#include <fem/solvers/stokes.h>
#include <fem/study/study_json.h>

#include <algorithm>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr std::string_view kStudySuffix = ".study.json";

volatile std::sig_atomic_t g_interrupted = 0;

void handle_signal(int) { g_interrupted = 1; }

struct Options {
  fs::path watch_dir;
  fs::path output_dir; // empty: results are written beside the study
  bool once = false;
  std::chrono::milliseconds poll_interval{1000};
};

/// Metadata a backend exposes beyond the SolverBackend interface.
struct RunReport {
  bool has_iterations = false;
  unsigned int iterations = 0;
  std::vector<std::string> output_paths;
};

using RunProbe = std::function<RunReport()>;
using Probes = std::map<std::string, RunProbe>;

/// Outcome of one processed study.
struct StudyOutcome {
  fs::path study_path;
  fs::path result_path;
  std::string backend_id;
  std::string status; // "done" or "failed"
  std::string error;
  bool has_iterations = false;
  unsigned int iterations = 0;
  std::vector<std::string> output_paths;
};

/// Extracts the iteration count and output paths of a concrete backend.
///
/// The SolverBackend interface deliberately stays engine-free, so the extra
/// getters are probed here, next to the factory that knows the concrete type.
template <typename Backend> RunReport describe_run(const Backend &backend) {
  RunReport report;
  if constexpr (requires { backend.iterations(); }) {
    report.has_iterations = true;
    report.iterations = backend.iterations();
  } else if constexpr (requires { backend.newton_iterations(); }) {
    report.has_iterations = true;
    report.iterations = backend.newton_iterations();
  } else if constexpr (requires { backend.contact_iterations(); }) {
    report.has_iterations = true;
    report.iterations = backend.contact_iterations();
  } else if constexpr (requires { backend.coupling_iterations(); }) {
    report.has_iterations = true;
    report.iterations = backend.coupling_iterations();
  }

  if constexpr (requires { backend.output_path(); }) {
    if (!backend.output_path().empty()) {
      report.output_paths.push_back(backend.output_path());
    }
  }
  if constexpr (requires { backend.mode_output_paths(); }) {
    for (const std::string &path : backend.mode_output_paths()) {
      report.output_paths.push_back(path);
    }
  }
  if constexpr (requires { backend.solid_output_path(); }) {
    if (!backend.solid_output_path().empty()) {
      report.output_paths.push_back(backend.solid_output_path());
    }
  }
  return report;
}

template <typename Backend>
void add_backend(fem::BackendRegistry &registry, Probes &probes, std::ostream &warn,
                 const char *label) {
  try {
    auto owned = std::make_unique<Backend>();
    const std::string id = owned->info().id;
    Backend *backend = owned.get();
    registry.register_backend(std::move(owned));
    probes.emplace(id, [backend] { return describe_run(*backend); });
  } catch (const std::exception &error) {
    warn << "warning: skipping backend " << label << ": " << error.what() << '\n';
  }
}

/// Registers every solver backend the sidecar can run.
///
/// Templated solvers are registered for 3D, except the ones whose header
/// documents a 2D-only prototype (Magnetostatics, Maxwell, FSI, CHT): their
/// 3D run() throws, so a 3D study would only fail later.
void register_backends(fem::BackendRegistry &registry, Probes &probes, std::ostream &warn) {
  add_backend<fem::LinearElasticity<3>>(registry, probes, warn, "LinearElasticity<3>");
  add_backend<fem::HeatTransfer<3>>(registry, probes, warn, "HeatTransfer<3>");
  add_backend<fem::ModalAnalysis<3>>(registry, probes, warn, "ModalAnalysis<3>");
  add_backend<fem::Acoustics<3>>(registry, probes, warn, "Acoustics<3>");
  add_backend<fem::Magnetostatics<2>>(registry, probes, warn, "Magnetostatics<2>");
  add_backend<fem::Maxwell<2>>(registry, probes, warn, "Maxwell<2>");
  add_backend<fem::Stokes<3>>(registry, probes, warn, "Stokes<3>");
  add_backend<fem::FluidStructureInteraction<2>>(registry, probes, warn,
                                                 "FluidStructureInteraction<2>");
  add_backend<fem::Plasticity<3>>(registry, probes, warn, "Plasticity<3>");
  add_backend<fem::ContactMechanics<3>>(registry, probes, warn, "ContactMechanics<3>");
  add_backend<fem::ConjugateHeatTransfer<2>>(registry, probes, warn, "ConjugateHeatTransfer<2>");
}

std::string study_stem(const fs::path &study_path) {
  std::string name = study_path.filename().string();
  name.resize(name.size() - kStudySuffix.size());
  return name;
}

/// True for `*.study.json` files that are not already marked done or failed.
bool is_pending_study(const fs::path &study_path) {
  const std::string name = study_path.filename().string();
  if (name.size() <= kStudySuffix.size() ||
      name.compare(name.size() - kStudySuffix.size(), kStudySuffix.size(), kStudySuffix) != 0) {
    return false;
  }
  const std::string stem = study_stem(study_path);
  return !fs::exists(study_path.parent_path() / (stem + ".study.done.json")) &&
         !fs::exists(study_path.parent_path() / (stem + ".study.failed.json"));
}

std::string json_escape(const std::string &value) {
  std::string escaped;
  escaped.reserve(value.size());
  for (const char c : value) {
    switch (c) {
    case '"':
      escaped += "\\\"";
      break;
    case '\\':
      escaped += "\\\\";
      break;
    case '\b':
      escaped += "\\b";
      break;
    case '\f':
      escaped += "\\f";
      break;
    case '\n':
      escaped += "\\n";
      break;
    case '\r':
      escaped += "\\r";
      break;
    case '\t':
      escaped += "\\t";
      break;
    default:
      if (static_cast<unsigned char>(c) < 0x20) {
        char buffer[8];
        std::snprintf(buffer, sizeof(buffer), "\\u%04x", static_cast<unsigned char>(c));
        escaped += buffer;
      } else {
        escaped += c;
      }
      break;
    }
  }
  return escaped;
}

void write_result_json(const StudyOutcome &outcome) {
  std::ostringstream out;
  out << "{\n";
  out << "  \"study\": \"" << json_escape(outcome.study_path.string()) << "\",\n";
  out << "  \"backend\": \"" << json_escape(outcome.backend_id) << "\",\n";
  out << "  \"status\": \"" << json_escape(outcome.status) << "\",\n";
  if (outcome.has_iterations) {
    out << "  \"iterations\": " << outcome.iterations << ",\n";
  }
  out << "  \"outputs\": [";
  for (std::size_t i = 0; i < outcome.output_paths.size(); ++i) {
    if (i != 0) {
      out << ", ";
    }
    out << '"' << json_escape(outcome.output_paths[i]) << '"';
  }
  out << ']';
  if (!outcome.error.empty()) {
    out << ",\n  \"error\": \"" << json_escape(outcome.error) << '"';
  }
  out << "\n}\n";

  std::ofstream file(outcome.result_path);
  if (!file) {
    throw std::runtime_error("cannot open " + outcome.result_path.string() + " for writing");
  }
  file << out.str();
  if (!file) {
    throw std::runtime_error("cannot write " + outcome.result_path.string());
  }
}

StudyOutcome process_study(fem::BackendRegistry &registry, const Probes &probes,
                           const Options &options, const fs::path &study_path, std::ostream &log) {
  StudyOutcome outcome;
  outcome.study_path = study_path;

  const fs::path parent = study_path.parent_path();
  const fs::path relative_parent = study_path.lexically_relative(options.watch_dir).parent_path();
  const fs::path result_dir =
      options.output_dir.empty() ? parent : options.output_dir / relative_parent;
  const std::string stem = study_stem(study_path);
  outcome.result_path = result_dir / (stem + ".result.json");

  log << "processing " << study_path << '\n';

  try {
    std::error_code ec;
    fs::create_directories(result_dir, ec);
    if (ec) {
      throw std::runtime_error("cannot create output directory " + result_dir.string() + ": " +
                               ec.message());
    }

    fem::Study study = fem::study_from_json(study_path.string());

    // The plugin writes portable relative paths; they are relative to the
    // study document, not to the sidecar's working directory.
    if (fs::path mesh(study.mesh_path); mesh.is_relative()) {
      study.mesh_path = (parent / mesh).lexically_normal().string();
    }
    if (!fs::exists(study.mesh_path)) {
      throw std::runtime_error("mesh not found: " + study.mesh_path +
                               " (STEP meshing is not part of this sidecar)");
    }

    // Keep the solver outputs out of the watched/source folder unless the
    // study chooses a path explicitly.
    if (!study.solver_parameters.contains("output")) {
      study.solver_parameters["output"] = (result_dir / (stem + ".vtu")).string();
    }

    outcome.backend_id = registry.backend_for(study.module).info().id;

    fem::StudyRunner runner(registry);
    (void)runner.run(study);

    if (const auto probe = probes.find(outcome.backend_id); probe != probes.end()) {
      const RunReport report = probe->second();
      outcome.has_iterations = report.has_iterations;
      outcome.iterations = report.iterations;
      outcome.output_paths = report.output_paths;
    }
    outcome.status = "done";
    log << "done: " << study_path.filename() << " backend=" << outcome.backend_id;
    if (outcome.has_iterations) {
      log << " iterations=" << outcome.iterations;
    }
    log << '\n';
  } catch (const std::exception &error) {
    outcome.status = "failed";
    outcome.error = error.what();
    log << "failed: " << study_path.filename() << ": " << outcome.error << '\n';
  } catch (...) {
    outcome.status = "failed";
    outcome.error = "unknown error";
    log << "failed: " << study_path.filename() << ": unknown error\n";
  }

  try {
    write_result_json(outcome);
  } catch (const std::exception &error) {
    log << "warning: cannot write " << outcome.result_path << ": " << error.what() << '\n';
  }

  const fs::path marked =
      parent / (stem + (outcome.status == "done" ? ".study.done.json" : ".study.failed.json"));
  std::error_code ec;
  fs::rename(study_path, marked, ec);
  if (ec) {
    log << "warning: cannot mark " << study_path.filename() << " as " << marked.filename() << ": "
        << ec.message() << '\n';
  }

  return outcome;
}

std::vector<StudyOutcome> process_pending(fem::BackendRegistry &registry, const Probes &probes,
                                          const Options &options, std::ostream &log) {
  if (!fs::is_directory(options.watch_dir)) {
    throw std::runtime_error("watch directory does not exist: " + options.watch_dir.string());
  }

  std::vector<fs::path> studies;
  for (const auto &entry : fs::recursive_directory_iterator(
           options.watch_dir, fs::directory_options::skip_permission_denied)) {
    if (entry.is_regular_file() && is_pending_study(entry.path())) {
      studies.push_back(entry.path());
    }
  }
  std::sort(studies.begin(), studies.end());

  std::vector<StudyOutcome> outcomes;
  outcomes.reserve(studies.size());
  for (const fs::path &study : studies) {
    outcomes.push_back(process_study(registry, probes, options, study, log));
  }
  return outcomes;
}

void print_usage(std::ostream &out) {
  out << "usage: fem_sidecar --watch DIR [--output DIR] [--once] [--poll-ms N]\n"
         "\n"
         "Watches DIR for *.study.json files written by the SolidCraft plugin, runs the\n"
         "deal.II solver backend selected for each study and writes <study>.result.json.\n"
         "\n"
         "  --watch DIR    directory scanned for *.study.json (required)\n"
         "  --output DIR   write result JSON and default solver output under DIR\n"
         "  --once         process the current studies and exit\n"
         "  --poll-ms N    polling interval in milliseconds (default 1000)\n"
         "  --help         show this help\n"
         "\n"
         "Finished studies are renamed to <study>.study.done.json or\n"
         "<study>.study.failed.json; the original file is never deleted.\n";
}

bool parse_cli(int argc, char **argv, Options &options, bool &help, std::string &error) {
  for (int i = 1; i < argc; ++i) {
    const std::string argument = argv[i];
    if (argument == "--watch" || argument == "--output" || argument == "--poll-ms") {
      if (i + 1 >= argc) {
        error = argument + " needs a value";
        return false;
      }
      const std::string value = argv[++i];
      if (argument == "--watch") {
        options.watch_dir = value;
      } else if (argument == "--output") {
        options.output_dir = value;
      } else {
        try {
          std::size_t consumed = 0;
          const long long milliseconds = std::stoll(value, &consumed);
          if (consumed != value.size() || milliseconds <= 0) {
            throw std::invalid_argument("not a positive integer");
          }
          options.poll_interval = std::chrono::milliseconds(milliseconds);
        } catch (const std::exception &) {
          error = "--poll-ms needs a positive integer, got '" + value + "'";
          return false;
        }
      }
    } else if (argument == "--once") {
      options.once = true;
    } else if (argument == "--help" || argument == "-h") {
      help = true;
    } else {
      error = "unknown argument '" + argument + "'";
      return false;
    }
  }
  if (!help && options.watch_dir.empty()) {
    error = "--watch DIR is required";
    return false;
  }
  return true;
}

/// Sleeps in small slices so that Ctrl-C stops the polling loop promptly.
void wait_for_poll(std::chrono::milliseconds interval) {
  const auto deadline = std::chrono::steady_clock::now() + interval;
  while (g_interrupted == 0) {
    const auto now = std::chrono::steady_clock::now();
    if (now >= deadline) {
      return;
    }
    const auto remaining = std::chrono::duration_cast<std::chrono::milliseconds>(deadline - now);
    std::this_thread::sleep_for(std::min(remaining, std::chrono::milliseconds(100)));
  }
}

} // namespace

int main(int argc, char **argv) {
  Options options;
  bool help = false;
  std::string error;
  if (!parse_cli(argc, argv, options, help, error)) {
    std::cerr << "fem_sidecar: " << error << '\n';
    print_usage(std::cerr);
    return 2;
  }
  if (help) {
    print_usage(std::cout);
    return 0;
  }

  // Modal analyses need initialized MPI/PETSc; every other backend runs a
  // serial solve inside this single rank.
  dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  std::signal(SIGINT, handle_signal);
  std::signal(SIGTERM, handle_signal);

  try {
    fem::BackendRegistry registry;
    Probes probes;
    register_backends(registry, probes, std::cerr);

    std::cout << "solver backends:";
    for (const fem::SolverBackend *backend : registry.list_backends()) {
      std::cout << ' ' << backend->info().id;
    }
    std::cout << std::endl;

    if (options.once) {
      process_pending(registry, probes, options, std::cout);
      return 0;
    }

    std::cout << "watching " << options.watch_dir << " (poll " << options.poll_interval.count()
              << " ms)" << std::endl;
    while (g_interrupted == 0) {
      process_pending(registry, probes, options, std::cout);
      wait_for_poll(options.poll_interval);
    }
    std::cout << "stopped" << std::endl;
  } catch (const std::exception &exception) {
    std::cerr << "fem_sidecar: " << exception.what() << '\n';
    return 1;
  }
  return 0;
}
