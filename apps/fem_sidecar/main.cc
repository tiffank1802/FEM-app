// Headless sidecar for the SolidCraft FEM handoff.
//
// Two modes share the same study pipeline (see docs/solidcraft-integration.md):
//
//  - `--watch DIR`: the SolidCraft plugin writes `<study>.study.json` (plus a
//    STEP file) into a shared folder. This program watches that folder, runs
//    the deal.II backend selected for each study, records the outcome as
//    `<study>.result.json` and renames the study to `.study.done.json` or
//    `.study.failed.json`. The original study file is never deleted.
//  - `--http PORT`: a small JSON job API for the UIs: `GET /api/health`,
//    `GET /api/backends`, `POST /api/studies` (body: a study document; the
//    study is queued and answered with 202, or run to completion with
//    `?wait=1`), `GET /api/studies` (the job list), `GET /api/studies/<id>`
//    (the job status or its result document) and
//    `GET /api/studies/<id>/outputs/<index>` (one solver output file). The
//    server binds 127.0.0.1 and enables CORS so a page served from another
//    local port can call it.

#include <deal.II/base/mpi.h>

#include <fem/backends/backend_registry.h>
#include <fem/runtime/study_runner.h>
#include <fem/solvers/acoustics.h>
#include <fem/solvers/combustion.h>
#include <fem/solvers/conjugate_heat_transfer.h>
#include <fem/solvers/contact.h>
#include <fem/solvers/finite_strain.h>
#include <fem/solvers/fsi.h>
#include <fem/solvers/heat_transfer.h>
#include <fem/solvers/linear_elasticity.h>
#include <fem/solvers/magnetostatics.h>
#include <fem/solvers/magnetostatics3d.h>
#include <fem/solvers/maxwell.h>
#include <fem/solvers/modal_analysis.h>
#include <fem/solvers/parallel_acoustics.h>
#include <fem/solvers/parallel_conjugate_heat_transfer.h>
#include <fem/solvers/parallel_contact.h>
#include <fem/solvers/parallel_elasticity.h>
#include <fem/solvers/parallel_heat_transfer.h>
#include <fem/solvers/parallel_magnetostatics.h>
#include <fem/solvers/parallel_maxwell.h>
#include <fem/solvers/parallel_modal_analysis.h>
#include <fem/solvers/parallel_plasticity.h>
#include <fem/solvers/parallel_stokes.h>
#include <fem/solvers/plasticity.h>
#include <fem/solvers/stokes.h>
#include <fem/solvers/two_phase_flow.h>
#include <fem/study/study_json.h>

#include <httplib.h>

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <csignal>
#include <cstddef>
#include <cstdio>
#include <deque>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <utility>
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
  int http_port = -1; // -1: HTTP mode disabled; 0: the OS picks a free port
  std::string http_bind = "127.0.0.1"; // interface the HTTP API binds to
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
  std::string id; // HTTP mode: the id the result is stored under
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
/// The order is the module default: BackendRegistry::backend_for(module)
/// returns the first registered backend supporting the module, so the
/// original eleven stay first and keep their defaults. A study overrides the
/// default with the solver parameter `backend=<id>`.
///
/// Templated solvers are registered for the dimensions they actually
/// implement: 3D in general, 2D where the header documents a 2D-only
/// prototype (Magnetostatics, Maxwell, FSI, CHT and their parallel variants)
/// and 3D only for the Nedelec Magnetostatics3D and ParallelPlasticity. A
/// wrong-dimension registration would only fail later, inside run(), so the
/// dimension is chosen here from the instantiations each translation unit
/// compiles.
///
/// The parallel variants are registered too: MPI is initialised by main() and
/// a one-rank MPI_COMM_WORLD is a valid parallel communicator, so
/// `backend=dealii-parallel-<solver>` selects the distributed
/// implementation while `dealii-<solver>` selects the serial one.
void register_backends(fem::BackendRegistry &registry, Probes &probes, std::ostream &warn) {
  // The original eleven: their registration order fixes the module defaults.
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

  // The rest of the SolverBackend implementations in src/solvers.
  add_backend<fem::FiniteStrainElasticity<3>>(registry, probes, warn,
                                              "FiniteStrainElasticity<3>");
  add_backend<fem::Magnetostatics3D<3>>(registry, probes, warn, "Magnetostatics3D<3>");
  add_backend<fem::Combustion<3>>(registry, probes, warn, "Combustion<3>");
  add_backend<fem::TwoPhaseFlow<3>>(registry, probes, warn, "TwoPhaseFlow<3>");

  add_backend<fem::ParallelElasticity<3>>(registry, probes, warn, "ParallelElasticity<3>");
  add_backend<fem::ParallelHeatTransfer<3>>(registry, probes, warn, "ParallelHeatTransfer<3>");
  add_backend<fem::ParallelModalAnalysis<3>>(registry, probes, warn,
                                             "ParallelModalAnalysis<3>");
  add_backend<fem::ParallelAcoustics<3>>(registry, probes, warn, "ParallelAcoustics<3>");
  add_backend<fem::ParallelMagnetostatics<2>>(registry, probes, warn,
                                              "ParallelMagnetostatics<2>");
  add_backend<fem::ParallelMaxwell<2>>(registry, probes, warn, "ParallelMaxwell<2>");
  add_backend<fem::ParallelStokes<3>>(registry, probes, warn, "ParallelStokes<3>");
  add_backend<fem::ParallelContact<3>>(registry, probes, warn, "ParallelContact<3>");
  add_backend<fem::ParallelPlasticity<3>>(registry, probes, warn, "ParallelPlasticity<3>");
  add_backend<fem::ParallelConjugateHeatTransfer<2>>(registry, probes, warn,
                                                      "ParallelConjugateHeatTransfer<2>");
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

/// Serialises an outcome to the result document.
///
/// The watcher writes it next to the study (`study` field); the HTTP service
/// returns it to the client and stores it by `id` (no study path exists there).
std::string outcome_json(const StudyOutcome &outcome) {
  std::ostringstream out;
  out << "{\n";
  if (!outcome.id.empty()) {
    out << "  \"id\": \"" << json_escape(outcome.id) << "\",\n";
  }
  if (!outcome.study_path.empty()) {
    out << "  \"study\": \"" << json_escape(outcome.study_path.string()) << "\",\n";
  }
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
  return out.str();
}

void write_result_json(const StudyOutcome &outcome) {
  std::ofstream file(outcome.result_path);
  if (!file) {
    throw std::runtime_error("cannot open " + outcome.result_path.string() + " for writing");
  }
  file << outcome_json(outcome);
  if (!file) {
    throw std::runtime_error("cannot write " + outcome.result_path.string());
  }
}

/// Runs one parsed study through the backend registry.
///
/// Shared by the file watcher and the HTTP service. @p base_dir resolves
/// relative mesh paths (the study document's directory, or the server's
/// working directory) and @p result_dir receives the default solver output.
/// Fills the run fields of @p outcome and never throws: a backend failure is
/// recorded as status "failed" with its error, like the watcher does.
void run_study(fem::BackendRegistry &registry, const Probes &probes, fem::Study study,
               const fs::path &base_dir, const fs::path &result_dir, const std::string &stem,
               const std::string &label, StudyOutcome &outcome, std::ostream &log) {
  try {
    // Select first: an unknown `backend` id is reported as such, even when the
    // rest of the study is broken. Honours the `backend=<id>` solver parameter
    // and falls back to the module default; StudyRunner selects the same
    // backend below.
    outcome.backend_id = registry.backend_for(study).info().id;

    std::error_code ec;
    fs::create_directories(result_dir, ec);
    if (ec) {
      throw std::runtime_error("cannot create output directory " + result_dir.string() + ": " +
                               ec.message());
    }

    // The plugin writes portable relative paths; they are relative to the
    // study document, not to the sidecar's working directory.
    if (fs::path mesh(study.mesh_path); mesh.is_relative()) {
      study.mesh_path = (base_dir / mesh).lexically_normal().string();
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

    fem::StudyRunner runner(registry);
    (void)runner.run(study);

    if (const auto probe = probes.find(outcome.backend_id); probe != probes.end()) {
      const RunReport report = probe->second();
      outcome.has_iterations = report.has_iterations;
      outcome.iterations = report.iterations;
      outcome.output_paths = report.output_paths;
    }
    outcome.status = "done";
    log << "done: " << label << " backend=" << outcome.backend_id;
    if (outcome.has_iterations) {
      log << " iterations=" << outcome.iterations;
    }
    log << '\n';
  } catch (const std::exception &error) {
    outcome.status = "failed";
    outcome.error = error.what();
    log << "failed: " << label << ": " << outcome.error << '\n';
  } catch (...) {
    outcome.status = "failed";
    outcome.error = "unknown error";
    log << "failed: " << label << ": unknown error\n";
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

    const fem::Study study = fem::study_from_json(study_path.string());
    run_study(registry, probes, study, parent, result_dir, stem, study_path.filename().string(),
              outcome, log);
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

std::string error_json(const std::string &message) {
  return "{\"error\": \"" + json_escape(message) + "\"}\n";
}

/// The short job document of a study that has not finished yet.
std::string status_json(const std::string &id, const std::string &status) {
  return "{\"id\": \"" + json_escape(id) + "\", \"status\": \"" + json_escape(status) + "\"}\n";
}

/// Serialises the registered backends for the solver dropdown of a UI.
///
/// `description` is a one-line label built from the backend name, engine and
/// execution model; `modules` lists the module ids the backend accepts.
std::string backends_json(const fem::BackendRegistry &registry) {
  std::ostringstream out;
  out << "{\"backends\": [";
  bool first_backend = true;
  for (const fem::SolverBackend *backend : registry.list_backends()) {
    const fem::BackendInfo &info = backend->info();
    out << (first_backend ? "\n  " : ",\n  ");
    first_backend = false;
    out << "{\"id\": \"" << json_escape(info.id) << "\", \"name\": \"" << json_escape(info.name)
        << "\", \"engine\": \"" << json_escape(info.engine) << "\", \"execution\": \""
        << json_escape(fem::to_string(info.execution)) << "\", \"modules\": [";
    for (std::size_t i = 0; i < info.supported_modules.size(); ++i) {
      if (i != 0) {
        out << ", ";
      }
      out << '"' << json_escape(fem::to_string(info.supported_modules[i])) << '"';
    }
    out << "], \"description\": \""
        << json_escape(info.name + " (" + info.engine + ", " + fem::to_string(info.execution) + ")")
        << "\"}";
  }
  out << "\n]}\n";
  return out.str();
}

/// Hands solver jobs to the thread that called MPI_Init.
///
/// deal.II backends may call MPI even in a serial run, and with the default MPI
/// threading level those calls are only valid on the initializing thread. HTTP
/// handlers run on cpp-httplib worker threads, so they queue the job here; the
/// main loop executes the jobs one at a time in submission order, which also
/// keeps one solve at a time: the registered backend instances are not
/// thread-safe. A handler either returns right after queueing (asynchronous
/// job) or waits for its job to run (`?wait=1`).
class SolverQueue {
public:
  /// Queues @p job for the main thread and returns at once. Returns false when
  /// the server is stopping and the job was discarded.
  bool submit(std::function<void()> job) {
    std::lock_guard lock(mutex_);
    if (stop_) {
      return false;
    }
    jobs_.push_back(Job{std::move(job), nullptr});
    wake_.notify_all();
    return true;
  }

  /// Queues @p job and waits until the main thread ran it. Returns false when
  /// the server stopped before the job ran.
  bool run_on_main_thread(std::function<void()> job) {
    auto done = std::make_shared<bool>(false);
    std::unique_lock lock(mutex_);
    if (stop_) {
      return false;
    }
    jobs_.push_back(Job{std::move(job), done});
    wake_.notify_all();
    wake_.wait(lock, [&] { return *done || stop_; });
    return *done;
  }

  /// Main-loop side: runs the oldest queued job, waiting at most @p timeout
  /// for one. Returns false once stop() was called.
  bool execute_pending(std::chrono::milliseconds timeout = std::chrono::milliseconds(100)) {
    Job job;
    {
      std::unique_lock lock(mutex_);
      wake_.wait_for(lock, timeout, [this] { return !jobs_.empty() || stop_; });
      if (stop_) {
        return false;
      }
      if (jobs_.empty()) {
        return true;
      }
      job = std::move(jobs_.front());
      jobs_.pop_front();
    }
    job.run(); // run_study never throws
    {
      std::lock_guard lock(mutex_);
      if (job.done) {
        *job.done = true;
      }
    }
    wake_.notify_all();
    return true;
  }

  void stop() {
    {
      std::lock_guard lock(mutex_);
      stop_ = true;
      jobs_.clear();
    }
    wake_.notify_all();
  }

private:
  struct Job {
    std::function<void()> run;
    std::shared_ptr<bool> done; // null for asynchronous jobs
  };

  std::mutex mutex_;
  std::condition_variable wake_;
  std::deque<Job> jobs_;
  bool stop_ = false;
};

/// One study submitted over HTTP: its job status and, once finished, its
/// result document and the output files the client may download.
struct StudyRecord {
  std::string status; // "queued", "running", "done" or "failed"
  std::string document;
  std::vector<std::string> output_paths;
};

/// Studies of the HTTP service, kept in memory for the life of the process.
///
/// Every transition replaces the stored document under the mutex: the HTTP
/// workers read it while the main thread moves the study through
/// queued -> running -> done/failed.
struct HttpState {
  HttpState(fem::BackendRegistry &registry_in, Probes &probes_in, const Options &options_in,
            SolverQueue &solver_in, std::ostream &log_in)
      : registry(registry_in), probes(probes_in), options(options_in), solver(solver_in),
        log(log_in) {}

  fem::BackendRegistry &registry;
  Probes &probes;
  const Options &options;
  SolverQueue &solver;
  std::ostream &log;

  std::mutex studies_mutex;
  std::map<std::string, StudyRecord> studies;
  std::vector<std::string> order; // ids in submission order, for the listing
  unsigned long next_id = 0;

  /// Registers a new study as queued and returns its id.
  std::string enqueue() {
    std::lock_guard lock(studies_mutex);
    const std::string id = std::to_string(++next_id);
    studies[id] = StudyRecord{"queued", status_json(id, "queued"), {}};
    order.push_back(id);
    return id;
  }

  void mark_running(const std::string &id) {
    std::lock_guard lock(studies_mutex);
    studies[id] = StudyRecord{"running", status_json(id, "running"), {}};
  }

  void finish(const StudyOutcome &outcome) {
    std::lock_guard lock(studies_mutex);
    studies[outcome.id] = StudyRecord{outcome.status, outcome_json(outcome), outcome.output_paths};
  }

  bool find(const std::string &id, std::string &document) {
    std::lock_guard lock(studies_mutex);
    const auto entry = studies.find(id);
    if (entry == studies.end()) {
      return false;
    }
    document = entry->second.document;
    return true;
  }

  /// `{"studies": [{"id": ..., "status": ...}, ...]}` in submission order.
  std::string list_json() {
    std::lock_guard lock(studies_mutex);
    std::string out = "{\"studies\": [";
    for (std::size_t i = 0; i < order.size(); ++i) {
      if (i != 0) {
        out += ", ";
      }
      const StudyRecord &record = studies[order[i]];
      out += "{\"id\": \"" + json_escape(order[i]) + "\", \"status\": \"" +
             json_escape(record.status) + "\"}";
    }
    out += "]}\n";
    return out;
  }

  /// Resolves the @p index-th output of a finished study. Returns the HTTP
  /// status to answer with: 200 and the path, 404 for an unknown study or
  /// index, 409 while the study is still queued or running.
  int output_path(const std::string &id, std::size_t index, std::string &path) {
    std::lock_guard lock(studies_mutex);
    const auto entry = studies.find(id);
    if (entry == studies.end()) {
      return 404;
    }
    const StudyRecord &record = entry->second;
    if (record.status != "done" && record.status != "failed") {
      return 409;
    }
    if (index >= record.output_paths.size()) {
      return 404;
    }
    path = record.output_paths[index];
    return 200;
  }
};

/// `?wait=1` (or `?wait=true`) asks POST /api/studies to answer with the
/// finished result instead of the queued job.
bool wants_blocking_run(const httplib::Request &request) {
  if (!request.has_param("wait")) {
    return false;
  }
  const std::string value = request.get_param_value("wait");
  return value == "1" || value == "true";
}

/// Serves the JSON API on 127.0.0.1 until SIGINT/SIGTERM.
///
/// Port 0 binds an ephemeral port; the bound port is printed so a supervisor
/// (or the test) can connect. Study runs are executed on this (main) thread by
/// SolverQueue while the HTTP workers only queue them and report their state.
int serve_http(const Options &options, fem::BackendRegistry &registry, Probes &probes,
               std::ostream &log) {
  httplib::Server server;
  SolverQueue solver;
  HttpState state(registry, probes, options, solver, log);

  // The page calling this API is served from another origin (for example the
  // Emscripten dev server on :8000), so every response carries CORS headers.
  server.set_default_headers(httplib::Headers{
      {"Access-Control-Allow-Origin", "*"},
      {"Access-Control-Allow-Methods", "GET, POST, OPTIONS"},
      {"Access-Control-Allow-Headers", "Content-Type"},
  });

  server.Options(R"(.*)", [](const httplib::Request &, httplib::Response &response) {
    response.status = 204;
  });

  server.Get("/api/health", [](const httplib::Request &, httplib::Response &response) {
    response.set_content(R"({"status":"ok"})", "application/json");
  });

  // The registry is only read after start-up, so no lock is needed here.
  const std::string backends_document = backends_json(registry);
  server.Get("/api/backends",
             [backends_document](const httplib::Request &, httplib::Response &response) {
               response.set_content(backends_document, "application/json");
             });

  server.Post(
      "/api/studies", [&state](const httplib::Request &request, httplib::Response &response) {
        fem::Study study;
        try {
          std::istringstream input(request.body);
          study = fem::study_from_json(input);
        } catch (const std::exception &error) {
          response.status = 400;
          response.set_content(error_json(error.what()), "application/json");
          return;
        }

        const std::string id = state.enqueue();
        const fs::path result_dir =
            state.options.output_dir.empty() ? fs::current_path() : state.options.output_dir;

        // The job outlives an asynchronous handler, so it owns its study copy.
        auto job = [&state, id, study = std::move(study), result_dir] {
          state.mark_running(id);
          state.log << "http: processing study " << id << '\n';
          StudyOutcome outcome;
          outcome.id = id;
          run_study(state.registry, state.probes, study, fs::current_path(), result_dir, id,
                    "study " + id, outcome, state.log);
          state.finish(outcome);
        };

        if (wants_blocking_run(request)) {
          if (!state.solver.run_on_main_thread(std::move(job))) {
            response.status = 503;
            response.set_content(error_json("sidecar is shutting down"), "application/json");
            return;
          }
          std::string document;
          (void)state.find(id, document);
          response.set_content(document, "application/json");
          return;
        }

        if (!state.solver.submit(std::move(job))) {
          response.status = 503;
          response.set_content(error_json("sidecar is shutting down"), "application/json");
          return;
        }
        response.status = 202;
        response.set_content(status_json(id, "queued"), "application/json");
      });

  server.Get("/api/studies", [&state](const httplib::Request &, httplib::Response &response) {
    response.set_content(state.list_json(), "application/json");
  });

  server.Get(R"(/api/studies/([A-Za-z0-9_-]+))",
             [&state](const httplib::Request &request, httplib::Response &response) {
               std::string document;
               if (!state.find(std::string(request.matches[1]), document)) {
                 response.status = 404;
                 response.set_content(error_json("unknown study id"), "application/json");
                 return;
               }
               response.set_content(document, "application/json");
             });

  // Only files listed in the result's `outputs` array are served: the index
  // selects one of them, so no client-supplied path reaches the file system.
  server.Get(
      R"(/api/studies/([A-Za-z0-9_-]+)/outputs/([0-9]{1,9}))",
      [&state](const httplib::Request &request, httplib::Response &response) {
        const std::string id(request.matches[1]);
        const std::size_t index = std::stoul(request.matches[2].str());
        std::string path;
        const int status = state.output_path(id, index, path);
        if (status == 404) {
          response.status = 404;
          response.set_content(error_json("unknown study id or output index"), "application/json");
          return;
        }
        if (status == 409) {
          response.status = 409;
          response.set_content(error_json("study " + id + " has not finished"), "application/json");
          return;
        }
        if (!fs::is_regular_file(path)) {
          response.status = 404;
          response.set_content(error_json("output file is missing: " + path), "application/json");
          return;
        }
        response.set_file_content(path, "application/octet-stream");
      });

  int bound_port = options.http_port;
  if (options.http_port == 0) {
    bound_port = server.bind_to_any_port(options.http_bind);
    if (bound_port < 0) {
      std::cerr << "fem_sidecar: cannot bind an HTTP port on " << options.http_bind << '\n';
      return 1;
    }
  } else if (!server.bind_to_port(options.http_bind, options.http_port)) {
    std::cerr << "fem_sidecar: cannot bind HTTP port " << options.http_port << " on "
              << options.http_bind << '\n';
    return 1;
  }

  std::cout << "listening on http://" << options.http_bind << ":" << bound_port << std::endl;

  std::thread serving([&server] { server.listen_after_bind(); });
  while (g_interrupted == 0) {
    solver.execute_pending();
  }
  solver.stop();
  server.stop();
  serving.join();
  std::cout << "stopped" << std::endl;
  return 0;
}

void print_usage(std::ostream &out) {
  out << "usage: fem_sidecar --watch DIR [--output DIR] [--once] [--poll-ms N]\n"
         "       fem_sidecar --http PORT [--http-bind ADDR] [--output DIR]\n"
         "\n"
         "Runs the deal.II solver backend selected by a study document, either for\n"
         "*.study.json files in a watched folder or as a JSON API for the web UI.\n"
         "\n"
         "  --watch DIR    directory scanned for *.study.json (watcher mode)\n"
         "  --http PORT    serve the JSON API on PORT (0 picks a free port)\n"
         "  --http-bind ADDR  interface to bind (default 127.0.0.1; use 0.0.0.0\n"
         "                     inside a container with a published port)\n"
         "  --serve PORT   alias for --http\n"
         "  --output DIR   write solver output (and watcher result JSON) under DIR\n"
         "  --once         process the current studies and exit (watcher mode)\n"
         "  --poll-ms N    polling interval in milliseconds (default 1000)\n"
         "  --help         show this help\n"
         "\n"
         "HTTP API:\n"
         "  GET  /api/health          -> {\"status\":\"ok\"}\n"
         "  GET  /api/backends        -> {\"backends\":[{\"id\",\"modules\",...}]}\n"
         "  POST /api/studies         body: a study document; queues it and answers\n"
         "                            202 {\"id\",\"status\":\"queued\"}; with ?wait=1\n"
         "                            runs it and answers its result document\n"
         "  GET  /api/studies         -> {\"studies\":[{\"id\",\"status\"},...]}\n"
         "  GET  /api/studies/<id>    {\"id\",\"status\"} while queued/running, then\n"
         "                            the result document; 404 for an unknown id\n"
         "  GET  /api/studies/<id>/outputs/<index>\n"
         "                            the index-th file of the result's \"outputs\"\n"
         "                            (octet-stream); 404 unknown, 409 not finished\n"
         "\n"
         "Finished studies are renamed to <study>.study.done.json or\n"
         "<study>.study.failed.json; the original file is never deleted.\n";
}

bool parse_cli(int argc, char **argv, Options &options, bool &help, std::string &error) {
  for (int i = 1; i < argc; ++i) {
    const std::string argument = argv[i];
    if (argument == "--watch" || argument == "--output" || argument == "--poll-ms" ||
        argument == "--http" || argument == "--serve" || argument == "--http-bind") {
      if (i + 1 >= argc) {
        error = argument + " needs a value";
        return false;
      }
      const std::string value = argv[++i];
      if (argument == "--watch") {
        options.watch_dir = value;
      } else if (argument == "--output") {
        options.output_dir = value;
      } else if (argument == "--http-bind") {
        if (value.empty()) {
          error = "--http-bind needs a non-empty interface, for example 127.0.0.1 or 0.0.0.0";
          return false;
        }
        options.http_bind = value;
      } else if (argument == "--http" || argument == "--serve") {
        try {
          std::size_t consumed = 0;
          const long long port = std::stoll(value, &consumed);
          if (consumed != value.size() || port < 0 || port > 65535) {
            throw std::invalid_argument("not a port");
          }
          options.http_port = static_cast<int>(port);
        } catch (const std::exception &) {
          error = argument + " needs a port between 0 and 65535, got '" + value + "'";
          return false;
        }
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
  if (!help) {
    if (options.http_port >= 0 && !options.watch_dir.empty()) {
      error = "choose one mode: --watch DIR or --http PORT";
      return false;
    }
    if (options.http_port >= 0 && options.once) {
      error = "--once only applies to --watch";
      return false;
    }
    if (options.http_port < 0 && options.watch_dir.empty()) {
      error = "--watch DIR or --http PORT is required";
      return false;
    }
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

    if (options.http_port >= 0) {
      return serve_http(options, registry, probes, std::cout);
    }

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
