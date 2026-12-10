#include <fem/backends/backend_registry.h>

#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

/// Minimal backend used to exercise the registry without a solver engine.
class FakeBackend final : public fem::SolverBackend {
public:
  explicit FakeBackend(fem::BackendInfo info) : info_(std::move(info)) {}

  const fem::BackendInfo &info() const override { return info_; }

  void prepare(const fem::Study &study) override {
    prepared_ = study;
    state_ = "prepared";
  }

  void run() override { state_ = "running"; }

  void cancel() override { state_ = "cancelled"; }

  std::string status() const override { return state_; }

  const fem::Study &prepared() const { return prepared_; }

private:
  fem::BackendInfo info_;
  fem::Study prepared_;
  std::string state_ = "idle";
};

fem::BackendInfo make_info(std::string id, std::vector<fem::ModuleId> modules) {
  fem::BackendInfo info;
  info.name = id + " backend";
  info.engine = id + " engine";
  info.execution = fem::ExecutionModel::serial;
  info.supported_modules = std::move(modules);
  info.id = std::move(id);
  return info;
}

std::unique_ptr<FakeBackend> make_backend(fem::BackendInfo info) {
  return std::make_unique<FakeBackend>(std::move(info));
}

} // namespace

int main() {
  fem::BackendRegistry registry;

  check(registry.size() == 0, "a new registry is empty");
  check(registry.list_backends().empty(), "a new registry lists no backend");
  check(registry.find_backend("dealii") == nullptr, "unknown id is not found");

  registry.register_backend(
      make_backend(make_info("dealii", {fem::ModuleId::static_structural, fem::ModuleId::modal})));
  registry.register_backend(make_backend(make_info("openfoam", {fem::ModuleId::cfd})));

  check(registry.size() == 2, "two backends are registered");

  const fem::SolverBackend *dealii = registry.find_backend("dealii");
  check(dealii != nullptr, "registered backend is found by id");
  check(dealii->info().name == "dealii backend", "lookup preserves backend info");
  check(dealii->info().supports(fem::ModuleId::modal), "backend advertises its modules");
  check(!dealii->info().supports(fem::ModuleId::cfd), "backend rejects foreign modules");

  check(registry.find_backend("openfoam") != nullptr, "second backend is found by id");

  const fem::SolverBackend &cfd = registry.backend_for(fem::ModuleId::cfd);
  check(cfd.info().id == "openfoam", "module lookup returns the supporting backend");

  // Registration order decides which backend wins when two support a module.
  registry.register_backend(make_backend(make_info("kratos", {fem::ModuleId::modal})));
  check(registry.backend_for(fem::ModuleId::modal).info().id == "dealii",
        "the first registered backend supporting a module wins");

  bool threw = false;
  try {
    registry.register_backend(make_backend(make_info("dealii", {})));
  } catch (const std::invalid_argument &) {
    threw = true;
  }
  check(threw, "duplicate id is rejected");
  check(registry.size() == 3, "a rejected registration stores nothing");

  threw = false;
  try {
    registry.register_backend(make_backend(make_info("", {})));
  } catch (const std::invalid_argument &) {
    threw = true;
  }
  check(threw, "empty id is rejected");

  threw = false;
  try {
    registry.register_backend(nullptr);
  } catch (const std::invalid_argument &) {
    threw = true;
  }
  check(threw, "null backend is rejected");
  check(registry.size() == 3, "failed registrations do not change the registry");

  threw = false;
  std::string message;
  try {
    registry.backend_for(fem::ModuleId::optimization);
  } catch (const std::runtime_error &error) {
    threw = true;
    message = error.what();
  }
  check(threw, "missing module throws");
  check(message.find("optimization") != std::string::npos,
        "missing module error names the module");

  const auto listing = registry.list_backends();
  check(listing.size() == 3, "list returns every backend");
  check(listing.front()->info().id == "dealii", "list keeps registration order");
  check(listing.back()->info().id == "kratos", "list keeps the last registration");

  check(fem::to_string(fem::ExecutionModel::serial) == "serial", "serial has a label");
  check(fem::to_string(fem::ExecutionModel::mpi_gpu) == "mpi_gpu", "mpi_gpu has a label");

  // Explicit selection: the `backend` solver parameter picks by id, and
  // without it the module default (first registered) is used.
  {
    fem::Study study;
    study.module = fem::ModuleId::modal;
    study.mesh_path = "fixtures/2d/square.msh";
    study.materials = {{"domain", "steel"}};

    check(registry.backend_for(study).info().id == "dealii",
          "without a backend parameter the module default is selected");

    study.solver_parameters["backend"] = "kratos";
    check(registry.backend_for(study).info().id == "kratos",
          "the backend parameter selects by id, not by registration order");

    const fem::BackendRegistry &const_registry = registry;
    check(const_registry.backend_for(study).info().id == "kratos",
          "the const overload selects the same backend");

    study.solver_parameters["backend"] = "nonexistent";
    bool threw = false;
    std::string message;
    try {
      registry.backend_for(study);
    } catch (const std::invalid_argument &error) {
      threw = true;
      message = error.what();
    }
    check(threw, "an unknown backend id is rejected");
    check(message.find("nonexistent") != std::string::npos,
          "the unknown backend error names the requested id");
    check(message.find("dealii") != std::string::npos,
          "the unknown backend error lists the registered ids");

    study.solver_parameters["backend"] = "openfoam"; // registered for cfd only
    threw = false;
    message.clear();
    try {
      registry.backend_for(study);
    } catch (const std::invalid_argument &error) {
      threw = true;
      message = error.what();
    }
    check(threw, "a backend that does not support the module is rejected");
    check(message.find("openfoam") != std::string::npos &&
              message.find("modal") != std::string::npos,
          "the unsupported-module error names the backend and the module");
  }

  // The fake exercises the lifecycle hooks a real backend must implement.
  auto fake = make_backend(make_info("probe", {fem::ModuleId::thermal}));
  FakeBackend *probe = fake.get();
  registry.register_backend(std::move(fake));

  fem::Study study;
  study.module = fem::ModuleId::thermal;
  study.mesh_path = "fixtures/2d/square.msh";
  study.materials = {{"domain", "steel"}};

  check(probe->status() == "idle", "a fresh backend is idle");
  probe->prepare(study);
  check(probe->prepared().mesh_path == study.mesh_path, "prepare receives the study");
  probe->run();
  check(probe->status() == "running", "run moves the backend to running");
  probe->cancel();
  check(probe->status() == "cancelled", "cancel moves the backend to cancelled");

  return failures == 0 ? 0 : 1;
}
