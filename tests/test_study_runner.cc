#include <fem/runtime/study_runner.h>

#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

template <typename Function>
void check_throws(Function &&function, const char *what, const std::string &needle) {
  try {
    function();
  } catch (const std::exception &exception) {
    const std::string message = exception.what();
    if (message.find(needle) == std::string::npos) {
      std::cerr << "FAIL: " << what << " (message: " << message << ")\n";
      ++failures;
    }
    return;
  }
  std::cerr << "FAIL: " << what << " (no exception)\n";
  ++failures;
}

class FakeBackend final : public fem::SolverBackend {
public:
  FakeBackend() {
    info_.id = "fake-thermal";
    info_.name = "Fake thermal";
    info_.engine = "fake";
    info_.supported_modules = {fem::ModuleId::thermal};
  }

  const fem::BackendInfo &info() const override { return info_; }

  void prepare(const fem::Study &study) override {
    ++prepare_calls;
    module = study.module;
    status_ = "prepared";
  }

  void run() override {
    ++run_calls;
    status_ = "solved";
  }

  void cancel() override { status_ = "cancelled"; }

  std::string status() const override { return status_; }

  int prepare_calls = 0;
  int run_calls = 0;
  fem::ModuleId module = fem::ModuleId::static_structural;

private:
  fem::BackendInfo info_;
  std::string status_ = "idle";
};

fem::Study valid_study() {
  fem::Study study;
  study.module = fem::ModuleId::thermal;
  study.mesh_path = "fixtures/3d/plate_from_step.msh";
  study.materials = {{"domain", "thermal_conductivity=1"}};
  return study;
}

} // namespace

int main() {
  fem::BackendRegistry registry;
  auto backend = std::make_unique<FakeBackend>();
  FakeBackend *fake = backend.get();
  registry.register_backend(std::move(backend));

  fem::StudyRunner runner(registry);
  const auto result = runner.run(valid_study());

  check(result.backend_id == "fake-thermal", "result names the backend");
  check(result.status == "solved", "result carries the backend status");
  check(fake->prepare_calls == 1, "prepare is called once");
  check(fake->run_calls == 1, "run is called once");
  check(fake->module == fem::ModuleId::thermal, "the study is handed to the backend");

  {
    fem::Study invalid = valid_study();
    invalid.mesh_path.clear();
    check_throws([&] { runner.run(invalid); }, "invalid study is rejected", "invalid study");
  }

  {
    fem::Study unsupported = valid_study();
    unsupported.module = fem::ModuleId::cfd;
    check_throws([&] { runner.run(unsupported); }, "unsupported module is rejected",
                 "no solver backend");
  }

  return failures == 0 ? 0 : 1;
}
