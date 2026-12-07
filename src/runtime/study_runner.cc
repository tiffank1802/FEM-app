#include <fem/runtime/study_runner.h>

#include <sstream>
#include <stdexcept>

namespace fem {

StudyRunner::StudyRunner(BackendRegistry &registry) : registry_(registry) {}

StudyResult StudyRunner::run(const Study &study) {
  std::ostringstream error;
  if (!study.validate(error)) {
    throw std::invalid_argument("invalid study: " + error.str());
  }

  SolverBackend &backend = registry_.backend_for(study.module);
  backend.prepare(study);
  backend.run();
  return {backend.info().id, backend.status()};
}

} // namespace fem
