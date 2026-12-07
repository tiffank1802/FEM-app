#include <local_fem_service.h>

#include <filesystem>
#include <iostream>
#include <string>

namespace {

int failures = 0;

void check(const bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

bool contains(const std::string &haystack, const std::string &needle) {
  return haystack.find(needle) != std::string::npos;
}

} // namespace

int main() {
  const std::filesystem::path fixture_dir = FIXTURE_DIR;
  const std::filesystem::path source = fixture_dir / "3d/plate_from_step.msh";

  // The solver writes the VTU next to the mesh, so run on a copy in a
  // temporary directory instead of dirtying the fixture tree.
  const std::filesystem::path work_dir =
      std::filesystem::temp_directory_path() / "fem_test_local_fem_service";
  std::filesystem::remove_all(work_dir);
  std::filesystem::create_directories(work_dir);
  const std::filesystem::path mesh_path = work_dir / source.filename();
  std::filesystem::copy_file(source, mesh_path);
  const std::filesystem::path vtu_path = work_dir / "plate_from_step.vtu";

  LocalFemService service;
  check(service.status() == "Ready", "initial status is Ready");
  check(service.iterations() == 0, "no iterations before the first solve");
  check(service.output_path().empty(), "no output path before the first solve");

  service.select_module("static_structural");
  check(contains(service.status(), "static_structural"),
        "select_module reports the selected module");

  service.open_step(mesh_path.string());
  check(contains(service.status(), mesh_path.string()), "open_step reports the path");

  service.generate_mesh();
  check(contains(service.status(), "6 boundary group(s)"),
        "generate_mesh reports the six boundary groups");
  check(contains(service.status(), "1 material group(s)"),
        "generate_mesh reports the material group");
  check(contains(service.status(), "follow-up"),
        "generate_mesh is honest about the missing Gmsh invocation");

  service.run_solver();
  check(contains(service.status(), "CG iterations"),
        "run_solver reports the iteration count");
  check(service.iterations() > 0, "the solve took at least one CG iteration");
  check(service.iterations() < 1000, "CG converged before the iteration cap");
  check(service.output_path() == vtu_path.string(),
        "run_solver reports the VTU path next to the mesh");
  check(std::filesystem::exists(vtu_path), "the VTU file was written");
  check(std::filesystem::file_size(vtu_path) > 0, "the VTU file is not empty");

  // Only the static-structural module is backed by the local solver.
  service.select_module("thermal");
  check(contains(service.status(), "not supported"),
        "an unsupported module is refused");

  // Unknown ids are reported, not thrown.
  service.select_module("does_not_exist");
  check(contains(service.status(), "does_not_exist"),
        "an unknown module id is reported");

  // A missing file is reported through status() and blocks the later steps.
  LocalFemService missing;
  missing.open_step((work_dir / "missing.step").string());
  check(contains(missing.status(), "not found"), "open_step reports a missing file");
  missing.generate_mesh();
  check(contains(missing.status(), "not found"),
        "generate_mesh reports the missing mesh source");
  missing.run_solver();
  check(contains(missing.status(), "not found"),
        "run_solver reports the missing mesh source");
  check(missing.iterations() == 0, "a failed solve keeps zero iterations");

  std::filesystem::remove_all(work_dir);
  return failures == 0 ? 0 : 1;
}
