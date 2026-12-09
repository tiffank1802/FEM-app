// MPI-parallel linear elasticity against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_elasticity):
// - rank 0 computes the serial `LinearElasticity` reference and writes its VTU,
// - all ranks solve with `ParallelElasticity` on MPI_COMM_WORLD,
// - every rank solves again on MPI_COMM_SELF to check rank independence,
// - rank 0 compares the displacement fields of the serial VTU and of the
//   per-rank pieces of the parallel PVTU.
//
// Tolerances:
// - serial vs parallel strain energy and nodal displacement: relative 1e-5.
//   Both solvers converge the relative residual to 1e-12 (`tolerance` in the
//   study) but use different preconditioners (SSOR vs BoomerAMG) and
//   orderings, so the computed fields agree to solver accuracy, not bitwise.
// - 1 rank vs N ranks: relative 1e-8 on the displacement norm and strain
//   energy; the same PETSc solver runs on a different partition.

#include <fem/io/mesh_meta_json.h>
#include <fem/io/mesh_reader.h>
#include <fem/solvers/linear_elasticity.h>
#include <fem/solvers/parallel_elasticity.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/utilities.h>
#include <deal.II/grid/tria.h>

#include <zlib.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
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

void check_close(const double value, const double reference, const double relative_tolerance,
                 const std::string &what) {
  const double scale = std::max(std::abs(reference), std::numeric_limits<double>::min());
  const double relative_error = std::abs(value - reference) / scale;
  if (!(relative_error <= relative_tolerance)) {
    std::cerr << "FAIL: " << what << ": value " << value << " vs reference " << reference
              << " (relative error " << relative_error << " > " << relative_tolerance << ")\n";
    ++failures;
  }
}

using Point = std::array<double, 3>;
using Displacement = std::array<double, 3>;

std::uint32_t read_u32(const std::vector<unsigned char> &bytes, const std::size_t position) {
  return static_cast<std::uint32_t>(bytes[position]) |
         (static_cast<std::uint32_t>(bytes[position + 1]) << 8) |
         (static_cast<std::uint32_t>(bytes[position + 2]) << 16) |
         (static_cast<std::uint32_t>(bytes[position + 3]) << 24);
}

/// Decodes deal.II's DataArray payload: several independently padded base64
/// chunks (a header chunk followed by one zlib chunk) concatenated.
std::vector<unsigned char> decode_base64_chunks(const std::string &payload) {
  std::vector<unsigned char> bytes;
  std::string chunk;
  const auto flush = [&] {
    while (chunk.size() % 4 != 0) {
      chunk += '=';
    }
    const std::vector<unsigned char> part = dealii::Utilities::decode_base64(chunk);
    bytes.insert(bytes.end(), part.begin(), part.end());
    chunk.clear();
  };
  for (const char character : payload) {
    if (std::isspace(static_cast<unsigned char>(character)) != 0) {
      continue;
    }
    chunk += character;
    if (character == '=' && chunk.size() % 4 == 0) {
      flush();
    }
  }
  if (!chunk.empty()) {
    flush();
  }
  return bytes;
}

/// Inflates the concatenated zlib streams starting at @p position.
std::vector<unsigned char> inflate_streams(const std::vector<unsigned char> &raw,
                                           std::size_t position) {
  std::vector<unsigned char> bytes;
  std::array<unsigned char, 16384> buffer{};
  while (position < raw.size()) {
    z_stream stream{};
    stream.next_in = const_cast<Bytef *>(raw.data() + position);
    stream.avail_in = static_cast<uInt>(raw.size() - position);
    if (inflateInit(&stream) != Z_OK) {
      throw std::runtime_error("cannot initialize zlib");
    }
    int status = Z_OK;
    while (status == Z_OK) {
      stream.next_out = buffer.data();
      stream.avail_out = static_cast<uInt>(buffer.size());
      status = inflate(&stream, Z_NO_FLUSH);
      if (status != Z_OK && status != Z_STREAM_END) {
        inflateEnd(&stream);
        throw std::runtime_error("cannot inflate a VTU data block");
      }
      bytes.insert(bytes.end(), buffer.begin(),
                   buffer.begin() + (buffer.size() - stream.avail_out));
    }
    position += stream.total_in;
    inflateEnd(&stream);
  }
  return bytes;
}

/// Parses the DataArray whose opening tag starts at @p tag_position,
/// supporting deal.II's inline ASCII and compressed binary output.
std::vector<double> parse_data_array(const std::string &text, const std::size_t tag_position) {
  const std::size_t open_end = text.find('>', tag_position);
  const std::size_t close = text.find("</DataArray>", open_end);
  if (tag_position == std::string::npos || open_end == std::string::npos ||
      close == std::string::npos) {
    throw std::runtime_error("malformed DataArray in VTU");
  }
  const std::string tag = text.substr(tag_position, open_end - tag_position);
  const std::string content = text.substr(open_end + 1, close - open_end - 1);

  std::vector<double> values;
  if (tag.find("format=\"binary\"") == std::string::npos) {
    std::istringstream stream(content);
    double value = 0.0;
    while (stream >> value) {
      values.push_back(value);
    }
    return values;
  }

  // Binary header written by deal.II (DataOutBase::compress_array):
  // number of blocks, block size, last block size, compressed size. The
  // compressed data follows as a second base64 chunk.
  const std::vector<unsigned char> raw = decode_base64_chunks(content);
  if (raw.size() < 16 || read_u32(raw, 0) != 1) {
    throw std::runtime_error("unsupported VTU binary header");
  }
  const std::vector<unsigned char> bytes = inflate_streams(raw, 16);

  if (tag.find("type=\"Float64\"") != std::string::npos) {
    for (std::size_t i = 0; i + 8 <= bytes.size(); i += 8) {
      double value = 0.0;
      std::memcpy(&value, bytes.data() + i, 8);
      values.push_back(value);
    }
  } else if (tag.find("type=\"Float32\"") != std::string::npos) {
    for (std::size_t i = 0; i + 4 <= bytes.size(); i += 4) {
      float value = 0.0f;
      std::memcpy(&value, bytes.data() + i, 4);
      values.push_back(value);
    }
  } else {
    throw std::runtime_error("unsupported DataArray type in VTU");
  }
  return values;
}

/// Reads the `displacement` point data of a VTU file written by deal.II,
/// keyed by point coordinate.
std::map<Point, Displacement> read_displacement(const std::filesystem::path &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open '" + path.string() + "'");
  }
  const std::string text{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};

  const std::size_t points_tag = text.find("<Points>");
  if (points_tag == std::string::npos) {
    throw std::runtime_error("no <Points> in '" + path.string() + "'");
  }
  const std::vector<double> coordinates =
      parse_data_array(text, text.find("<DataArray", points_tag));
  if (coordinates.size() % 3 != 0) {
    throw std::runtime_error("point coordinates are not 3d in '" + path.string() + "'");
  }
  const std::size_t n_points = coordinates.size() / 3;

  const std::size_t name_tag = text.find("Name=\"displacement\"");
  if (name_tag == std::string::npos) {
    throw std::runtime_error("no displacement field in '" + path.string() + "'");
  }
  const std::vector<double> values = parse_data_array(text, text.rfind("<DataArray", name_tag));
  if (values.size() != 3 * n_points) {
    throw std::runtime_error("displacement field size mismatch in '" + path.string() + "'");
  }

  std::map<Point, Displacement> result;
  // The serial reference is ASCII Float64 while the parallel pieces are
  // binary Float32. Round the key coordinates so the same mesh vertex maps to
  // the same key on both sides; 1e-4 mm is far below any mesh feature.
  constexpr double point_rounding = 1e-4;
  const auto quantize = [](const double value) {
    return std::round(value / point_rounding) * point_rounding;
  };
  for (std::size_t i = 0; i < n_points; ++i) {
    const Point point{{quantize(coordinates[3 * i]), quantize(coordinates[3 * i + 1]),
                       quantize(coordinates[3 * i + 2])}};
    const Displacement displacement{{values[3 * i], values[3 * i + 1], values[3 * i + 2]}};
    const auto [entry, inserted] = result.emplace(point, displacement);
    if (!inserted) {
      // A point shared by two pieces must carry the same displacement.
      for (unsigned int d = 0; d < 3; ++d) {
        if (std::abs(entry->second[d] - displacement[d]) > 1e-12) {
          throw std::runtime_error("inconsistent displacement at a shared point in '" +
                                   path.string() + "'");
        }
      }
    }
  }
  return result;
}

void merge(std::map<Point, Displacement> &target, const std::map<Point, Displacement> &source) {
  for (const auto &[point, displacement] : source) {
    target.emplace(point, displacement);
  }
}

/// Relative L2 and maximum difference of two nodal displacement fields,
/// compared at the points of @p reference.
std::array<double, 2> displacement_difference(const std::map<Point, Displacement> &reference,
                                              const std::map<Point, Displacement> &candidate) {
  double reference_square = 0.0;
  double difference_square = 0.0;
  double max_reference = 0.0;
  double max_difference = 0.0;
  for (const auto &[point, value] : reference) {
    const auto found = candidate.find(point);
    if (found == candidate.end()) {
      throw std::runtime_error("a serial point is missing from the parallel output");
    }
    double point_square = 0.0;
    double point_difference_square = 0.0;
    for (unsigned int d = 0; d < 3; ++d) {
      point_square += value[d] * value[d];
      const double difference = found->second[d] - value[d];
      point_difference_square += difference * difference;
    }
    reference_square += point_square;
    difference_square += point_difference_square;
    max_reference = std::max(max_reference, std::sqrt(point_square));
    max_difference = std::max(max_difference, std::sqrt(point_difference_square));
  }
  return std::array<double, 2>{{std::sqrt(difference_square / std::max(reference_square, 1e-300)),
                                max_difference / std::max(max_reference, 1e-300)}};
}

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  const std::filesystem::path fixture_dir = FIXTURE_DIR;
  const std::string mesh_path = (fixture_dir / "3d/plate_from_step.msh").string();
  // Written below the build directory so the artifacts survive the run.
  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_elasticity_output";
  std::filesystem::create_directories(temp);

  // MeshReader reports numeric boundary names ("boundary_<id>"); the fixture
  // sidecar carries the Gmsh names. Resolve "bottom"/"top" through the sidecar
  // so the study speaks the same vocabulary as the serial solver test.
  const fem::MeshMeta sidecar =
      fem::read_mesh_meta_json((fixture_dir / "3d/plate_from_step.json").string());
  dealii::Triangulation<3> triangulation;
  fem::MeshReader<3> reader(triangulation);
  const fem::MeshMeta meta = reader.read(mesh_path);

  const auto boundary_name = [&](const std::string &wanted) {
    for (const auto &[id, name] : sidecar.boundary_names) {
      if (name == wanted) {
        const auto found = meta.boundary_names.find(id);
        if (found != meta.boundary_names.end()) {
          return found->second;
        }
      }
    }
    throw std::runtime_error("fixture has no boundary named '" + wanted + "'");
  };

  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = mesh_path;
  study.materials["domain"] = "E=210000;nu=0.3";
  study.boundary_conditions[boundary_name("bottom")] = "fixed";
  study.boundary_conditions[boundary_name("top")] = "traction=100";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["tolerance"] = "1e-12";

  // Serial reference on rank 0.
  const std::filesystem::path serial_output = temp / "fem_test_mpi_elasticity_serial.vtu";
  double serial_energy = 0.0;
  if (rank == 0) {
    fem::Study serial_study = study;
    serial_study.solver_parameters["output"] = serial_output.string();
    fem::LinearElasticity<3> serial_solver;
    serial_solver.prepare(serial_study);
    serial_solver.run();
    check(serial_solver.status() == "solved", "serial reference solves");
    check(serial_solver.strain_energy() > 0.0, "serial reference has positive strain energy");
    serial_energy = serial_solver.strain_energy();
  }
  serial_energy = dealii::Utilities::MPI::broadcast(comm, serial_energy, 0);

  // Parallel solve on the full communicator.
  const std::filesystem::path parallel_output = temp / "fem_test_mpi_elasticity_world.vtu";
  double world_energy = 0.0;
  double world_norm = 0.0;
  std::string pvtu_path;
  unsigned int world_iterations = 0;
  double world_initial_residual = 0.0;
  double world_final_residual = 0.0;
  {
    fem::Study parallel_study = study;
    parallel_study.solver_parameters["output"] = parallel_output.string();

    fem::ParallelElasticity<3> parallel_solver(comm);
    check(parallel_solver.info().id == "dealii-parallel-elasticity", "backend id");
    check(parallel_solver.info().engine == "dealii", "backend engine");
    check(parallel_solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(parallel_solver.info().supports(fem::ModuleId::static_structural),
          "backend supports static_structural");
    check(parallel_solver.status() == "idle", "initial status is idle");

    parallel_solver.prepare(parallel_study);
    check(parallel_solver.status() == "prepared", "status after prepare");
    parallel_solver.run();
    check(parallel_solver.status() == "solved", "status after parallel run");
    check(parallel_solver.iterations() > 0, "parallel CG took at least one iteration");
    check(parallel_solver.iterations() < 1000, "parallel CG converged before the cap");
    check(parallel_solver.initial_residual() > 0.0, "parallel initial residual is positive");
    check(std::isfinite(parallel_solver.final_residual()), "parallel final residual is finite");
    check(parallel_solver.final_residual() <= 1e-11 * parallel_solver.initial_residual(),
          "parallel residual is reduced to the requested tolerance");
    check(parallel_solver.strain_energy() > 0.0, "parallel strain energy is positive");
    check(parallel_solver.displacement_l2_norm() > 0.0, "parallel displacement norm is positive");

    world_energy = parallel_solver.strain_energy();
    world_norm = parallel_solver.displacement_l2_norm();
    pvtu_path = parallel_solver.output_path();
    world_iterations = parallel_solver.iterations();
    world_initial_residual = parallel_solver.initial_residual();
    world_final_residual = parallel_solver.final_residual();
  }

  check_close(world_energy, serial_energy, 1e-5,
              "parallel strain energy matches the serial reference");

  // The parallel PVTU master record and its pieces.
  check(pvtu_path.ends_with(".pvtu"), "parallel output path is a PVTU record");
  if (rank == 0) {
    check(std::filesystem::exists(pvtu_path), "PVTU master record exists");
    std::ifstream master(pvtu_path);
    const std::string record{std::istreambuf_iterator<char>(master),
                             std::istreambuf_iterator<char>()};
    check(record.find("displacement") != std::string::npos,
          "PVTU record has the displacement field");
    check(record.find("von_mises") != std::string::npos, "PVTU record has the von Mises field");
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = std::filesystem::path(pvtu_path).stem().string() + "_rank" +
                                std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos,
            "PVTU record references piece '" + piece + "'");
      check(std::filesystem::exists(std::filesystem::path(pvtu_path).parent_path() / piece),
            "PVTU piece '" + piece + "' exists");
    }
  }

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
  double self_energy = 0.0;
  double self_norm = 0.0;
  {
    fem::Study self_study = study;
    self_study.solver_parameters["output"] =
        (temp / ("fem_test_mpi_elasticity_self_" + std::to_string(rank) + ".vtu")).string();
    fem::ParallelElasticity<3> self_solver(MPI_COMM_SELF);
    self_solver.prepare(self_study);
    self_solver.run();
    check(self_solver.status() == "solved", "1-rank solve solves");
    self_energy = self_solver.strain_energy();
    self_norm = self_solver.displacement_l2_norm();

    const double norm_difference =
        dealii::Utilities::MPI::max(std::abs(self_norm - world_norm), comm);
    const double energy_difference =
        dealii::Utilities::MPI::max(std::abs(self_energy - world_energy), comm);
    check(norm_difference <= 1e-8 * world_norm,
          "1-rank and " + std::to_string(n_ranks) + "-rank displacement norms agree");
    check(energy_difference <= 1e-8 * std::abs(world_energy),
          "1-rank and " + std::to_string(n_ranks) + "-rank strain energies agree");
  }

  // Serial vs parallel displacement field, read back from the VTU output.
  if (rank == 0) {
    const std::map<Point, Displacement> serial = read_displacement(serial_output);
    std::map<Point, Displacement> parallel;
    for (unsigned int process = 0; process < n_ranks; ++process) {
      merge(parallel, read_displacement(std::filesystem::path(pvtu_path).parent_path() /
                                        (std::filesystem::path(pvtu_path).stem().string() +
                                         "_rank" + std::to_string(process) + ".vtu")));
    }
    check(!serial.empty(), "serial VTU has displacement points");
    check(!parallel.empty(), "parallel VTU has displacement points");
    check(parallel.size() == serial.size(), "parallel output covers the serial points (" +
                                                std::to_string(parallel.size()) + " vs " +
                                                std::to_string(serial.size()) + ")");
    const std::array<double, 2> difference = displacement_difference(serial, parallel);
    check(difference[0] <= 1e-5, "relative L2 displacement difference serial vs parallel (" +
                                     std::to_string(difference[0]) + ")");
    check(difference[1] <= 1e-5, "relative max displacement difference serial vs parallel (" +
                                     std::to_string(difference[1]) + ")");

    std::cout << "[mpi_elasticity] ranks=" << n_ranks << " iterations=" << world_iterations
              << " initial_residual=" << world_initial_residual
              << " final_residual=" << world_final_residual << " serial_energy=" << serial_energy
              << " parallel_energy=" << world_energy << " parallel_displacement_norm=" << world_norm
              << " self_energy=" << self_energy << " self_norm=" << self_norm
              << " relative_l2_difference=" << difference[0]
              << " relative_max_difference=" << difference[1] << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
