#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/tria.h>

#include <fem/io/mesh_reader.h>

#include <fstream>
#include <iostream>
#include <string>

namespace {

template <int dim>
int run(const std::string &mesh_path, const std::string &output_path) {
  dealii::Triangulation<dim> tria;
  fem::MeshReader<dim> reader(tria);
  const auto meta = reader.read(mesh_path);

  std::cout << "dim=" << dim << " cells=" << tria.n_active_cells()
            << " boundaries=" << meta.boundary_names.size()
            << " materials=" << meta.material_names.size() << '\n';

  dealii::GridOut grid_out;
  std::ofstream output(output_path);
  grid_out.write_vtu(tria, output);
  return 0;
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 4) {
    std::cerr << "usage: fem_app <2|3> <mesh.msh> <out.vtu>\n";
    return 2;
  }

  const int dim = std::stoi(argv[1]);
  if (dim == 2) {
    return run<2>(argv[2], argv[3]);
  }
  if (dim == 3) {
    return run<3>(argv[2], argv[3]);
  }

  std::cerr << "dim must be 2 or 3\n";
  return 2;
}
