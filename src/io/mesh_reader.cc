#include <fem/io/mesh_reader.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/grid/grid_in.h>

#include <fstream>
#include <set>
#include <string>

namespace fem {

template <int dim>
MeshReader<dim>::MeshReader(dealii::Triangulation<dim> &tria) : tria_(tria) {}

template <int dim>
MeshMeta MeshReader<dim>::read(const std::string &mesh_path) {
  std::ifstream input(mesh_path);
  AssertThrow(input, dealii::ExcFileNotOpen(mesh_path));

  dealii::GridIn<dim> grid_in;
  grid_in.attach_triangulation(tria_);
  grid_in.read_msh(input);

  MeshMeta meta;
  meta.source = mesh_path;

  std::set<dealii::types::boundary_id> boundary_ids;
  std::set<dealii::types::material_id> material_ids;

  for (const auto &cell : tria_.active_cell_iterators()) {
    material_ids.insert(cell->material_id());
    for (unsigned int face = 0; face < cell->n_faces(); ++face) {
      if (cell->face(face)->at_boundary()) {
        boundary_ids.insert(cell->face(face)->boundary_id());
      }
    }
  }

  for (const auto id : boundary_ids) {
    const auto numeric_id = static_cast<unsigned int>(id);
    meta.boundary_names[numeric_id] = "boundary_" + std::to_string(numeric_id);
  }
  for (const auto id : material_ids) {
    const auto numeric_id = static_cast<unsigned int>(id);
    meta.material_names[numeric_id] = "material_" + std::to_string(numeric_id);
  }

  return meta;
}

template class MeshReader<2>;
template class MeshReader<3>;

} // namespace fem
