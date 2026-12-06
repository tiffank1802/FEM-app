#pragma once

#include <deal.II/base/types.h>
#include <deal.II/grid/tria.h>

#include <fem/contracts/mesh_meta.h>

#include <string>

namespace fem {

/// Reads a Gmsh MSH 2.x file into a deal.II triangulation and reports the
/// boundary and material identifiers found in the mesh.
///
/// The reader intentionally supports the stream-based Gmsh format only
/// (MSH 1.0/2.0, ASCII), which is what `GridIn::read_msh(std::istream&)`
/// accepts. MSH 4.x requires the Gmsh API overload.
template <int dim>
class MeshReader {
public:
  explicit MeshReader(dealii::Triangulation<dim> &tria);

  MeshMeta read(const std::string &mesh_path);

private:
  dealii::Triangulation<dim> &tria_;
};

} // namespace fem
