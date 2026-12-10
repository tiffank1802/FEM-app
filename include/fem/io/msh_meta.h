#pragma once

#include <fem/contracts/mesh_meta.h>

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace fem {

namespace detail {

/// Dimension of a Gmsh MSH2 element type, or 0 for an unknown type.
inline unsigned int msh_element_dim(unsigned int type) {
  switch (type) {
  case 1:
  case 8:
  case 26:
  case 27:
  case 28:
    return 1;
  case 2:
  case 3:
  case 9:
  case 10:
  case 16:
    return 2;
  case 4:
  case 5:
  case 6:
  case 7:
    return 3;
  case 15:
    return 0;
  default:
    return 0;
  }
}

} // namespace detail

/// Reads the physical groups of a Gmsh MSH 2.x file without deal.II.
///
/// The highest-dimensional element type in the file defines the mesh
/// dimension. Physical groups on those elements become material ids; groups
/// on lower-dimensional elements become boundary ids. Names come from the
/// `$PhysicalNames` section when present.
///
/// When @p element_count is not null it receives the number of elements listed
/// in the `$Elements` section (boundary elements included).
inline MeshMeta read_msh_meta(const std::string &mesh_path, const std::string &unit = "mm",
                              std::size_t *element_count = nullptr) {
  std::ifstream input(mesh_path);
  if (!input) {
    throw std::runtime_error("cannot open mesh file: " + mesh_path);
  }

  MeshMeta meta;
  meta.source = mesh_path;
  meta.unit = unit;

  std::map<std::pair<unsigned int, unsigned int>, std::string> physical_names;
  std::map<unsigned int, std::set<unsigned int>> tags_by_dim;
  unsigned int mesh_dim = 0;
  std::size_t elements = 0;

  std::string line;
  while (std::getline(input, line)) {
    if (line == "$PhysicalNames") {
      unsigned int count = 0;
      input >> count;
      std::getline(input, line);
      for (unsigned int i = 0; i < count; ++i) {
        std::getline(input, line);
        std::istringstream stream(line);
        unsigned int dim = 0;
        unsigned int tag = 0;
        std::string name;
        stream >> dim >> tag >> std::quoted(name);
        physical_names[{dim, tag}] = name;
      }
    } else if (line == "$Elements") {
      unsigned int count = 0;
      input >> count;
      std::getline(input, line);
      for (unsigned int i = 0; i < count; ++i) {
        std::getline(input, line);
        ++elements;
        std::istringstream stream(line);
        unsigned int id = 0;
        unsigned int type = 0;
        unsigned int ntags = 0;
        stream >> id >> type >> ntags;
        if (ntags == 0) {
          continue;
        }
        unsigned int physical_tag = 0;
        stream >> physical_tag;
        const unsigned int dim = detail::msh_element_dim(type);
        mesh_dim = std::max(mesh_dim, dim);
        tags_by_dim[dim].insert(physical_tag);
      }
    }
  }

  const auto name_for = [&](unsigned int dim, unsigned int tag, const char *prefix) {
    const auto it = physical_names.find({dim, tag});
    if (it != physical_names.end() && !it->second.empty()) {
      return it->second;
    }
    return std::string(prefix) + "_" + std::to_string(tag);
  };

  for (const auto &[dim, tags] : tags_by_dim) {
    for (const auto tag : tags) {
      if (dim == mesh_dim) {
        meta.material_names[tag] = name_for(dim, tag, "material");
      } else {
        meta.boundary_names[tag] = name_for(dim, tag, "boundary");
      }
    }
  }

  if (element_count != nullptr) {
    *element_count = elements;
  }

  return meta;
}

} // namespace fem
