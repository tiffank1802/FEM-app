#pragma once

#include <fem/contracts/mesh_meta.h>

#include <string>

namespace fem {

/// Minimal contract between the mesh/IO layer and the physics layer.
///
/// Implementations own their deal.II objects; this interface stays free of
/// deal.II types so it can be included by tools and tests that do not link
/// against the library.
template <int dim>
class FemModel {
public:
  virtual ~FemModel() = default;

  virtual void load_mesh(const std::string &mesh_path, const MeshMeta &meta) = 0;
  virtual void setup(unsigned int degree) = 0;
  virtual void assemble() = 0;
  virtual void solve() = 0;
  virtual void write(const std::string &output_path) const = 0;
};

} // namespace fem
