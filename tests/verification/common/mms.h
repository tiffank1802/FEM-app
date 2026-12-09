// Shared utilities for the method-of-manufactured-solutions (MMS)
// verification programs: plain-text VTU parsing, L2/H1 error integration
// against an exact field and structured unit-box mesh generation.
//
// The error integration assumes the VTU was written by deal.II DataOut for a
// degree-1 element (FE_Q or FE_SimplexP): one solution value per cell vertex.
// Simplex cells may have any orientation; quadrilateral/hexahedral cells must
// be axis-aligned boxes, which is the case for the structured meshes written
// by write_unit_box().
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mms {

/// A point with up to three coordinates; only the first `dim` entries are
/// meaningful.
using Point = std::array<double, 3>;

// --- text and VTU parsing --------------------------------------------------

inline std::string read_text(const std::filesystem::path &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open '" + path.string() + "'");
  }
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

/// Value of the attribute @p name inside the XML tag @p tag, or an empty
/// string when the attribute is absent.
inline std::string attribute(const std::string &tag, const std::string &name) {
  const std::string needle = name + "=\"";
  const auto position = tag.find(needle);
  if (position == std::string::npos) {
    return {};
  }
  const auto begin = position + needle.size();
  const auto end = tag.find('"', begin);
  if (end == std::string::npos) {
    throw std::runtime_error("malformed attribute '" + name + "' in VTU tag");
  }
  return tag.substr(begin, end - begin);
}

/// The `<DataArray>` tags of @p text between positions @p begin and @p end,
/// as (tag, content) pairs.
inline std::vector<std::pair<std::string, std::string>>
data_arrays(const std::string &text, const std::size_t begin, const std::size_t end) {
  std::vector<std::pair<std::string, std::string>> arrays;
  std::size_t position = begin;
  while (true) {
    position = text.find("<DataArray", position);
    if (position == std::string::npos || position >= end) {
      break;
    }
    const auto tag_end = text.find('>', position);
    const auto content_end = tag_end == std::string::npos
                                 ? std::string::npos
                                 : text.find("</DataArray>", tag_end);
    if (tag_end == std::string::npos || content_end == std::string::npos ||
        content_end > end) {
      throw std::runtime_error("truncated DataArray in VTU");
    }
    arrays.emplace_back(text.substr(position, tag_end - position + 1),
                        text.substr(tag_end + 1, content_end - tag_end - 1));
    position = content_end + 1;
  }
  return arrays;
}

template <typename Number> std::vector<Number> parse_numbers(const std::string &text) {
  std::istringstream stream(text);
  std::vector<Number> values;
  Number value{};
  while (stream >> value) {
    values.push_back(value);
  }
  if (!stream.eof()) {
    throw std::runtime_error("non-numeric value in VTU data array");
  }
  return values;
}

/// The subset of a plain-text VTU file that the MMS programs need.
struct Vtu {
  unsigned int dim = 0;
  std::vector<Point> points;
  /// Point data arrays by name, flattened: components per point in sequence.
  std::map<std::string, std::vector<double>> point_data;
  /// Number of components of each point data array.
  std::map<std::string, unsigned int> components;
  /// Vertex indices of every cell.
  std::vector<std::vector<unsigned long long>> cells;
  /// VTK cell types, parallel to cells.
  std::vector<long long> types;
};

inline Vtu read_vtu(const std::filesystem::path &path, const unsigned int dim) {
  const std::string text = read_text(path);
  Vtu vtu;
  vtu.dim = dim;

  // <Points>: the only DataArray without a Name attribute.
  const auto points_begin = text.find("<Points>");
  const auto points_end = text.find("</Points>");
  if (points_begin == std::string::npos || points_end == std::string::npos) {
    throw std::runtime_error(path.string() + ": VTU has no <Points> section");
  }
  const auto point_arrays = data_arrays(text, points_begin, points_end);
  if (point_arrays.size() != 1) {
    throw std::runtime_error(path.string() + ": expected one <Points> DataArray");
  }
  const std::vector<double> coordinates = parse_numbers<double>(point_arrays.front().second);
  if (coordinates.size() % 3 != 0) {
    throw std::runtime_error(path.string() + ": <Points> is not a multiple of 3");
  }
  for (std::size_t i = 0; i < coordinates.size(); i += 3) {
    vtu.points.push_back({{coordinates[i], coordinates[i + 1], coordinates[i + 2]}});
  }

  // <PointData>: the solution fields.
  const auto data_begin = text.find("<PointData");
  const auto data_end = text.find("</PointData>");
  if (data_begin != std::string::npos && data_end != std::string::npos) {
    for (const auto &[tag, content] : data_arrays(text, data_begin, data_end)) {
      const std::string name = attribute(tag, "Name");
      if (name.empty()) {
        throw std::runtime_error(path.string() + ": point data array without a Name");
      }
      const std::string component_text = attribute(tag, "NumberOfComponents");
      const unsigned int n_components =
          component_text.empty() ? 1 : static_cast<unsigned int>(std::stoul(component_text));
      vtu.point_data[name] = parse_numbers<double>(content);
      vtu.components[name] = n_components;
    }
  }

  // <Cells>: connectivity, offsets and types.
  const auto cells_begin = text.find("<Cells>");
  const auto cells_end = text.find("</Cells>");
  if (cells_begin == std::string::npos || cells_end == std::string::npos) {
    throw std::runtime_error(path.string() + ": VTU has no <Cells> section");
  }
  std::vector<long long> connectivity;
  std::vector<long long> offsets;
  for (const auto &[tag, content] : data_arrays(text, cells_begin, cells_end)) {
    const std::string name = attribute(tag, "Name");
    if (name == "connectivity") {
      connectivity = parse_numbers<long long>(content);
    } else if (name == "offsets") {
      offsets = parse_numbers<long long>(content);
    } else if (name == "types") {
      vtu.types = parse_numbers<long long>(content);
    }
  }
  if (offsets.empty() || offsets.size() != vtu.types.size()) {
    throw std::runtime_error(path.string() + ": inconsistent cell offsets/types");
  }
  std::size_t begin = 0;
  for (const long long offset : offsets) {
    const auto end = static_cast<std::size_t>(offset);
    if (end < begin || end > connectivity.size()) {
      throw std::runtime_error(path.string() + ": inconsistent cell offsets");
    }
    vtu.cells.emplace_back(connectivity.begin() + static_cast<std::ptrdiff_t>(begin),
                           connectivity.begin() + static_cast<std::ptrdiff_t>(end));
    begin = end;
  }
  if (begin != connectivity.size()) {
    throw std::runtime_error(path.string() + ": connectivity size does not match offsets");
  }

  for (const auto &[name, values] : vtu.point_data) {
    if (values.size() != vtu.points.size() * vtu.components[name]) {
      throw std::runtime_error(path.string() + ": point data '" + name +
                               "' does not have one value per component and point");
    }
  }
  return vtu;
}

// --- exact fields and error norms -----------------------------------------

/// Exact solution of a manufactured problem: per component value and
/// derivative at a point.
struct ExactField {
  unsigned int n_components = 1;
  std::function<double(unsigned int component, const Point &point)> value;
  std::function<double(unsigned int component, unsigned int direction,
                       const Point &point)>
      derivative;
};

struct ErrorNorms {
  /// ||u_h - u_exact||_L2.
  double l2 = 0.0;
  /// sqrt(L2^2 + ||grad(u_h - u_exact)||_L2^2).
  double h1 = 0.0;
};

/// 4-point Gauss-Legendre rule on [0, 1].
struct GaussPoint {
  double point;
  double weight;
};

constexpr std::array<GaussPoint, 4> gauss4 = {{
    {0.06943184420297371, 0.1739274225687269},
    {0.33000947820757187, 0.3260725774312731},
    {0.6699905217924281, 0.3260725774312731},
    {0.9305681557970262, 0.1739274225687269},
}};

/// Tensor Gauss rule on [0, 1]^dim.
template <int dim>
std::vector<std::pair<std::array<double, dim>, double>> tensor_gauss() {
  std::vector<std::pair<std::array<double, dim>, double>> points;
  for (const auto &gx : gauss4) {
    if constexpr (dim == 2) {
      for (const auto &gy : gauss4) {
        points.push_back({{{gx.point, gy.point}}, gx.weight * gy.weight});
      }
    } else if constexpr (dim == 3) {
      for (const auto &gy : gauss4) {
        for (const auto &gz : gauss4) {
          points.push_back({{{gx.point, gy.point, gz.point}},
                            gx.weight * gy.weight * gz.weight});
        }
      }
    }
  }
  return points;
}

/// Barycentric quadrature on the reference simplex, as (barycentric
/// coordinates, reference weight) pairs. The collapsed Gauss rule integrates
/// polynomials exactly enough for the error norms.
template <int dim>
std::vector<std::pair<std::array<double, dim + 1>, double>> simplex_gauss() {
  std::vector<std::pair<std::array<double, dim + 1>, double>> points;
  for (const auto &gx : gauss4) {
    for (const auto &gy : gauss4) {
      if constexpr (dim == 2) {
        const double xi = gx.point;
        const double eta = gy.point;
        points.push_back({{{ (1 - xi) * (1 - eta), xi, eta * (1 - xi)}},
                          gx.weight * gy.weight * (1 - xi)});
      } else {
        for (const auto &gz : gauss4) {
          const double xi = gx.point;
          const double eta = gy.point;
          const double zeta = gz.point;
          points.push_back({{{ (1 - xi) * (1 - eta) * (1 - zeta), xi, eta * (1 - xi),
                              (1 - xi) * (1 - eta) * zeta}},
                            gx.weight * gy.weight * gz.weight * (1 - xi) * (1 - xi) *
                                (1 - eta)});
        }
      }
    }
  }
  return points;
}

template <int dim> double determinant(const std::array<std::array<double, dim>, dim> &m) {
  if constexpr (dim == 1) {
    return m[0][0];
  } else if constexpr (dim == 2) {
    return m[0][0] * m[1][1] - m[0][1] * m[1][0];
  } else {
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
           m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
           m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
  }
}

/// Solves the small dense system @p matrix x = @p rhs by Gaussian
/// elimination with partial pivoting.
template <int dim>
std::array<double, dim> solve_dense(std::array<std::array<double, dim>, dim> matrix,
                                   std::array<double, dim> rhs) {
  double scale = 0.0;
  for (unsigned int i = 0; i < dim; ++i) {
    for (unsigned int j = 0; j < dim; ++j) {
      scale = std::max(scale, std::abs(matrix[i][j]));
    }
  }
  for (unsigned int column = 0; column < dim; ++column) {
    unsigned int pivot = column;
    for (unsigned int row = column + 1; row < dim; ++row) {
      if (std::abs(matrix[row][column]) > std::abs(matrix[pivot][column])) {
        pivot = row;
      }
    }
    if (std::abs(matrix[pivot][column]) <= 1e-14 * std::max(scale, 1.0)) {
      throw std::runtime_error("singular cell geometry in MMS error integration");
    }
    std::swap(matrix[pivot], matrix[column]);
    std::swap(rhs[pivot], rhs[column]);
    for (unsigned int row = column + 1; row < dim; ++row) {
      const double factor = matrix[row][column] / matrix[column][column];
      for (unsigned int k = column; k < dim; ++k) {
        matrix[row][k] -= factor * matrix[column][k];
      }
      rhs[row] -= factor * rhs[column];
    }
  }
  std::array<double, dim> solution{};
  for (int row = static_cast<int>(dim) - 1; row >= 0; --row) {
    double value = rhs[static_cast<unsigned int>(row)];
    for (unsigned int k = static_cast<unsigned int>(row) + 1; k < dim; ++k) {
      value -= matrix[static_cast<unsigned int>(row)][k] * solution[k];
    }
    solution[static_cast<unsigned int>(row)] =
        value / matrix[static_cast<unsigned int>(row)][static_cast<unsigned int>(row)];
  }
  return solution;
}

/// Integrates the L2 and H1 errors of the degree-1 field @p field (a point
/// data array with `exact.n_components` components) against @p exact.
///
/// Simplex cells are integrated with the affine interpolant of their vertex
/// values; quadrilateral/hexahedral cells are treated as multilinear
/// interpolants on axis-aligned boxes.
template <int dim>
ErrorNorms compute_errors(const Vtu &vtu, const std::string &field,
                          const ExactField &exact) {
  const auto data = vtu.point_data.find(field);
  if (data == vtu.point_data.end()) {
    throw std::runtime_error("VTU has no point data named '" + field + "'");
  }
  // DataOut pads vector fields to three components in 2d (the third one is
  // zero), so the VTU may have more components than the exact field; only the
  // first exact.n_components are compared. The VTU count is the stride.
  const unsigned int vtu_components = vtu.components.at(field);
  const unsigned int n_components = exact.n_components;
  if (vtu_components < n_components) {
    throw std::runtime_error("field '" + field + "' has " + std::to_string(vtu_components) +
                             " components, the exact field has " +
                             std::to_string(n_components));
  }

  double l2_squared = 0.0;
  double gradient_squared = 0.0;

  // The collapsed Gauss rule must integrate the reference simplex volume
  // exactly (1/2 for a triangle, 1/6 for a tetrahedron).
  {
    double reference_volume = 0.0;
    for (const auto &[barycentric, weight] : simplex_gauss<dim>()) {
      reference_volume += weight;
    }
    const double expected = dim == 2 ? 0.5 : 1.0 / 6.0;
    if (std::abs(reference_volume - expected) > 1e-12) {
      throw std::runtime_error("simplex quadrature does not integrate the reference volume");
    }
  }

  const auto accumulate = [&](const std::array<double, dim> &x, const double jxw,
                              const std::vector<double> &uh,
                              const std::vector<std::array<double, dim>> &grad_uh) {
    Point point{};
    for (unsigned int d = 0; d < dim; ++d) {
      point[d] = x[d];
    }
    for (unsigned int c = 0; c < n_components; ++c) {
      const double difference = uh[c] - exact.value(c, point);
      l2_squared += difference * difference * jxw;
      for (unsigned int d = 0; d < dim; ++d) {
        const double gradient_difference = grad_uh[c][d] - exact.derivative(c, d, point);
        gradient_squared += gradient_difference * gradient_difference * jxw;
      }
    }
  };

  for (std::size_t cell = 0; cell < vtu.cells.size(); ++cell) {
    const std::vector<unsigned long long> &vertices = vtu.cells[cell];
    if (vertices.size() < dim + 1) {
      throw std::runtime_error("VTU cell with too few vertices");
    }

    std::vector<std::array<double, dim>> coordinates;
    std::vector<std::vector<double>> values;
    for (const unsigned long long index : vertices) {
      std::array<double, dim> x{};
      for (unsigned int d = 0; d < dim; ++d) {
        x[d] = vtu.points[index][d];
      }
      coordinates.push_back(x);
      std::vector<double> vertex_values(n_components);
      for (unsigned int c = 0; c < n_components; ++c) {
        vertex_values[c] = data->second[index * vtu_components + c];
      }
      values.push_back(vertex_values);
    }

    const long long type = vtu.types[cell];
    const bool simplex = (dim == 2 && type == 5) || (dim == 3 && type == 10);
    const bool hypercube = (dim == 2 && type == 9) || (dim == 3 && type == 12);
    if (!simplex && !hypercube) {
      throw std::runtime_error("unsupported VTU cell type " + std::to_string(type) +
                               " in " + std::to_string(dim) + "d");
    }

    if (simplex) {
      if (vertices.size() != dim + 1) {
        throw std::runtime_error("simplex cell with " + std::to_string(vertices.size()) +
                                 " vertices");
      }
      std::array<std::array<double, dim>, dim> matrix{};
      for (unsigned int k = 0; k < dim; ++k) {
        for (unsigned int d = 0; d < dim; ++d) {
          matrix[k][d] = coordinates[k + 1][d] - coordinates[0][d];
        }
      }
      const double volume_scale = std::abs(determinant<dim>(matrix));
      if (volume_scale <= 0.0) {
        throw std::runtime_error("degenerate simplex cell in MMS error integration");
      }
      std::vector<std::array<double, dim>> gradients(n_components);
      for (unsigned int c = 0; c < n_components; ++c) {
        std::array<double, dim> rhs{};
        for (unsigned int k = 0; k < dim; ++k) {
          rhs[k] = values[k + 1][c] - values[0][c];
        }
        gradients[c] = solve_dense<dim>(matrix, rhs);
      }

      for (const auto &[barycentric, weight] : simplex_gauss<dim>()) {
        std::array<double, dim> x{};
        std::vector<double> uh(n_components, 0.0);
        for (unsigned int k = 0; k <= dim; ++k) {
          for (unsigned int d = 0; d < dim; ++d) {
            x[d] += barycentric[k] * coordinates[k][d];
          }
          for (unsigned int c = 0; c < n_components; ++c) {
            uh[c] += barycentric[k] * values[k][c];
          }
        }
        accumulate(x, volume_scale * weight, uh, gradients);
      }
    } else {
      std::array<double, dim> minimum = coordinates.front();
      std::array<double, dim> maximum = coordinates.front();
      for (const auto &x : coordinates) {
        for (unsigned int d = 0; d < dim; ++d) {
          minimum[d] = std::min(minimum[d], x[d]);
          maximum[d] = std::max(maximum[d], x[d]);
        }
      }
      std::array<double, dim> extent{};
      for (unsigned int d = 0; d < dim; ++d) {
        extent[d] = maximum[d] - minimum[d];
        if (extent[d] <= 0.0) {
          throw std::runtime_error("flat hypercube cell in MMS error integration");
        }
      }

      for (const auto &[reference, weight] : tensor_gauss<dim>()) {
        std::array<double, dim> x{};
        double jxw = weight;
        for (unsigned int d = 0; d < dim; ++d) {
          x[d] = minimum[d] + reference[d] * extent[d];
          jxw *= extent[d];
        }
        std::vector<double> uh(n_components, 0.0);
        std::vector<std::array<double, dim>> grad_uh(n_components);

        for (std::size_t vertex = 0; vertex < coordinates.size(); ++vertex) {
          std::array<bool, dim> high{};
          for (unsigned int d = 0; d < dim; ++d) {
            high[d] = (coordinates[vertex][d] - minimum[d]) > 0.5 * extent[d];
          }
          double shape = 1.0;
          std::array<double, dim> shape_gradient{};
          for (unsigned int d = 0; d < dim; ++d) {
            shape *= high[d] ? reference[d] : (1.0 - reference[d]);
          }
          for (unsigned int d = 0; d < dim; ++d) {
            double derivative = (high[d] ? 1.0 : -1.0) / extent[d];
            for (unsigned int e = 0; e < dim; ++e) {
              if (e != d) {
                derivative *= high[e] ? reference[e] : (1.0 - reference[e]);
              }
            }
            shape_gradient[d] = derivative;
          }
          for (unsigned int c = 0; c < n_components; ++c) {
            uh[c] += shape * values[vertex][c];
            for (unsigned int d = 0; d < dim; ++d) {
              grad_uh[c][d] += values[vertex][c] * shape_gradient[d];
            }
          }
        }
        accumulate(x, jxw, uh, grad_uh);
      }
    }
  }

  ErrorNorms norms;
  norms.l2 = std::sqrt(l2_squared);
  norms.h1 = std::sqrt(l2_squared + gradient_squared);
  return norms;
}

// --- structured unit-box meshes ------------------------------------------

/// Boundary names reported by MeshReader for write_unit_box(), indexed by
/// boundary id - 1. The Gmsh physical names written into the mesh are not
/// surfaced by MeshReader, which names boundaries `boundary_<id>`.
template <int dim> std::vector<std::string> unit_box_boundary_names() {
  std::vector<std::string> names;
  const unsigned int n_boundaries = dim == 2 ? 4 : 6;
  for (unsigned int id = 1; id <= n_boundaries; ++id) {
    names.push_back("boundary_" + std::to_string(id));
  }
  return names;
}

/// Writes a structured unit box [0, 1]^dim in Gmsh MSH 2.2 ASCII format.
///
/// With @p simplex every grid cell is split into two triangles (dim 2) or
/// into six tetrahedra (dim 3, Kuhn subdivision). Boundary ids match
/// unit_box_boundary_names(); the domain material id is 1.
template <int dim>
void write_unit_box(const std::filesystem::path &path, const unsigned int n,
                    const bool simplex) {
  static_assert(dim == 2 || dim == 3, "unit boxes are 2d or 3d");
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out << std::setprecision(17);
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";

  if constexpr (dim == 2) {
    out << "$PhysicalNames\n5\n"
        << "1 1 \"bottom\"\n"
        << "1 2 \"right\"\n"
        << "1 3 \"top\"\n"
        << "1 4 \"left\"\n"
        << "2 1 \"domain\"\n"
        << "$EndPhysicalNames\n";

    const auto node = [n](const unsigned int i, const unsigned int j) {
      return j * (n + 1) + i + 1;
    };
    out << "$Nodes\n" << (n + 1) * (n + 1) << '\n';
    for (unsigned int j = 0; j <= n; ++j) {
      for (unsigned int i = 0; i <= n; ++i) {
        out << node(i, j) << ' ' << static_cast<double>(i) / n << ' '
            << static_cast<double>(j) / n << " 0\n";
      }
    }
    out << "$EndNodes\n";

    const unsigned int cells_per_cell = simplex ? 2U : 1U;
    out << "$Elements\n" << n * n * cells_per_cell + 4 * n << '\n';
    unsigned int element = 1;
    const auto line = [&](const unsigned int a, const unsigned int b,
                         const unsigned int physical) {
      out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
    };
    for (unsigned int i = 0; i < n; ++i) {
      line(node(i, 0), node(i + 1, 0), 1);     // bottom
      line(node(n, i), node(n, i + 1), 2);     // right
      line(node(i + 1, n), node(i, n), 3);     // top
      line(node(0, i + 1), node(0, i), 4);     // left
    }
    for (unsigned int j = 0; j < n; ++j) {
      for (unsigned int i = 0; i < n; ++i) {
        const unsigned int a = node(i, j);
        const unsigned int b = node(i + 1, j);
        const unsigned int c = node(i + 1, j + 1);
        const unsigned int d = node(i, j + 1);
        if (simplex) {
          out << element++ << " 2 2 1 0 " << a << ' ' << b << ' ' << c << '\n';
          out << element++ << " 2 2 1 0 " << a << ' ' << c << ' ' << d << '\n';
        } else {
          out << element++ << " 3 2 1 0 " << a << ' ' << b << ' ' << c << ' ' << d
              << '\n';
        }
      }
    }
  } else {
    out << "$PhysicalNames\n7\n"
        << "2 1 \"x0\"\n"
        << "2 2 \"x1\"\n"
        << "2 3 \"y0\"\n"
        << "2 4 \"y1\"\n"
        << "2 5 \"z0\"\n"
        << "2 6 \"z1\"\n"
        << "3 1 \"domain\"\n"
        << "$EndPhysicalNames\n";

    const auto node = [n](const unsigned int i, const unsigned int j,
                          const unsigned int k) {
      return (k * (n + 1) + j) * (n + 1) + i + 1;
    };
    out << "$Nodes\n" << (n + 1) * (n + 1) * (n + 1) << '\n';
    for (unsigned int k = 0; k <= n; ++k) {
      for (unsigned int j = 0; j <= n; ++j) {
        for (unsigned int i = 0; i <= n; ++i) {
          out << node(i, j, k) << ' ' << static_cast<double>(i) / n << ' '
              << static_cast<double>(j) / n << ' ' << static_cast<double>(k) / n
              << '\n';
        }
      }
    }
    out << "$EndNodes\n";

    const unsigned int face_cells = 6 * n * n * (simplex ? 2U : 1U);
    const unsigned int volume_cells = n * n * n * (simplex ? 6U : 1U);
    out << "$Elements\n" << face_cells + volume_cells << '\n';
    unsigned int element = 1;

    // Boundary quadrilaterals, counterclockwise seen from outside.
    const auto face = [&](const unsigned int a, const unsigned int b,
                          const unsigned int c, const unsigned int d,
                          const unsigned int physical) {
      if (simplex) {
        out << element++ << " 2 2 " << physical << " 0 " << a << ' ' << b << ' '
            << c << '\n';
        out << element++ << " 2 2 " << physical << " 0 " << a << ' ' << c << ' '
            << d << '\n';
      } else {
        out << element++ << " 3 2 " << physical << " 0 " << a << ' ' << b << ' '
            << c << ' ' << d << '\n';
      }
    };
    for (unsigned int j = 0; j < n; ++j) {
      for (unsigned int k = 0; k < n; ++k) {
        face(node(0, j, k), node(0, j, k + 1), node(0, j + 1, k + 1),
             node(0, j + 1, k), 1);
        face(node(n, j, k), node(n, j + 1, k), node(n, j + 1, k + 1),
             node(n, j, k + 1), 2);
      }
    }
    for (unsigned int i = 0; i < n; ++i) {
      for (unsigned int k = 0; k < n; ++k) {
        face(node(i, 0, k), node(i, 0, k + 1), node(i + 1, 0, k + 1),
             node(i + 1, 0, k), 3);
        face(node(i, n, k), node(i + 1, n, k), node(i + 1, n, k + 1),
             node(i, n, k + 1), 4);
      }
      for (unsigned int j = 0; j < n; ++j) {
        face(node(i, j, 0), node(i, j + 1, 0), node(i + 1, j + 1, 0),
             node(i + 1, j, 0), 5);
        face(node(i, j, n), node(i + 1, j, n), node(i + 1, j + 1, n),
             node(i, j + 1, n), 6);
      }
    }

    for (unsigned int k = 0; k < n; ++k) {
      for (unsigned int j = 0; j < n; ++j) {
        for (unsigned int i = 0; i < n; ++i) {
          const auto corner = [&](const unsigned int bx, const unsigned int by,
                                  const unsigned int bz) {
            return node(i + bx, j + by, k + bz);
          };
          if (simplex) {
            // Kuhn subdivision: one tetrahedron per ordered pair of axes,
            // 000 -> e_a -> e_a + e_b -> 111.
            for (unsigned int a = 0; a < 3; ++a) {
              for (unsigned int b = 0; b < 3; ++b) {
                if (b == a) {
                  continue;
                }
                unsigned int e_a[3] = {0, 0, 0};
                unsigned int e_ab[3] = {0, 0, 0};
                e_a[a] = 1;
                e_ab[a] = 1;
                e_ab[b] = 1;
                out << element++ << " 4 2 1 0 " << corner(0, 0, 0) << ' '
                    << corner(e_a[0], e_a[1], e_a[2]) << ' '
                    << corner(e_ab[0], e_ab[1], e_ab[2]) << ' ' << corner(1, 1, 1)
                    << '\n';
              }
            }
          } else {
            out << element++ << " 5 2 1 0 " << corner(0, 0, 0) << ' '
                << corner(1, 0, 0) << ' ' << corner(1, 1, 0) << ' '
                << corner(0, 1, 0) << ' ' << corner(0, 0, 1) << ' '
                << corner(1, 0, 1) << ' ' << corner(1, 1, 1) << ' '
                << corner(0, 1, 1) << '\n';
          }
        }
      }
    }
  }
  out << "$EndElements\n";
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }
}

} // namespace mms
