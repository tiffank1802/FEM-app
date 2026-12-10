#include <fem/solvers/vof.h>

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/types.h>
#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/tria.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem {
namespace {

/// Violation of [0,1] below which a clamped value is considered round-off.
constexpr double bound_tolerance = 1e-12;

} // namespace

template <int dim> VofAdvection<dim>::VofAdvection(Options options) : options_(std::move(options)) {
  validate_options();
}

template <int dim> void VofAdvection<dim>::validate_options() const {
  if (!(options_.cfl > 0.0) || options_.cfl > 1.0) {
    throw std::invalid_argument("VofAdvection: cfl must be in (0,1], got " +
                                std::to_string(options_.cfl));
  }
  if (!(options_.compression >= 0.0)) {
    throw std::invalid_argument("VofAdvection: compression must be non-negative");
  }
  if (!(options_.max_time_step >= 0.0)) {
    throw std::invalid_argument("VofAdvection: max_time_step must be non-negative");
  }
}

template <int dim>
void VofAdvection<dim>::initialize(const dealii::DoFHandler<dim> &dof_handler,
                                   const dealii::Vector<double> &alpha) {
  static_assert(dim >= 2, "VofAdvection supports dim >= 2");
  const dealii::FiniteElement<dim> &fe = dof_handler.get_fe();
  const auto *dgq = dynamic_cast<const dealii::FE_DGQ<dim> *>(&fe);
  if (dgq == nullptr || fe.degree != 0 || fe.n_dofs_per_cell() != 1) {
    throw std::invalid_argument(
        "VofAdvection needs an FE_DGQ<dim>(0) field (one value per cell), got '" + fe.get_name() +
        "'");
  }
  if (alpha.size() != dof_handler.n_dofs()) {
    throw std::invalid_argument("VofAdvection: alpha has " + std::to_string(alpha.size()) +
                                " values but the field has " +
                                std::to_string(dof_handler.n_dofs()) + " dofs");
  }
  const auto &triangulation = dof_handler.get_triangulation();
  if (triangulation.has_hanging_nodes()) {
    throw std::invalid_argument(
        "VofAdvection: the mesh has hanging nodes; only conforming meshes are supported "
        "(a coarse face would otherwise share its flux with several fine neighbours)");
  }

  dof_handler_ = &dof_handler;
  cell_dof_.assign(triangulation.n_active_cells(), 0);
  dof_volume_.assign(dof_handler.n_dofs(), 0.0);
  std::vector<dealii::types::global_dof_index> local_dof_indices(1);
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    cell->get_dof_indices(local_dof_indices);
    cell_dof_[cell->active_cell_index()] = local_dof_indices[0];
    dof_volume_[local_dof_indices[0]] = cell->measure();
  }

  alpha_ = alpha;
  initial_volume_ = 0.0;
  for (std::size_t dof = 0; dof < dof_volume_.size(); ++dof) {
    initial_volume_ += alpha_[dof] * dof_volume_[dof];
  }
  time_ = 0.0;
  steps_ = 0;
  clipped_ = 0;
  faces_.clear();
}

template <int dim>
void VofAdvection<dim>::compute_face_fluxes(const double time, const VelocityField &velocity) {
  faces_.clear();
  const dealii::DoFHandler<dim> &dof_handler = *dof_handler_;
  const auto &triangulation = dof_handler.get_triangulation();
  const dealii::QGauss<dim - 1> face_quadrature(2);
  dealii::FEFaceValues<dim> fe_face_values(
      dof_handler.get_fe(), face_quadrature,
      dealii::update_quadrature_points | dealii::update_normal_vectors | dealii::update_JxW_values);
  faces_.reserve(triangulation.n_active_cells() * dealii::GeometryInfo<dim>::faces_per_cell);

  for (const auto &cell : dof_handler.active_cell_iterators()) {
    const unsigned int cell_index = cell->active_cell_index();
    for (const unsigned int face_index : cell->face_indices()) {
      // Every interior face is visited once, from the cell with the lower
      // index; its outward normal then points to the other cell.
      if (!cell->at_boundary(face_index) &&
          cell->neighbor(face_index)->active_cell_index() < cell_index) {
        continue;
      }
      fe_face_values.reinit(cell, face_index);
      double flux = 0.0;
      for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
        flux +=
            (velocity(fe_face_values.quadrature_point(q), time) * fe_face_values.normal_vector(q)) *
            fe_face_values.JxW(q);
      }
      Face face;
      face.left = cell_dof_[cell_index];
      face.flux = flux;
      if (!cell->at_boundary(face_index)) {
        face.right = cell_dof_[cell->neighbor(face_index)->active_cell_index()];
      }
      faces_.push_back(face);
    }
  }
}

template <int dim> double VofAdvection<dim>::time_step_limit() const {
  std::vector<double> outflow(alpha_.size(), 0.0);
  for (const Face &face : faces_) {
    const double magnitude = std::abs(face.flux);
    outflow[face.left] += magnitude;
    if (face.right != dealii::numbers::invalid_dof_index) {
      outflow[face.right] += magnitude;
    }
  }
  double limit = std::numeric_limits<double>::infinity();
  for (std::size_t dof = 0; dof < outflow.size(); ++dof) {
    if (outflow[dof] > 0.0) {
      limit = std::min(limit, options_.cfl * dof_volume_[dof] / outflow[dof]);
    }
  }
  return limit;
}

template <int dim> void VofAdvection<dim>::euler_update(const double time_step) {
  const std::size_t n_dofs = alpha_.size();
  std::vector<double> increment(n_dofs, 0.0);
  std::vector<double> lower_bound(alpha_.begin(), alpha_.end());
  std::vector<double> upper_bound(alpha_.begin(), alpha_.end());

  // --- Low-order (upwind) update and local bounds of the FCT limiter ------
  for (const Face &face : faces_) {
    const double phi = face.flux;
    const double left = alpha_[face.left];
    if (face.right == dealii::numbers::invalid_dof_index) {
      // Boundary face: outflow leaves with the upwind value, inflow carries
      // the empty phase (alpha = 0).
      if (phi > 0.0) {
        increment[face.left] -= time_step * phi * left / dof_volume_[face.left];
      } else if (phi < 0.0) {
        lower_bound[face.left] = std::min(lower_bound[face.left], 0.0);
      }
      continue;
    }
    const double right = alpha_[face.right];
    const double transported = phi >= 0.0 ? phi * left : phi * right;
    increment[face.left] -= time_step * transported / dof_volume_[face.left];
    increment[face.right] += time_step * transported / dof_volume_[face.right];
    lower_bound[face.left] = std::min(lower_bound[face.left], right);
    upper_bound[face.left] = std::max(upper_bound[face.left], right);
    lower_bound[face.right] = std::min(lower_bound[face.right], left);
    upper_bound[face.right] = std::max(upper_bound[face.right], left);
  }

  std::vector<double> low(n_dofs);
  for (std::size_t dof = 0; dof < n_dofs; ++dof) {
    low[dof] = alpha_[dof] + increment[dof];
  }

  // --- Anti-diffusive fluxes and the mass they would move -----------------
  std::vector<double> receivable(n_dofs, 0.0);
  std::vector<double> donatable(n_dofs, 0.0);
  for (Face &face : faces_) {
    face.antidiffusive = 0.0;
    if (face.right == dealii::numbers::invalid_dof_index || face.flux == 0.0) {
      continue;
    }
    const dealii::types::global_dof_index donor = face.flux > 0.0 ? face.left : face.right;
    const dealii::types::global_dof_index acceptor = face.flux > 0.0 ? face.right : face.left;
    // Signed like flux (positive is left -> right): the anti-diffusive flux
    // pushes mass from the donor toward the acceptor.
    const double flux = options_.compression * 0.5 * face.flux * (alpha_[acceptor] - alpha_[donor]);
    face.antidiffusive = flux;
    if (flux > 0.0) {
      receivable[face.right] += time_step * flux;
      donatable[face.left] += time_step * flux;
    } else if (flux < 0.0) {
      receivable[face.left] -= time_step * flux;
      donatable[face.right] -= time_step * flux;
    }
  }

  // --- Zalesak limiter: scale each face so no cell leaves its bounds ------
  std::vector<double> accept_ratio(n_dofs, 1.0);
  std::vector<double> donate_ratio(n_dofs, 1.0);
  for (std::size_t dof = 0; dof < n_dofs; ++dof) {
    if (receivable[dof] > 0.0) {
      const double headroom = (upper_bound[dof] - low[dof]) * dof_volume_[dof];
      accept_ratio[dof] = std::clamp(headroom / receivable[dof], 0.0, 1.0);
    }
    if (donatable[dof] > 0.0) {
      const double headroom = (low[dof] - lower_bound[dof]) * dof_volume_[dof];
      donate_ratio[dof] = std::clamp(headroom / donatable[dof], 0.0, 1.0);
    }
  }

  // --- Apply the limited correction to the low-order solution ------------
  for (std::size_t dof = 0; dof < n_dofs; ++dof) {
    alpha_[dof] = low[dof];
  }
  for (const Face &face : faces_) {
    if (face.antidiffusive == 0.0) {
      continue;
    }
    const double ratio = face.antidiffusive > 0.0
                             ? std::min(donate_ratio[face.left], accept_ratio[face.right])
                             : std::min(donate_ratio[face.right], accept_ratio[face.left]);
    const double flux = ratio * face.antidiffusive;
    alpha_[face.left] -= time_step * flux / dof_volume_[face.left];
    alpha_[face.right] += time_step * flux / dof_volume_[face.right];
  }

  // Safety net: the limiter keeps [0,1] up to round-off, a larger violation
  // would be a limiter bug and is counted in the diagnostics.
  for (std::size_t dof = 0; dof < n_dofs; ++dof) {
    if (alpha_[dof] < 0.0) {
      if (alpha_[dof] < -bound_tolerance) {
        ++clipped_;
      }
      alpha_[dof] = 0.0;
    } else if (alpha_[dof] > 1.0) {
      if (alpha_[dof] > 1.0 + bound_tolerance) {
        ++clipped_;
      }
      alpha_[dof] = 1.0;
    }
  }
}

template <int dim>
void VofAdvection<dim>::advance(const double end_time, const VelocityField &velocity) {
  if (dof_handler_ == nullptr) {
    throw std::logic_error("VofAdvection::advance() called before initialize()");
  }
  if (!velocity) {
    throw std::invalid_argument("VofAdvection::advance() needs a velocity field");
  }
  if (!(end_time >= time_)) {
    throw std::invalid_argument("VofAdvection::advance(): end_time " + std::to_string(end_time) +
                                " is before the current time " + std::to_string(time_));
  }
  validate_options();
  steps_ = 0;
  clipped_ = 0;

  while (time_ < end_time) {
    compute_face_fluxes(time_, velocity);
    double time_step = time_step_limit();
    time_step = std::min(time_step, end_time - time_);
    if (options_.max_time_step > 0.0) {
      time_step = std::min(time_step, options_.max_time_step);
    }
    if (!(time_step > 0.0)) {
      // No transport at this time (a zero velocity field): nothing moves.
      time_ = end_time;
      break;
    }

    if (options_.time_scheme == TimeScheme::explicit_euler) {
      euler_update(time_step);
      time_ += time_step;
    } else {
      // SSP-RK2: two bounded Euler stages combined as
      // alpha^{n+1} = 0.5 alpha^n + 0.5 (alpha* + dt L(alpha*)).
      const dealii::Vector<double> start = alpha_;
      euler_update(time_step);
      compute_face_fluxes(time_ + time_step, velocity);
      euler_update(time_step);
      alpha_ *= 0.5;
      alpha_.add(0.5, start);
      time_ += time_step;
    }
    ++steps_;
  }
}

template <int dim> auto VofAdvection<dim>::diagnostics() const -> Diagnostics {
  Diagnostics result;
  if (alpha_.size() == 0) {
    return result;
  }
  result.min_alpha = std::numeric_limits<double>::max();
  result.max_alpha = std::numeric_limits<double>::lowest();
  for (std::size_t dof = 0; dof < alpha_.size(); ++dof) {
    result.min_alpha = std::min(result.min_alpha, alpha_[dof]);
    result.max_alpha = std::max(result.max_alpha, alpha_[dof]);
    result.volume += alpha_[dof] * dof_volume_[dof];
    if (alpha_[dof] < -bound_tolerance || alpha_[dof] > 1.0 + bound_tolerance) {
      ++result.out_of_bounds;
    }
  }
  result.initial_volume = initial_volume_;
  result.volume_error =
      std::abs(result.volume - initial_volume_) / std::max(initial_volume_, 1e-300);
  result.clipped = clipped_;
  return result;
}

template class VofAdvection<2>;
template class VofAdvection<3>;

} // namespace fem
