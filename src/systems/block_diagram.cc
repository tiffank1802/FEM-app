#include <fem/systems/block_diagram.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace fem {
namespace systems {

namespace {

/// One signal during the evaluation of a diagram: its value and the partial
/// derivatives with respect to the states and the source inputs.
struct Signal {
  double value = 0.0;
  std::vector<double> dx; ///< d value / d state.
  std::vector<double> du; ///< d value / d source input.
};

Signal zero_signal(std::size_t states, std::size_t inputs) {
  Signal signal;
  signal.dx.assign(states, 0.0);
  signal.du.assign(inputs, 0.0);
  return signal;
}

void require_finite(double value, const char *what) {
  if (!std::isfinite(value)) {
    throw std::invalid_argument(std::string(what) + " must be finite");
  }
}

bool is_source(BlockKind kind) {
  return kind == BlockKind::constant || kind == BlockKind::sine_source ||
         kind == BlockKind::step_source;
}

std::vector<Port> make_inputs(BlockKind kind, const BlockSpec &spec) {
  switch (kind) {
  case BlockKind::gain:
  case BlockKind::integrator:
  case BlockKind::first_order_transfer:
  case BlockKind::probe:
    return {{"u", PortType::real}};
  case BlockKind::sum: {
    std::vector<Port> ports;
    ports.reserve(spec.input_count);
    for (std::size_t i = 0; i < spec.input_count; ++i) {
      ports.push_back({"u" + std::to_string(i), PortType::real});
    }
    return ports;
  }
  case BlockKind::product:
    return {{"a", PortType::real}, {"b", PortType::real}};
  case BlockKind::constant:
  case BlockKind::sine_source:
  case BlockKind::step_source:
    return {};
  }
  return {};
}

std::vector<Port> make_outputs(BlockKind kind) {
  switch (kind) {
  case BlockKind::integrator:
    return {{"x", PortType::real}};
  case BlockKind::constant:
  case BlockKind::gain:
  case BlockKind::sum:
  case BlockKind::product:
  case BlockKind::first_order_transfer:
  case BlockKind::sine_source:
  case BlockKind::step_source:
    return {{"y", PortType::real}};
  case BlockKind::probe:
    return {};
  }
  return {};
}

void validate_spec(const BlockSpec &spec) {
  switch (spec.kind) {
  case BlockKind::constant:
    require_finite(spec.value, "the constant value");
    break;
  case BlockKind::gain:
    require_finite(spec.gain, "the gain");
    break;
  case BlockKind::sum:
    if (spec.input_count == 0) {
      throw std::invalid_argument("a sum needs at least one input");
    }
    if (!spec.weights.empty() && spec.weights.size() != spec.input_count) {
      throw std::invalid_argument("a sum with " + std::to_string(spec.input_count) +
                                  " inputs needs as many weights, got " +
                                  std::to_string(spec.weights.size()));
    }
    for (const double weight : spec.weights) {
      require_finite(weight, "a sum weight");
    }
    break;
  case BlockKind::product:
    break;
  case BlockKind::integrator:
    require_finite(spec.initial_state, "the integrator initial state");
    break;
  case BlockKind::first_order_transfer:
    if (!(spec.time_constant > 0.0) || !std::isfinite(spec.time_constant)) {
      throw std::invalid_argument("a first-order transfer needs a positive finite time constant");
    }
    require_finite(spec.gain, "the first-order transfer gain");
    require_finite(spec.initial_state, "the first-order transfer initial state");
    break;
  case BlockKind::sine_source:
    require_finite(spec.amplitude, "the sine amplitude");
    require_finite(spec.frequency, "the sine frequency");
    require_finite(spec.phase, "the sine phase");
    require_finite(spec.offset, "the sine offset");
    break;
  case BlockKind::step_source:
    require_finite(spec.before, "the step value before the step");
    require_finite(spec.after, "the step value after the step");
    require_finite(spec.step_time, "the step time");
    break;
  case BlockKind::probe:
    break;
  }
}

/// Names the cycle left by the topological sort, e.g. "sum#1 -> gain#2 -> sum#1".
std::string describe_cycle(const std::vector<std::vector<BlockId>> &successors,
                           const std::vector<std::size_t> &indegree,
                           const std::vector<std::string> &names) {
  const std::size_t count = successors.size();
  std::vector<int> color(count, 0); // 0 unvisited, 1 on the path, 2 done
  std::vector<BlockId> path;
  std::string cycle;

  std::function<bool(BlockId)> visit = [&](BlockId id) -> bool {
    color[id] = 1;
    path.push_back(id);
    for (const BlockId next : successors[id]) {
      if (indegree[next] == 0) {
        continue; // already ordered, cannot be part of the cycle
      }
      if (color[next] == 0) {
        if (visit(next)) {
          return true;
        }
      } else if (color[next] == 1) {
        std::ostringstream text;
        auto it = std::find(path.begin(), path.end(), next);
        for (; it != path.end(); ++it) {
          text << names[*it] << " -> ";
        }
        text << names[next];
        cycle = text.str();
        return true;
      }
    }
    path.pop_back();
    color[id] = 2;
    return false;
  };

  for (BlockId id = 0; id < count; ++id) {
    if (indegree[id] > 0 && color[id] == 0 && visit(id)) {
      break;
    }
  }
  return cycle.empty() ? "unresolved cycle" : cycle;
}

/// Solves the dense linear system a x = b with partial pivoting.
std::vector<double> solve_dense(std::vector<std::vector<double>> a, std::vector<double> b) {
  const std::size_t n = b.size();
  for (std::size_t column = 0; column < n; ++column) {
    std::size_t pivot = column;
    for (std::size_t row = column + 1; row < n; ++row) {
      if (std::abs(a[row][column]) > std::abs(a[pivot][column])) {
        pivot = row;
      }
    }
    if (std::abs(a[pivot][column]) < 1e-300) {
      throw std::runtime_error("backward Euler: the Newton Jacobian is singular");
    }
    std::swap(a[column], a[pivot]);
    std::swap(b[column], b[pivot]);
    for (std::size_t row = column + 1; row < n; ++row) {
      const double factor = a[row][column] / a[column][column];
      if (factor == 0.0) {
        continue;
      }
      for (std::size_t k = column; k < n; ++k) {
        a[row][k] -= factor * a[column][k];
      }
      b[row] -= factor * b[column];
    }
  }
  std::vector<double> x(n, 0.0);
  for (std::size_t i = n; i-- > 0;) {
    double sum = b[i];
    for (std::size_t j = i + 1; j < n; ++j) {
      sum -= a[i][j] * x[j];
    }
    x[i] = sum / a[i][i];
  }
  return x;
}

} // namespace

std::string to_string(BlockKind kind) {
  switch (kind) {
  case BlockKind::constant:
    return "constant";
  case BlockKind::gain:
    return "gain";
  case BlockKind::sum:
    return "sum";
  case BlockKind::product:
    return "product";
  case BlockKind::integrator:
    return "integrator";
  case BlockKind::first_order_transfer:
    return "first_order_transfer";
  case BlockKind::sine_source:
    return "sine_source";
  case BlockKind::step_source:
    return "step_source";
  case BlockKind::probe:
    return "probe";
  }
  return "unknown";
}

bool is_stateful(BlockKind kind) {
  return kind == BlockKind::integrator || kind == BlockKind::first_order_transfer;
}

bool has_direct_feedthrough(BlockKind kind) { return !is_stateful(kind); }

BlockId BlockDiagram::add_block(BlockSpec spec) {
  validate_spec(spec);
  std::string name = spec.name;
  if (name.empty()) {
    const std::string base = to_string(spec.kind);
    for (std::size_t i = 1; name.empty(); ++i) {
      std::string candidate = base + "#" + std::to_string(i);
      const bool taken = std::any_of(blocks_.begin(), blocks_.end(), [&](const Record &record) {
        return record.block.name == candidate;
      });
      if (!taken) {
        name = std::move(candidate);
      }
    }
  }
  for (const Record &record : blocks_) {
    if (record.block.name == name) {
      throw std::invalid_argument("duplicate block name '" + name + "'");
    }
  }

  Record record;
  record.block.id = blocks_.size();
  record.block.kind = spec.kind;
  record.block.name = name;
  record.block.inputs = make_inputs(spec.kind, spec);
  record.block.outputs = make_outputs(spec.kind);
  record.spec = spec;
  record.spec.name = name;
  if (is_stateful(spec.kind)) {
    record.state_index = initial_state_.size();
    initial_state_.push_back(spec.initial_state);
  }
  if (is_source(spec.kind)) {
    record.source_index = source_count_++;
  }
  if (spec.kind == BlockKind::probe) {
    record.probe_index = probe_count_++;
  }
  input_sources_.emplace_back(record.block.inputs.size());
  blocks_.push_back(std::move(record));
  return blocks_.back().block.id;
}

void BlockDiagram::connect(BlockId from, std::size_t from_port, BlockId to, std::size_t to_port) {
  if (from >= blocks_.size()) {
    throw std::invalid_argument("connect: block " + std::to_string(from) + " does not exist");
  }
  if (to >= blocks_.size()) {
    throw std::invalid_argument("connect: block " + std::to_string(to) + " does not exist");
  }
  const Block &source = blocks_[from].block;
  const Block &target = blocks_[to].block;
  if (from_port >= source.outputs.size()) {
    throw std::invalid_argument("block '" + source.name + "' has no output port " +
                                std::to_string(from_port));
  }
  if (to_port >= target.inputs.size()) {
    throw std::invalid_argument("block '" + target.name + "' has no input port " +
                                std::to_string(to_port));
  }
  if (source.outputs[from_port].type != target.inputs[to_port].type) {
    throw std::invalid_argument("cannot connect '" + source.name + "'." +
                                source.outputs[from_port].name + " to '" + target.name + "." +
                                target.inputs[to_port].name + ": mismatched port types");
  }
  if (input_sources_[to][to_port].block != invalid_block) {
    throw std::invalid_argument("input '" + target.name + "." + target.inputs[to_port].name +
                                "' is already connected");
  }
  if (from == to && !is_stateful(source.kind)) {
    throw std::invalid_argument("self-loop on block '" + source.name +
                                "' without a state; insert an integrator or a first-order "
                                "transfer to break it");
  }
  input_sources_[to][to_port] = {from, from_port};
  connections_.push_back({from, from_port, to, to_port});
}

const Block &BlockDiagram::block(BlockId id) const {
  if (id >= blocks_.size()) {
    throw std::out_of_range("block " + std::to_string(id) + " does not exist");
  }
  return blocks_[id].block;
}

std::vector<BlockId> BlockDiagram::algebraic_order() const {
  const std::size_t count = blocks_.size();
  std::vector<std::vector<BlockId>> successors(count);
  std::vector<std::size_t> indegree(count, 0);
  for (const Connection &connection : connections_) {
    if (!has_direct_feedthrough(blocks_[connection.from].block.kind)) {
      continue;
    }
    successors[connection.from].push_back(connection.to);
  }
  for (auto &list : successors) {
    std::sort(list.begin(), list.end());
    list.erase(std::unique(list.begin(), list.end()), list.end());
    for (const BlockId next : list) {
      ++indegree[next];
    }
  }

  std::priority_queue<BlockId, std::vector<BlockId>, std::greater<BlockId>> ready;
  for (BlockId id = 0; id < count; ++id) {
    if (indegree[id] == 0) {
      ready.push(id);
    }
  }
  std::vector<BlockId> order;
  order.reserve(count);
  while (!ready.empty()) {
    const BlockId id = ready.top();
    ready.pop();
    order.push_back(id);
    for (const BlockId next : successors[id]) {
      if (--indegree[next] == 0) {
        ready.push(next);
      }
    }
  }
  if (order.size() != count) {
    std::vector<std::string> names(count);
    for (BlockId id = 0; id < count; ++id) {
      names[id] = blocks_[id].block.name;
    }
    throw std::logic_error(
        "algebraic loop detected: " + describe_cycle(successors, indegree, names) +
        "; a loop must pass through an integrator or a first-order transfer");
  }
  return order;
}

std::vector<BlockId> BlockDiagram::evaluation_order() const {
  const std::vector<BlockId> order = algebraic_order();
  std::vector<BlockId> result;
  result.reserve(order.size());
  for (BlockId id = 0; id < blocks_.size(); ++id) {
    if (is_stateful(blocks_[id].block.kind)) {
      result.push_back(id);
    }
  }
  for (const BlockId id : order) {
    if (!is_stateful(blocks_[id].block.kind)) {
      result.push_back(id);
    }
  }
  return result;
}

std::vector<double> BlockDiagram::source_values(double time) const {
  std::vector<double> values(source_count_, 0.0);
  for (const Record &record : blocks_) {
    if (record.source_index == invalid_block) {
      continue;
    }
    switch (record.block.kind) {
    case BlockKind::constant:
      values[record.source_index] = record.spec.value;
      break;
    case BlockKind::sine_source:
      values[record.source_index] =
          record.spec.offset +
          record.spec.amplitude * std::sin(record.spec.frequency * time + record.spec.phase);
      break;
    case BlockKind::step_source:
      values[record.source_index] =
          time < record.spec.step_time ? record.spec.before : record.spec.after;
      break;
    default:
      break;
    }
  }
  return values;
}

struct BlockDiagram::Evaluation {
  std::vector<double> derivative;       ///< dx/dt at the operating point.
  std::vector<double> probe_values;     ///< Probe outputs at the operating point.
  std::vector<std::vector<double>> dfdx; ///< d(dx/dt) / dx.
  std::vector<std::vector<double>> dfdu; ///< d(dx/dt) / du.
  std::vector<std::vector<double>> dydx; ///< dy / dx.
  std::vector<std::vector<double>> dydu; ///< dy / du.
};

BlockDiagram::Evaluation BlockDiagram::evaluate(const std::vector<double> &state,
                                                double time) const {
  const std::size_t state_count = initial_state_.size();
  const std::size_t input_count = source_count_;
  const std::size_t output_count = probe_count_;
  const std::vector<double> inputs = source_values(time);

  Evaluation evaluation;
  evaluation.derivative.assign(state_count, 0.0);
  evaluation.probe_values.assign(output_count, 0.0);
  evaluation.dfdx.assign(state_count, std::vector<double>(state_count, 0.0));
  evaluation.dfdu.assign(state_count, std::vector<double>(input_count, 0.0));
  evaluation.dydx.assign(output_count, std::vector<double>(state_count, 0.0));
  evaluation.dydu.assign(output_count, std::vector<double>(input_count, 0.0));

  std::vector<std::vector<Signal>> signals(blocks_.size());

  // Stateful outputs are the state itself: y = x, independent of the input.
  for (BlockId id = 0; id < blocks_.size(); ++id) {
    const Record &record = blocks_[id];
    if (!is_stateful(record.block.kind)) {
      continue;
    }
    Signal &signal = signals[id].emplace_back();
    signal.value = state[record.state_index];
    signal.dx.assign(state_count, 0.0);
    signal.dx[record.state_index] = 1.0;
    signal.du.assign(input_count, 0.0);
  }

  // Inputs of a block, read from the already evaluated outputs.
  auto gather = [&](BlockId id) {
    const Block &block = blocks_[id].block;
    std::vector<Signal> gathered(block.inputs.size());
    for (std::size_t port = 0; port < block.inputs.size(); ++port) {
      const SourceSlot &slot = input_sources_[id][port];
      if (slot.block != invalid_block) {
        gathered[port] = signals[slot.block][slot.port];
      } else {
        gathered[port] = zero_signal(state_count, input_count);
      }
    }
    return gathered;
  };

  // Memoryless outputs, in algebraic dependency order.
  for (const BlockId id : algebraic_order()) {
    const Record &record = blocks_[id];
    if (is_stateful(record.block.kind)) {
      continue;
    }
    const std::vector<Signal> in = gather(id);
    switch (record.block.kind) {
    case BlockKind::probe:
      break;
    case BlockKind::constant:
    case BlockKind::sine_source:
    case BlockKind::step_source: {
      Signal out = zero_signal(state_count, input_count);
      out.value = inputs[record.source_index];
      out.du[record.source_index] = 1.0;
      signals[id].push_back(std::move(out));
      break;
    }
    case BlockKind::gain: {
      Signal out = zero_signal(state_count, input_count);
      const double gain = record.spec.gain;
      out.value = gain * in[0].value;
      for (std::size_t k = 0; k < state_count; ++k) {
        out.dx[k] = gain * in[0].dx[k];
      }
      for (std::size_t k = 0; k < input_count; ++k) {
        out.du[k] = gain * in[0].du[k];
      }
      signals[id].push_back(std::move(out));
      break;
    }
    case BlockKind::sum: {
      Signal out = zero_signal(state_count, input_count);
      for (std::size_t port = 0; port < in.size(); ++port) {
        const double weight = record.spec.weights.empty() ? 1.0 : record.spec.weights[port];
        out.value += weight * in[port].value;
        for (std::size_t k = 0; k < state_count; ++k) {
          out.dx[k] += weight * in[port].dx[k];
        }
        for (std::size_t k = 0; k < input_count; ++k) {
          out.du[k] += weight * in[port].du[k];
        }
      }
      signals[id].push_back(std::move(out));
      break;
    }
    case BlockKind::product: {
      Signal out = zero_signal(state_count, input_count);
      const Signal &a = in[0];
      const Signal &b = in[1];
      out.value = a.value * b.value;
      for (std::size_t k = 0; k < state_count; ++k) {
        out.dx[k] = a.value * b.dx[k] + b.value * a.dx[k];
      }
      for (std::size_t k = 0; k < input_count; ++k) {
        out.du[k] = a.value * b.du[k] + b.value * a.du[k];
      }
      signals[id].push_back(std::move(out));
      break;
    }
    case BlockKind::integrator:
    case BlockKind::first_order_transfer:
      break; // stateful, handled below
    }
  }

  // State derivatives and their Jacobians.
  for (BlockId id = 0; id < blocks_.size(); ++id) {
    const Record &record = blocks_[id];
    if (!is_stateful(record.block.kind)) {
      continue;
    }
    const std::vector<Signal> in = gather(id);
    const std::size_t state_index = record.state_index;
    const Signal &drive = in[0];
    if (record.block.kind == BlockKind::integrator) {
      evaluation.derivative[state_index] += drive.value;
      for (std::size_t k = 0; k < state_count; ++k) {
        evaluation.dfdx[state_index][k] += drive.dx[k];
      }
      for (std::size_t k = 0; k < input_count; ++k) {
        evaluation.dfdu[state_index][k] += drive.du[k];
      }
    } else {
      const double gain = record.spec.gain;
      const double tau = record.spec.time_constant;
      evaluation.derivative[state_index] +=
          (gain * drive.value - state[state_index]) / tau;
      for (std::size_t k = 0; k < state_count; ++k) {
        evaluation.dfdx[state_index][k] += gain / tau * drive.dx[k];
      }
      evaluation.dfdx[state_index][state_index] -= 1.0 / tau;
      for (std::size_t k = 0; k < input_count; ++k) {
        evaluation.dfdu[state_index][k] += gain / tau * drive.du[k];
      }
    }
  }

  // Probe outputs.
  for (BlockId id = 0; id < blocks_.size(); ++id) {
    const Record &record = blocks_[id];
    if (record.block.kind != BlockKind::probe) {
      continue;
    }
    const std::vector<Signal> in = gather(id);
    const std::size_t probe = record.probe_index;
    evaluation.probe_values[probe] = in[0].value;
    evaluation.dydx[probe] = in[0].dx;
    evaluation.dydu[probe] = in[0].du;
  }

  return evaluation;
}

StateSpace BlockDiagram::state_space(double time) const {
  const Evaluation evaluation = evaluate(initial_state_, time);
  StateSpace space;
  space.a = evaluation.dfdx;
  space.b = evaluation.dfdu;
  space.c = evaluation.dydx;
  space.d = evaluation.dydu;
  space.initial_state = initial_state_;
  for (const Record &record : blocks_) {
    if (record.state_index != invalid_block) {
      space.state_names.push_back(record.block.name + ".x");
    }
    if (record.source_index != invalid_block) {
      space.input_names.push_back(record.block.name + ".y");
    }
    if (record.probe_index != invalid_block) {
      space.output_names.push_back(record.block.name);
    }
  }
  return space;
}

std::vector<double> BlockDiagram::rk4_step(const std::vector<double> &state, double time,
                                           double step) const {
  auto advance = [](const std::vector<double> &base, const std::vector<double> &direction,
                    double scale) {
    std::vector<double> result = base;
    for (std::size_t i = 0; i < result.size(); ++i) {
      result[i] += scale * direction[i];
    }
    return result;
  };
  const std::vector<double> k1 = evaluate(state, time).derivative;
  const std::vector<double> k2 =
      evaluate(advance(state, k1, step / 2.0), time + step / 2.0).derivative;
  const std::vector<double> k3 =
      evaluate(advance(state, k2, step / 2.0), time + step / 2.0).derivative;
  const std::vector<double> k4 = evaluate(advance(state, k3, step), time + step).derivative;
  std::vector<double> next = state;
  for (std::size_t i = 0; i < next.size(); ++i) {
    next[i] += step / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
  }
  return next;
}

std::vector<double> BlockDiagram::backward_euler_step(const std::vector<double> &previous,
                                                      double time, double step,
                                                      const SimulationOptions &options,
                                                      std::size_t &iterations) const {
  std::vector<double> state = previous;
  iterations = 0;
  for (;;) {
    if (iterations >= options.newton_max_iterations) {
      throw std::runtime_error("backward Euler: Newton did not converge after " +
                               std::to_string(options.newton_max_iterations) + " iterations");
    }
    const Evaluation evaluation = evaluate(state, time);
    std::vector<double> residual(state.size());
    double residual_norm = 0.0;
    double state_norm = 0.0;
    double previous_norm = 0.0;
    for (std::size_t i = 0; i < state.size(); ++i) {
      residual[i] = state[i] - previous[i] - step * evaluation.derivative[i];
      residual_norm = std::max(residual_norm, std::abs(residual[i]));
      state_norm = std::max(state_norm, std::abs(state[i]));
      previous_norm = std::max(previous_norm, std::abs(previous[i]));
    }
    ++iterations;
    // The tolerance is relative to the magnitude of the state, so a state
    // that decays towards zero keeps converging instead of stalling at an
    // absolute floor.
    const double scale = std::max(state_norm, previous_norm);
    if (residual_norm == 0.0 || residual_norm <= options.newton_tolerance * scale) {
      break;
    }
    std::vector<std::vector<double>> jacobian = evaluation.dfdx;
    for (std::size_t i = 0; i < jacobian.size(); ++i) {
      for (std::size_t j = 0; j < jacobian.size(); ++j) {
        jacobian[i][j] *= -step;
      }
      jacobian[i][i] += 1.0;
    }
    std::vector<double> rhs(residual.size());
    for (std::size_t i = 0; i < residual.size(); ++i) {
      rhs[i] = -residual[i];
    }
    const std::vector<double> delta = solve_dense(jacobian, rhs);
    for (std::size_t i = 0; i < state.size(); ++i) {
      state[i] += delta[i];
    }
  }
  return state;
}

SimulationResult BlockDiagram::simulate(const SimulationOptions &options) const {
  if (!(options.step > 0.0) || !std::isfinite(options.step)) {
    throw std::invalid_argument("the simulation step must be positive and finite");
  }
  if (!(options.newton_tolerance > 0.0) || !std::isfinite(options.newton_tolerance)) {
    throw std::invalid_argument("the Newton tolerance must be positive and finite");
  }
  if (options.newton_max_iterations == 0) {
    throw std::invalid_argument("the Newton iteration limit must be positive");
  }

  (void)evaluation_order(); // rejects algebraic loops before any integration

  SimulationResult result;
  result.stepper = options.stepper;
  result.step = options.step;
  for (const Record &record : blocks_) {
    if (record.state_index != invalid_block) {
      result.state_names.push_back(record.block.name + ".x");
    }
    if (record.probe_index != invalid_block) {
      result.probe_names.push_back(record.block.name);
    }
  }

  std::vector<double> state = initial_state_;
  double time = 0.0;
  auto record_sample = [&]() {
    result.time.push_back(time);
    result.states.push_back(state);
    result.probes.push_back(evaluate(state, time).probe_values);
  };
  record_sample();
  for (std::size_t k = 0; k < options.steps; ++k) {
    const double next_time = time + options.step;
    if (options.stepper == TimeStepper::rk4) {
      state = rk4_step(state, time, options.step);
    } else {
      std::size_t iterations = 0;
      state = backward_euler_step(state, next_time, options.step, options, iterations);
      result.newton_iterations.push_back(iterations);
    }
    time = next_time;
    record_sample();
  }
  return result;
}

} // namespace systems
} // namespace fem
