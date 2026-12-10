#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace fem {
namespace systems {

/// Identifier of a block in a BlockDiagram. Ids are handed out in insertion
/// order and stay stable.
using BlockId = std::size_t;

/// Sentinel block id meaning "none".
inline constexpr BlockId invalid_block = static_cast<BlockId>(-1);

/// Type of the signal a port carries.
///
/// The engine is scalar: every port carries one real signal. The enum is the
/// extension point for vector or event signals.
enum class PortType { real };

/// One typed port of a block.
struct Port {
  std::string name;               ///< Port name used in error messages, e.g. "u".
  PortType type = PortType::real; ///< Signal type carried by the port.
};

/// Kinds of blocks the engine provides.
///
/// Signals are scalars and time is the only independent variable. Stateful
/// blocks (integrator, first_order_transfer) carry one continuous state each;
/// every other kind is memoryless.
enum class BlockKind {
  /// y = value.
  constant,
  /// y = gain * u.
  gain,
  /// y = sum(weights[i] * u[i]); the weights default to one.
  sum,
  /// y = a * b. The nonlinear block of the catalogue.
  product,
  /// dx/dt = u, y = x. Breaks algebraic loops.
  integrator,
  /// tau dx/dt = gain * u - x, y = x, i.e. the transfer function
  /// gain / (tau s + 1). Breaks algebraic loops.
  first_order_transfer,
  /// y = offset + amplitude * sin(frequency * t + phase).
  sine_source,
  /// y = before for t < step_time, y = after otherwise.
  step_source,
  /// Records its input over time; a scope with no output.
  probe,
};

/// Kind name as used in block names and diagnostics, e.g. "gain".
std::string to_string(BlockKind kind);

/// True when the block carries a continuous state (integrator,
/// first_order_transfer).
bool is_stateful(BlockKind kind);

/// True when the block output depends on its input at the same instant.
///
/// A cycle of direct-feedthrough blocks is an algebraic loop; a cycle that
/// passes through a block without direct feedthrough (a stateful one) is a
/// dynamic loop and is allowed.
bool has_direct_feedthrough(BlockKind kind);

/// Parameters of a new block. Fields that do not apply to @ref kind are
/// ignored; the relevant ones are validated by BlockDiagram::add_block().
struct BlockSpec {
  BlockKind kind = BlockKind::gain;

  /// Block name. Must be unique in the diagram; an empty name asks for an
  /// automatic one such as "gain#1".
  std::string name;

  /// constant: output value.
  double value = 0.0;

  /// gain: the gain. first_order_transfer: the DC gain.
  double gain = 1.0;

  /// first_order_transfer: the time constant tau, positive.
  double time_constant = 1.0;

  /// integrator, first_order_transfer: initial value of the state.
  double initial_state = 0.0;

  /// sine_source: peak amplitude around the offset.
  double amplitude = 1.0;

  /// sine_source: angular frequency in rad/s.
  double frequency = 1.0;

  /// sine_source: phase in rad.
  double phase = 0.0;

  /// sine_source: mean value.
  double offset = 0.0;

  /// step_source: value before the step.
  double before = 0.0;

  /// step_source: value from the step on.
  double after = 1.0;

  /// step_source: time of the step in s.
  double step_time = 0.0;

  /// sum: number of inputs, at least one.
  std::size_t input_count = 2;

  /// sum: one weight per input. Empty means all weights are one.
  std::vector<double> weights;
};

/// Read-only view of an added block.
struct Block {
  BlockId id = 0;          ///< Id in the diagram.
  BlockKind kind = BlockKind::gain;
  std::string name;        ///< Unique name.
  std::vector<Port> inputs;
  std::vector<Port> outputs;
};

/// A directed connection from an output port to an input port.
struct Connection {
  BlockId from = 0;
  std::size_t from_port = 0;
  BlockId to = 0;
  std::size_t to_port = 0;
};

/// Continuous-time linear state space
///
///     dx/dt = A x + B u(t),   y = C x + D u(t)
///
/// as assembled by BlockDiagram::state_space(). The inputs u are the source
/// waveforms (constant, sine_source, step_source), evaluated with
/// BlockDiagram::source_values().
struct StateSpace {
  std::vector<std::vector<double>> a; ///< n x n state matrix.
  std::vector<std::vector<double>> b; ///< n x m input matrix.
  std::vector<std::vector<double>> c; ///< p x n output matrix.
  std::vector<std::vector<double>> d; ///< p x m feedthrough matrix.
  std::vector<double> initial_state;  ///< n initial state values.

  std::vector<std::string> state_names;  ///< One name per state, e.g. "x.x".
  std::vector<std::string> input_names;  ///< One name per source, e.g. "r.y".
  std::vector<std::string> output_names; ///< One name per probe.
};

/// Time integration scheme used by BlockDiagram::simulate().
enum class TimeStepper {
  /// Explicit classical fourth-order Runge-Kutta. Accurate for non-stiff
  /// diagrams; unstable when the step exceeds its stability region.
  rk4,
  /// Implicit backward Euler with a Newton iteration. Unconditionally stable
  /// for the linear blocks; the Newton loop handles product blocks.
  backward_euler,
};

/// Settings of BlockDiagram::simulate().
struct SimulationOptions {
  TimeStepper stepper = TimeStepper::rk4;

  /// Time step in s, positive.
  double step = 1e-3;

  /// Number of steps; the result holds steps + 1 samples from 0 to steps*step.
  std::size_t steps = 100;

  /// backward_euler: relative residual tolerance of the Newton iteration.
  /// The residual is compared with the magnitude of the state.
  double newton_tolerance = 1e-12;

  /// backward_euler: maximum Newton iterations per step.
  std::size_t newton_max_iterations = 50;
};

/// Time history of a simulation, sampled at t = i * step.
struct SimulationResult {
  TimeStepper stepper = TimeStepper::rk4;
  double step = 0.0;

  std::vector<double> time;                  ///< Sample times.
  std::vector<std::string> state_names;      ///< One name per state.
  std::vector<std::string> probe_names;      ///< One name per probe.
  std::vector<std::vector<double>> states;   ///< states[i] at time[i].
  std::vector<std::vector<double>> probes;   ///< probes[i] at time[i].

  /// Newton iterations per backward Euler step; empty for RK4.
  std::vector<std::size_t> newton_iterations;
};

/// A directed block diagram of scalar signals.
///
/// Build the diagram with add_block() and connect(), then either assemble the
/// state space with state_space(), or integrate it with simulate(). Inputs may
/// fan out to several blocks, but every input is driven by at most one output.
///
/// Example, a first-order plant y' = -y + u under a gain:
///
///     BlockDiagram diagram;
///     const BlockId u = diagram.add_block({.kind = BlockKind::step_source});
///     const BlockId plant =
///         diagram.add_block({.kind = BlockKind::first_order_transfer});
///     diagram.connect(u, 0, plant, 0);
///
/// The diagram owns its blocks; ids stay valid until the diagram is destroyed.
class BlockDiagram {
public:
  /// Adds a block and returns its id.
  ///
  /// @throws std::invalid_argument for a duplicate name or an invalid
  ///         parameter of the kind (non-finite value, non-positive time
  ///         constant, empty sum, wrong weight count, ...).
  BlockId add_block(BlockSpec spec);

  /// Connects output port @p from_port of @p from to input port @p to_port of
  /// @p to. An output may drive several inputs; an input accepts one driver.
  ///
  /// @throws std::invalid_argument for an unknown block or port, mismatched
  ///         port types, an already driven input, or a self-loop on a block
  ///         without a state.
  void connect(BlockId from, std::size_t from_port, BlockId to, std::size_t to_port);

  /// Number of blocks in the diagram.
  std::size_t block_count() const noexcept { return blocks_.size(); }

  /// Read-only view of one block.
  ///
  /// @throws std::out_of_range for an unknown id.
  const Block &block(BlockId id) const;

  /// Every connection, in insertion order.
  const std::vector<Connection> &connections() const noexcept { return connections_; }

  /// Order in which block outputs can be evaluated: stateful blocks first
  /// (their output is the state), then memoryless blocks in dependency order.
  ///
  /// @throws std::logic_error when the diagram contains an algebraic loop,
  ///         i.e. a cycle made only of direct-feedthrough blocks. A loop that
  ///         passes through an integrator or a first-order transfer is a
  ///         dynamic loop and is allowed.
  std::vector<BlockId> evaluation_order() const;

  /// Source waveforms at @p time, in source index order (block insertion
  /// order among the source blocks).
  std::vector<double> source_values(double time) const;

  /// Initial state of the diagram, in state index order.
  const std::vector<double> &initial_state() const noexcept { return initial_state_; }

  /// Assembles the continuous-time state space at the initial state and
  /// @p time. Exact for linear diagrams; with product blocks it is the
  /// linearisation at that operating point.
  ///
  /// @throws std::logic_error for an algebraic loop.
  StateSpace state_space(double time = 0.0) const;

  /// Integrates the diagram from its initial state and records the state and
  /// probe history.
  ///
  /// @throws std::invalid_argument for invalid options.
  /// @throws std::logic_error for an algebraic loop.
  /// @throws std::runtime_error when the backward Euler Newton iteration does
  ///         not converge (singular or ill-conditioned Jacobian, too few
  ///         iterations).
  SimulationResult simulate(const SimulationOptions &options) const;

private:
  struct Record {
    Block block;
    BlockSpec spec;
    std::size_t state_index = invalid_block;
    std::size_t source_index = invalid_block;
    std::size_t probe_index = invalid_block;
  };

  struct SourceSlot {
    BlockId block = invalid_block;
    std::size_t port = 0;
  };

  struct Evaluation;

  Evaluation evaluate(const std::vector<double> &state, double time) const;
  std::vector<BlockId> algebraic_order() const;
  std::vector<double> rk4_step(const std::vector<double> &state, double time, double step) const;
  std::vector<double> backward_euler_step(const std::vector<double> &previous, double time,
                                         double step, const SimulationOptions &options,
                                         std::size_t &iterations) const;

  std::vector<Record> blocks_;
  std::vector<Connection> connections_;
  std::vector<std::vector<SourceSlot>> input_sources_;
  std::vector<double> initial_state_;
  std::size_t source_count_ = 0;
  std::size_t probe_count_ = 0;
};

} // namespace systems
} // namespace fem
