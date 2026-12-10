// Verification of the block-diagram engine.
//
// The tests check the assembled state space and the time integration against
// closed-form solutions: an underdamped mass-spring-damper, a first-order plant
// in a unity-feedback loop, a stiff first-order system that is unstable with
// explicit RK4 but stable with backward Euler, and the nonlinear dx/dt = -x^3
// solved with Newton iterations. Structure checks cover algebraic-loop
// rejection, dynamic loops through an integrator, invalid connections and
// duplicate blocks.

#include <fem/systems/block_diagram.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace fem::systems;

int failures = 0;

void check(bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

bool near(double actual, double expected, double tolerance = 1e-12) {
  const double scale = std::max({1.0, std::abs(actual), std::abs(expected)});
  return std::abs(actual - expected) <= tolerance * scale;
}

bool relatively_near(double actual, double expected, double tolerance) {
  const double scale = std::max(std::abs(actual), std::abs(expected));
  return std::abs(actual - expected) <= tolerance * scale;
}

template <typename Exception = std::exception>
void check_throws(const std::function<void()> &action, const std::string &what,
                  const std::string &message = {}) {
  try {
    action();
  } catch (const Exception &error) {
    if (!message.empty() &&
        std::string(error.what()).find(message) == std::string::npos) {
      std::cerr << "FAIL: " << what << " (message '" << error.what()
                << "' does not contain '" << message << "')\n";
      ++failures;
    }
    return;
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << what << " (wrong exception: " << error.what() << ")\n";
    ++failures;
    return;
  }
  std::cerr << "FAIL: " << what << " (no exception was thrown)\n";
  ++failures;
}

/// Mass-spring-damper: m x'' + c x' + k x = 0, underdamped.
void test_mass_spring_damper() {
  const double mass = 1.0;
  const double damping = 0.5;
  const double stiffness = 4.0;
  const double omega = std::sqrt(stiffness / mass);
  const double zeta = damping / (2.0 * std::sqrt(stiffness * mass));
  const double omega_d = omega * std::sqrt(1.0 - zeta * zeta);
  const double decay = zeta * omega;
  const double x0 = 1.0;
  const double v0 = 0.0;

  const auto position = [&](double t) {
    return std::exp(-decay * t) *
           (x0 * std::cos(omega_d * t) +
            (v0 + decay * x0) / omega_d * std::sin(omega_d * t));
  };
  const auto velocity = [&](double t) {
    return -std::exp(-decay * t) * (decay * decay / omega_d + omega_d) *
           std::sin(omega_d * t);
  };

  BlockDiagram diagram;
  const BlockId x = diagram.add_block(
      {.kind = BlockKind::integrator, .name = "position", .initial_state = x0});
  const BlockId v = diagram.add_block(
      {.kind = BlockKind::integrator, .name = "velocity", .initial_state = v0});
  const BlockId spring =
      diagram.add_block({.kind = BlockKind::gain, .name = "spring", .gain = -stiffness / mass});
  const BlockId damper =
      diagram.add_block({.kind = BlockKind::gain, .name = "damper", .gain = -damping / mass});
  const BlockId acceleration =
      diagram.add_block({.kind = BlockKind::sum, .name = "acceleration", .input_count = 2});
  const BlockId probe_x = diagram.add_block({.kind = BlockKind::probe, .name = "x"});
  const BlockId probe_v = diagram.add_block({.kind = BlockKind::probe, .name = "v"});

  diagram.connect(x, 0, spring, 0);
  diagram.connect(v, 0, damper, 0);
  diagram.connect(spring, 0, acceleration, 0);
  diagram.connect(damper, 0, acceleration, 1);
  diagram.connect(acceleration, 0, v, 0);
  diagram.connect(v, 0, x, 0);
  diagram.connect(x, 0, probe_x, 0);
  diagram.connect(v, 0, probe_v, 0);

  // The assembled state space of [x, v] is [[0, 1], [-k/m, -c/m]].
  const StateSpace space = diagram.state_space();
  check(space.a.size() == 2 && space.a[0].size() == 2, "the mass-spring has two states");
  check(near(space.a[0][0], 0.0) && near(space.a[0][1], 1.0), "dx/dt = v");
  check(near(space.a[1][0], -stiffness / mass) && near(space.a[1][1], -damping / mass),
        "dv/dt = -k/m x - c/m v");
  check(space.b.empty() || (space.b.size() == 2 && space.b[0].empty()),
        "the mass-spring has no source input");
  check(space.output_names == std::vector<std::string>{"x", "v"},
        "the probes name the outputs");

  const double step = 1e-3;
  const std::size_t steps = 5000;
  const SimulationResult result =
      diagram.simulate({.stepper = TimeStepper::rk4, .step = step, .steps = steps});

  double position_error = 0.0;
  double velocity_error = 0.0;
  for (std::size_t i = 0; i <= steps; ++i) {
    position_error = std::max(position_error, std::abs(result.probes[i][0] - position(result.time[i])));
    velocity_error = std::max(velocity_error, std::abs(result.probes[i][1] - velocity(result.time[i])));
  }
  check(position_error < 1e-8, "RK4 matches the analytical position, error " +
                                  std::to_string(position_error));
  check(velocity_error < 1e-8, "RK4 matches the analytical velocity, error " +
                                  std::to_string(velocity_error));
}

/// First-order plant in a unity-feedback loop with a step reference.
void test_feedback_loop() {
  const double controller = 2.0;
  const double tau = 1.0;
  const double plant_gain = 1.0;
  const double pole = (1.0 + controller * plant_gain) / tau;
  const double dc_gain = controller * plant_gain / (1.0 + controller * plant_gain);

  BlockDiagram diagram;
  const BlockId reference =
      diagram.add_block({.kind = BlockKind::step_source, .name = "r", .after = 1.0});
  const BlockId error = diagram.add_block(
      {.kind = BlockKind::sum, .name = "error", .input_count = 2, .weights = {1.0, -1.0}});
  const BlockId gain =
      diagram.add_block({.kind = BlockKind::gain, .name = "controller", .gain = controller});
  const BlockId plant = diagram.add_block({.kind = BlockKind::first_order_transfer,
                                           .name = "plant",
                                           .gain = plant_gain,
                                           .time_constant = tau});
  const BlockId output = diagram.add_block({.kind = BlockKind::probe, .name = "y"});

  diagram.connect(reference, 0, error, 0);
  diagram.connect(plant, 0, error, 1);
  diagram.connect(error, 0, gain, 0);
  diagram.connect(gain, 0, plant, 0);
  diagram.connect(plant, 0, output, 0);

  // Closed loop: y' = -pole y + controller * plant_gain r, y = x.
  const StateSpace space = diagram.state_space();
  check(space.a.size() == 1 && near(space.a[0][0], -pole), "the closed-loop pole is -(1 + K)/tau");
  check(space.b.size() == 1 && near(space.b[0][0], controller * plant_gain),
        "the reference enters with K");
  check(near(space.c[0][0], 1.0) && near(space.d[0][0], 0.0), "the probe sees the plant state");

  const double step = 1e-3;
  const std::size_t steps = 3000;
  const SimulationResult result =
      diagram.simulate({.stepper = TimeStepper::rk4, .step = step, .steps = steps});
  for (const double sample : {0.5, 1.0, 3.0}) {
    const std::size_t index = static_cast<std::size_t>(std::lround(sample / step));
    const double expected = dc_gain * (1.0 - std::exp(-pole * result.time[index]));
    check(near(result.probes[index][0], expected, 1e-6),
          "the closed-loop response matches the analytical step at t = " +
              std::to_string(sample));
  }
  check(near(result.probes.back()[0], dc_gain, 1e-4), "the closed loop settles at K/(1 + K)");
}

/// Stiff first-order system: RK4 is unstable, backward Euler is stable.
void test_stiff_system() {
  const auto make = [](double lambda) {
    BlockDiagram diagram;
    const BlockId x =
        diagram.add_block({.kind = BlockKind::integrator, .name = "x", .initial_state = 1.0});
    const BlockId decay =
        diagram.add_block({.kind = BlockKind::gain, .name = "decay", .gain = -lambda});
    const BlockId probe = diagram.add_block({.kind = BlockKind::probe, .name = "x_probe"});
    diagram.connect(x, 0, decay, 0);
    diagram.connect(decay, 0, x, 0);
    diagram.connect(x, 0, probe, 0);
    return diagram;
  };

  // h * lambda = 10: the RK4 stability region is long exceeded.
  const double lambda = 1000.0;
  const double step = 0.01;
  const std::size_t steps = 20;
  const BlockDiagram stiff = make(lambda);

  const SimulationResult explicit_result =
      stiff.simulate({.stepper = TimeStepper::rk4, .step = step, .steps = steps});
  check(std::abs(explicit_result.states.back()[0]) > 1e10,
        "RK4 diverges on the stiff system, |x| = " +
            std::to_string(std::abs(explicit_result.states.back()[0])));

  const SimulationResult implicit_result =
      stiff.simulate({.stepper = TimeStepper::backward_euler, .step = step, .steps = steps});
  const double amplification = 1.0 / (1.0 + step * lambda);
  check(relatively_near(implicit_result.states.back()[0], std::pow(amplification, steps), 1e-9),
        "backward Euler follows x_{n+1} = x_n / (1 + h lambda)");
  check(std::abs(implicit_result.states.back()[0]) < 1.0,
        "backward Euler stays bounded on the stiff system");
  bool monotone = true;
  for (std::size_t i = 1; i <= steps; ++i) {
    monotone = monotone && implicit_result.states[i][0] < implicit_result.states[i - 1][0] &&
               implicit_result.states[i][0] > 0.0;
  }
  check(monotone, "backward Euler decays monotonically");

  // h * lambda = 0.1: RK4 is inside its stability region and accurate.
  const BlockDiagram mild = make(100.0);
  const SimulationResult accurate =
      mild.simulate({.stepper = TimeStepper::rk4, .step = 1e-3, .steps = 100});
  check(relatively_near(accurate.states.back()[0], std::exp(-10.0), 1e-4),
        "RK4 matches the exact solution when stable");
}

/// Algebraic loops are rejected; loops through a state are allowed.
void test_loops() {
  BlockDiagram loop;
  const BlockId g1 = loop.add_block({.kind = BlockKind::gain, .name = "g1", .gain = 2.0});
  const BlockId g2 = loop.add_block({.kind = BlockKind::gain, .name = "g2", .gain = 3.0});
  loop.connect(g1, 0, g2, 0);
  loop.connect(g2, 0, g1, 0);

  check_throws<std::logic_error>([&] { (void)loop.evaluation_order(); },
                                 "an algebraic loop has no evaluation order", "algebraic loop");
  check_throws<std::logic_error>(
      [&] { (void)loop.simulate({.stepper = TimeStepper::rk4, .step = 1e-3, .steps = 10}); },
      "an algebraic loop cannot be simulated", "algebraic loop");

  // A loop through an integrator is a dynamic loop: dx/dt = -x.
  BlockDiagram dynamic;
  const BlockId state =
      dynamic.add_block({.kind = BlockKind::integrator, .name = "i", .initial_state = 1.0});
  const BlockId gain = dynamic.add_block({.kind = BlockKind::gain, .name = "g", .gain = -1.0});
  const BlockId probe = dynamic.add_block({.kind = BlockKind::probe, .name = "x"});
  dynamic.connect(state, 0, gain, 0);
  dynamic.connect(gain, 0, state, 0);
  dynamic.connect(state, 0, probe, 0);

  check(dynamic.evaluation_order().size() == 3, "a loop through an integrator is allowed");
  const SimulationResult result =
      dynamic.simulate({.stepper = TimeStepper::rk4, .step = 1e-4, .steps = 1000});
  check(near(result.probes.back()[0], std::exp(-0.1), 1e-8),
        "the dynamic loop integrates dx/dt = -x");

  // Self-loops: rejected without a state, allowed with one.
  BlockDiagram memoryless;
  const BlockId self = memoryless.add_block({.kind = BlockKind::gain, .name = "g"});
  check_throws<std::invalid_argument>([&] { memoryless.connect(self, 0, self, 0); },
                                     "a memoryless self-loop is rejected", "self-loop");

  BlockDiagram stateful;
  const BlockId integrator =
      stateful.add_block({.kind = BlockKind::integrator, .name = "i", .initial_state = 1.0});
  stateful.connect(integrator, 0, integrator, 0); // dx/dt = x
  const SimulationResult growth =
      stateful.simulate({.stepper = TimeStepper::rk4, .step = 1e-4, .steps = 100});
  check(near(growth.states.back()[0], std::exp(0.01), 1e-9),
        "a self-loop through an integrator is dx/dt = x");
}

/// Invalid connections, duplicate names and invalid parameters.
void test_invalid_models() {
  BlockDiagram diagram;
  const BlockId constant =
      diagram.add_block({.kind = BlockKind::constant, .name = "c", .value = 1.0});
  const BlockId gain = diagram.add_block({.kind = BlockKind::gain, .name = "g"});
  const BlockId probe = diagram.add_block({.kind = BlockKind::probe, .name = "p"});

  check_throws<std::invalid_argument>([&] { diagram.connect(99, 0, gain, 0); },
                                     "an unknown source block is rejected");
  check_throws<std::invalid_argument>([&] { diagram.connect(constant, 0, 99, 0); },
                                     "an unknown target block is rejected");
  check_throws<std::invalid_argument>([&] { diagram.connect(constant, 5, gain, 0); },
                                     "an unknown output port is rejected");
  check_throws<std::invalid_argument>([&] { diagram.connect(constant, 0, gain, 3); },
                                     "an unknown input port is rejected");
  check_throws<std::invalid_argument>([&] { diagram.connect(probe, 0, gain, 0); },
                                     "a probe has no output");
  check_throws<std::invalid_argument>([&] { diagram.connect(constant, 0, constant, 0); },
                                     "a source has no input");

  diagram.connect(constant, 0, gain, 0);
  check_throws<std::invalid_argument>([&] { diagram.connect(constant, 0, gain, 0); },
                                     "an input accepts one driver", "already connected");

  // Fan-out from one output to several inputs is allowed.
  const BlockId second_probe = diagram.add_block({.kind = BlockKind::probe, .name = "p2"});
  diagram.connect(gain, 0, probe, 0);
  diagram.connect(gain, 0, second_probe, 0);
  check(diagram.connections().size() == 3, "fan-out adds one connection per input");

  BlockDiagram names;
  names.add_block({.kind = BlockKind::gain, .name = "dup"});
  check_throws<std::invalid_argument>(
      [&] { names.add_block({.kind = BlockKind::sum, .name = "dup"}); },
      "a duplicate block name is rejected", "duplicate");

  BlockDiagram specs;
  check_throws<std::invalid_argument>(
      [&] { specs.add_block({.kind = BlockKind::sum, .input_count = 0}); },
      "a sum needs an input");
  check_throws<std::invalid_argument>(
      [&] { specs.add_block({.kind = BlockKind::sum, .input_count = 2, .weights = {1.0}}); },
      "a sum needs one weight per input");
  check_throws<std::invalid_argument>(
      [&] {
        specs.add_block({.kind = BlockKind::first_order_transfer, .time_constant = 0.0});
      },
      "the time constant must be positive");
  check_throws<std::invalid_argument>(
      [&] {
        specs.add_block(
            {.kind = BlockKind::gain, .gain = std::numeric_limits<double>::quiet_NaN()});
      },
      "a non-finite gain is rejected");

  check_throws<std::invalid_argument>(
      [&] { (void)diagram.simulate({.step = 0.0}); }, "a zero step is rejected");
  check_throws<std::invalid_argument>(
      [&] { (void)diagram.simulate({.step = 1e-3, .steps = 1, .newton_max_iterations = 0}); },
      "a zero Newton limit is rejected");
}

/// Sources: sine and step waveforms are sampled exactly.
void test_sources() {
  BlockDiagram diagram;
  const BlockId sine = diagram.add_block({.kind = BlockKind::sine_source,
                                          .name = "sine_src",
                                          .amplitude = 2.0,
                                          .frequency = 3.0,
                                          .phase = 0.5,
                                          .offset = 1.0});
  const BlockId step = diagram.add_block(
      {.kind = BlockKind::step_source, .name = "step_src", .before = 2.0, .after = -1.0,
       .step_time = 0.5});
  const BlockId sine_probe = diagram.add_block({.kind = BlockKind::probe, .name = "sine"});
  const BlockId step_probe = diagram.add_block({.kind = BlockKind::probe, .name = "step"});
  diagram.connect(sine, 0, sine_probe, 0);
  diagram.connect(step, 0, step_probe, 0);

  const double step_size = 1e-2;
  const std::size_t steps = 100;
  const SimulationResult result =
      diagram.simulate({.stepper = TimeStepper::rk4, .step = step_size, .steps = steps});
  bool sine_ok = true;
  bool step_ok = true;
  for (std::size_t i = 0; i <= steps; ++i) {
    const double t = result.time[i];
    sine_ok = sine_ok &&
              near(result.probes[i][0], 1.0 + 2.0 * std::sin(3.0 * t + 0.5), 1e-12);
    step_ok = step_ok && near(result.probes[i][1], t < 0.5 ? 2.0 : -1.0, 1e-12);
  }
  check(sine_ok, "the sine source samples its waveform");
  check(step_ok, "the step source switches at its step time");
}

/// The nonlinear block drives the Newton iteration of backward Euler.
void test_nonlinear_newton() {
  BlockDiagram diagram;
  const BlockId x =
      diagram.add_block({.kind = BlockKind::integrator, .name = "x", .initial_state = 1.0});
  const BlockId square = diagram.add_block({.kind = BlockKind::product, .name = "square"});
  const BlockId cube = diagram.add_block({.kind = BlockKind::product, .name = "cube"});
  const BlockId negate = diagram.add_block({.kind = BlockKind::gain, .name = "negate", .gain = -1.0});
  const BlockId probe = diagram.add_block({.kind = BlockKind::probe, .name = "x_probe"});
  diagram.connect(x, 0, square, 0);
  diagram.connect(x, 0, square, 1);
  diagram.connect(square, 0, cube, 0);
  diagram.connect(x, 0, cube, 1);
  diagram.connect(cube, 0, negate, 0);
  diagram.connect(negate, 0, x, 0);
  diagram.connect(x, 0, probe, 0);

  const double step = 0.01;
  const std::size_t steps = 50;
  const double exact = 1.0 / std::sqrt(2.0); // x(0.5) for dx/dt = -x^3, x(0) = 1
  const SimulationResult implicit =
      diagram.simulate({.stepper = TimeStepper::backward_euler, .step = step, .steps = steps});

  check(!implicit.newton_iterations.empty(), "backward Euler records Newton iterations");
  check(*std::max_element(implicit.newton_iterations.begin(),
                         implicit.newton_iterations.end()) > 2,
        "Newton iterates on the nonlinear block");

  bool implicit_equation = true;
  for (std::size_t i = 0; i < steps; ++i) {
    const double next = implicit.states[i + 1][0];
    implicit_equation =
        implicit_equation &&
        std::abs(next + step * next * next * next - implicit.states[i][0]) < 1e-10;
  }
  check(implicit_equation, "every backward Euler step satisfies x_{n+1} + h x_{n+1}^3 = x_n");
  check(near(implicit.states.back()[0], exact, 0.02),
        "backward Euler tracks the exact nonlinear solution, x = " +
            std::to_string(implicit.states.back()[0]));

  const SimulationResult explicit_result =
      diagram.simulate({.stepper = TimeStepper::rk4, .step = step, .steps = steps});
  check(near(explicit_result.states.back()[0], exact, 1e-6),
        "RK4 matches the exact nonlinear solution");
  check(explicit_result.newton_iterations.empty(), "RK4 records no Newton iterations");

  check_throws<std::runtime_error>(
      [&] {
        (void)diagram.simulate({.stepper = TimeStepper::backward_euler,
                               .step = step,
                               .steps = 1,
                               .newton_max_iterations = 1});
      },
      "a Newton iteration limit is reported", "Newton did not converge");
}

} // namespace

int main() {
  test_mass_spring_damper();
  test_feedback_loop();
  test_stiff_system();
  test_loops();
  test_invalid_models();
  test_sources();
  test_nonlinear_newton();
  if (failures == 0) {
    return 0;
  }
  std::cerr << failures << " check(s) failed\n";
  return 1;
}
