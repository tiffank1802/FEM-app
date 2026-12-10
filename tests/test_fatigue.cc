#include <fem/fatigue/fatigue.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

bool near(double actual, double expected) {
  const double scale = std::max({1.0, std::abs(actual), std::abs(expected)});
  return std::abs(actual - expected) <= 1e-12 * scale;
}

void check_throws(const std::function<void()> &action, const char *what) {
  try {
    action();
  } catch (const std::invalid_argument &) {
    return;
  } catch (const std::runtime_error &) {
    return;
  }
  std::cerr << "FAIL: " << what << " (no exception was thrown)\n";
  ++failures;
}

void check_cycles(const std::vector<fem::StressCycle> &actual,
                  const std::vector<fem::StressCycle> &expected, const char *what) {
  bool same = actual.size() == expected.size();
  for (std::size_t i = 0; same && i < expected.size(); ++i) {
    same = near(actual[i].range, expected[i].range) &&
           near(actual[i].mean, expected[i].mean) && actual[i].count == expected[i].count;
  }
  check(same, what);
}

} // namespace

int main() {
  using fem::cycles_to_failure;
  using fem::equivalent_amplitude;
  using fem::miner_damage;
  using fem::rainflow;
  using fem::safety_factor;
  using fem::StressCycle;

  // --- rainflow (ASTM E1049 three-point method) ---------------------------
  // Hand-computed: the inner excursion 4 -> 1 -> 4 closes first (range 3,
  // mean 2.5), then the outer loop 0 -> 4 -> 0 (range 4, mean 2).
  check_cycles(rainflow({0.0, 4.0, 1.0, 4.0, 0.0}), {{3.0, 2.5, 1}, {4.0, 2.0, 1}},
               "a nested history counts the inner cycle before the outer one");

  // Two identical reversals 1 -> 3 -> 1, counted twice.
  check_cycles(rainflow({1.0, 3.0, 1.0, 3.0, 1.0}), {{2.0, 2.0, 1}, {2.0, 2.0, 1}},
               "an alternating history counts every reversal");

  // Monotonic runs and plateaus collapse to the turning points 0, 3, 0.
  check_cycles(rainflow({0.0, 1.0, 1.0, 2.0, 3.0, 3.0, 2.0, 1.0, 0.0}), {{3.0, 1.5, 1}},
               "only turning points are counted");

  // No closed loop: the residual range is reported conservatively as one full
  // cycle.
  check_cycles(rainflow({0.0, 10.0}), {{10.0, 5.0, 1}},
               "a residual range is counted as one conservative cycle");

  check(rainflow({}).empty(), "an empty history has no cycles");
  check(rainflow({5.0}).empty(), "a single sample has no cycles");
  check_throws([] { (void)rainflow({0.0, std::numeric_limits<double>::quiet_NaN()}); },
               "a non-finite sample is rejected");
  check_throws([] { (void)rainflow({0.0, std::numeric_limits<double>::infinity()}); },
               "an infinite sample is rejected");

  // --- Basquin S-N curve --------------------------------------------------
  const double strength = 1000.0;
  const double exponent = -0.1;

  check(near(cycles_to_failure(1000.0, strength, exponent), 1.0),
        "the amplitude at the strength lasts one cycle");
  check(near(cycles_to_failure(500.0, strength, exponent), 1024.0),
        "half the strength lasts 2^10 cycles");
  check(near(cycles_to_failure(250.0, strength, exponent), 1048576.0),
        "a quarter of the strength lasts 4^10 cycles");

  check(std::isinf(cycles_to_failure(250.0, strength, exponent, 300.0)),
        "infinite life below the endurance limit");
  check(std::isinf(cycles_to_failure(300.0, strength, exponent, 300.0)),
        "infinite life at the endurance limit");
  check(near(cycles_to_failure(301.0, strength, exponent, 300.0), std::pow(0.301, -10.0)),
        "finite life above the endurance limit");
  check(std::isinf(cycles_to_failure(0.0, strength, exponent)),
        "zero amplitude never fails");

  check_throws([] { (void)cycles_to_failure(-1.0, 1000.0, -0.1); },
               "a negative amplitude is rejected");
  check_throws(
      [] { (void)cycles_to_failure(std::numeric_limits<double>::quiet_NaN(), 1000.0, -0.1); },
      "a non-finite amplitude is rejected");
  check_throws([] { (void)cycles_to_failure(500.0, 0.0, -0.1); },
               "a non-positive strength is rejected");
  check_throws([] { (void)cycles_to_failure(500.0, -1000.0, -0.1); },
               "a negative strength is rejected");
  check_throws([] { (void)cycles_to_failure(500.0, 1000.0, 0.0); },
               "a zero exponent is rejected");
  check_throws([] { (void)cycles_to_failure(500.0, 1000.0, 0.1); },
               "a positive exponent is rejected");
  check_throws([] { (void)cycles_to_failure(500.0, 1000.0, -0.1, -1.0); },
               "a negative endurance limit is rejected");

  // --- Goodman mean-stress correction -------------------------------------
  check(near(equivalent_amplitude(100.0, 0.0, 500.0), 100.0),
        "a zero mean leaves the amplitude unchanged");
  check(near(equivalent_amplitude(100.0, 200.0, 500.0), 100.0 / 0.6),
        "a tensile mean amplifies the equivalent amplitude");
  check(near(equivalent_amplitude(100.0, -100.0, 500.0), 100.0 / 1.2),
        "a compressive mean reduces the equivalent amplitude");
  check(near(equivalent_amplitude(0.0, 200.0, 500.0), 0.0), "a zero amplitude stays zero");

  check_throws([] { (void)equivalent_amplitude(100.0, 500.0, 500.0); },
               "a mean equal to the ultimate strength is rejected");
  check_throws([] { (void)equivalent_amplitude(100.0, 600.0, 500.0); },
               "a mean above the ultimate strength is rejected");
  check_throws([] { (void)equivalent_amplitude(100.0, 100.0, 0.0); },
               "a non-positive ultimate strength is rejected");
  check_throws([] { (void)equivalent_amplitude(-1.0, 0.0, 500.0); },
               "a negative amplitude is rejected");

  // --- Miner damage and safety factor -------------------------------------
  // Two fully reversed cycles of range 1000: amplitude 500 lasts 1024 cycles.
  const std::vector<StressCycle> cycles{{1000.0, 0.0, 2}};
  const double damage = miner_damage(cycles, strength, exponent);
  check(near(damage, 2.0 / 1024.0), "Miner sums count / life");
  check(near(safety_factor(damage), 512.0), "the safety factor is 1 / damage");
  check(std::isinf(safety_factor(0.0)), "no damage means infinite safety");
  check(near(safety_factor(std::numeric_limits<double>::infinity()), 0.0),
        "infinite damage means no safety");
  check(near(miner_damage({{1000.0, 0.0, 2}}, strength, exponent, 600.0), 0.0),
        "cycles below the endurance limit add no damage");
  check(near(miner_damage({{1000.0, 0.0, 3}}, strength, exponent), 3.0 / 1024.0),
        "the count multiplies the damage");

  // The whole pipeline: counting the history -500, 500, -500, 500, -500 gives
  // two cycles of range 1000 and mean 0, hence the same damage as above.
  const std::vector<StressCycle> counted = rainflow({-500.0, 500.0, -500.0, 500.0, -500.0});
  check(counted.size() == 2, "the alternating history yields two cycles");
  check(near(miner_damage(counted, strength, exponent), damage),
        "rainflow feeds Miner damage");

  check_throws([] { (void)miner_damage({{-1.0, 0.0, 1}}, 1000.0, -0.1); },
               "a negative range is rejected");
  check_throws([] { (void)miner_damage({{1000.0, 0.0, -1}}, 1000.0, -0.1); },
               "a negative count is rejected");
  const StressCycle nan_mean{1000.0, std::numeric_limits<double>::quiet_NaN(), 1};
  check_throws([&] { (void)miner_damage({nan_mean}, 1000.0, -0.1); },
               "a non-finite mean is rejected");
  check_throws([] { (void)safety_factor(-0.5); }, "a negative damage is rejected");
  check_throws([] { (void)safety_factor(std::numeric_limits<double>::quiet_NaN()); },
               "a NaN damage is rejected");

  return failures == 0 ? 0 : 1;
}
