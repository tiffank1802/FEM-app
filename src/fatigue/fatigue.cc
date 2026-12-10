#include <fem/fatigue/fatigue.h>

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>

namespace fem {

namespace {

constexpr double kInfiniteLife = std::numeric_limits<double>::infinity();

void require_finite(double value, const char *name, const char *context) {
  if (!std::isfinite(value)) {
    throw std::invalid_argument(std::string(context) + ": " + name +
                                " must be finite, got " + std::to_string(value));
  }
}

void require_non_negative(double value, const char *name, const char *context) {
  require_finite(value, name, context);
  if (value < 0.0) {
    throw std::invalid_argument(std::string(context) + ": " + name +
                                " must be non-negative, got " + std::to_string(value));
  }
}

void require_positive(double value, const char *name, const char *context) {
  require_finite(value, name, context);
  if (value <= 0.0) {
    throw std::invalid_argument(std::string(context) + ": " + name +
                                " must be positive, got " + std::to_string(value));
  }
}

void validate_sn_curve(double fatigue_strength, double exponent, double endurance_limit,
                       const char *context) {
  require_positive(fatigue_strength, "fatigue strength", context);
  require_finite(exponent, "exponent", context);
  if (exponent >= 0.0) {
    throw std::invalid_argument(std::string(context) + ": exponent must be negative, got " +
                                std::to_string(exponent));
  }
  require_non_negative(endurance_limit, "endurance limit", context);
}

/// Reduces a sampled history to its turning points: equal neighbours collapse
/// and samples inside a monotonic run are dropped.
std::vector<double> turning_points(const std::vector<double> &history) {
  std::vector<double> points;
  points.reserve(history.size());
  for (const double value : history) {
    if (!points.empty() && value == points.back()) {
      continue;
    }
    if (points.size() >= 2) {
      const double previous = points[points.size() - 2];
      const double last = points.back();
      const bool rising = last > previous;
      if ((rising && value > last) || (!rising && value < last)) {
        points.back() = value; // still inside the same monotonic run
        continue;
      }
    }
    points.push_back(value);
  }
  return points;
}

} // namespace

std::vector<StressCycle> rainflow(const std::vector<double> &history) {
  for (const double value : history) {
    require_finite(value, "each stress sample", "rainflow");
  }

  const std::vector<double> points = turning_points(history);
  std::vector<double> stack;
  stack.reserve(points.size());
  std::vector<StressCycle> cycles;

  // ASTM E1049 three-point rule: for the last three points, if the range of
  // the first pair is no larger than the range of the second, the first pair
  // closes a hysteresis loop and both points are removed.
  for (const double point : points) {
    stack.push_back(point);
    while (stack.size() >= 3) {
      const std::size_t n = stack.size();
      const double first = stack[n - 3];
      const double second = stack[n - 2];
      const double range = std::abs(second - first);
      if (range > std::abs(stack[n - 1] - second)) {
        break;
      }
      cycles.push_back({range, 0.5 * (first + second), 1});
      stack.erase(stack.end() - 3, stack.end() - 1);
    }
  }

  // The remaining ranges never closed into a loop. They are half cycles, but
  // count is an integer, so report each conservatively as one full cycle.
  for (std::size_t i = 1; i < stack.size(); ++i) {
    cycles.push_back(
        {std::abs(stack[i] - stack[i - 1]), 0.5 * (stack[i] + stack[i - 1]), 1});
  }
  return cycles;
}

double cycles_to_failure(double amplitude, double fatigue_strength, double exponent,
                         double endurance_limit) {
  require_non_negative(amplitude, "amplitude", "cycles_to_failure");
  validate_sn_curve(fatigue_strength, exponent, endurance_limit, "cycles_to_failure");

  if (amplitude == 0.0 || amplitude <= endurance_limit) {
    return kInfiniteLife;
  }
  return std::pow(amplitude / fatigue_strength, 1.0 / exponent);
}

double equivalent_amplitude(double amplitude, double mean, double ultimate_strength) {
  require_non_negative(amplitude, "amplitude", "equivalent_amplitude");
  require_finite(mean, "mean stress", "equivalent_amplitude");
  require_positive(ultimate_strength, "ultimate strength", "equivalent_amplitude");
  if (mean >= ultimate_strength) {
    throw std::invalid_argument(
        "equivalent_amplitude: mean stress (" + std::to_string(mean) +
        ") must be below the ultimate strength (" + std::to_string(ultimate_strength) + ")");
  }
  return amplitude / (1.0 - mean / ultimate_strength);
}

double miner_damage(const std::vector<StressCycle> &cycles, double fatigue_strength,
                    double exponent, double endurance_limit) {
  validate_sn_curve(fatigue_strength, exponent, endurance_limit, "miner_damage");

  double damage = 0.0;
  for (const StressCycle &cycle : cycles) {
    require_non_negative(cycle.range, "cycle range", "miner_damage");
    require_finite(cycle.mean, "cycle mean", "miner_damage");
    if (cycle.count < 0) {
      throw std::invalid_argument("miner_damage: cycle count must be non-negative, got " +
                                  std::to_string(cycle.count));
    }
    const double life =
        cycles_to_failure(0.5 * cycle.range, fatigue_strength, exponent, endurance_limit);
    if (std::isinf(life)) {
      continue;
    }
    damage += static_cast<double>(cycle.count) / life;
  }
  return damage;
}

double safety_factor(double damage) {
  if (std::isnan(damage) || damage < 0.0) {
    throw std::invalid_argument("safety_factor: damage must be non-negative, got " +
                                std::to_string(damage));
  }
  if (damage == 0.0) {
    return kInfiniteLife;
  }
  return 1.0 / damage;
}

} // namespace fem
