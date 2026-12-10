#pragma once

#include <vector>

namespace fem {

/// One counted stress cycle: its range, its mean stress and how often it
/// occurred.
///
/// The amplitude of a cycle is half the range; mean-stress corrections such as
/// Goodman's use the mean. All stresses share one consistent unit (typically
/// Pa or MPa).
struct StressCycle {
  double range = 0.0; ///< Maximum minus minimum stress, never negative.
  double mean = 0.0;  ///< Midpoint stress, (maximum + minimum) / 2.
  int count = 0;      ///< Number of cycles represented by this entry.
};

/// Counts stress cycles in @p history with the ASTM E1049 three-point method
/// (ASTM E1049-85(2017), §5.4.4).
///
/// The history is a sequence of stress samples. It is signed: compression is
/// negative and matters because it shifts the mean stress. The samples are
/// first reduced to their turning points (peaks and valleys), then every
/// closed hysteresis loop is counted once.
///
/// Ranges still open at the end of the history are residual half cycles.
/// StressCycle::count is an integer, so each residual range is reported
/// conservatively as one full cycle rather than half a cycle.
///
/// @throws std::invalid_argument when a sample is not finite.
std::vector<StressCycle> rainflow(const std::vector<double> &history);

/// Cycles to failure of a Basquin S-N curve with an endurance limit.
///
/// The curve is @c amplitude = fatigue_strength * N^exponent, so
/// @c N = (amplitude / fatigue_strength)^(1 / exponent).
///
/// Returns infinity, meaning infinite life, when @p amplitude is zero or does
/// not exceed @p endurance_limit.
///
/// @param amplitude        Stress amplitude (half a cycle range), non-negative.
/// @param fatigue_strength Stress amplitude at one cycle, positive.
/// @param exponent         Basquin exponent, negative (steels: about -0.05 to
///                         -0.12).
/// @param endurance_limit  Amplitude at or below which life is infinite,
///                         non-negative; zero disables the limit.
///
/// @throws std::invalid_argument for an out-of-range or non-finite argument.
double cycles_to_failure(double amplitude, double fatigue_strength, double exponent,
                         double endurance_limit = 0.0);

/// Goodman mean-stress correction: the fully reversed amplitude that does the
/// same damage as @p amplitude applied at @p mean.
///
/// @c equivalent = amplitude / (1 - mean / ultimate_strength)
///
/// A compressive mean (negative) lowers the equivalent amplitude; a tensile
/// mean raises it.
///
/// @param amplitude         Stress amplitude, non-negative.
/// @param mean              Mean stress; must stay below @p ultimate_strength.
/// @param ultimate_strength Ultimate tensile strength, positive.
///
/// @throws std::invalid_argument when an argument is out of range, not finite,
///         or @p mean is not below @p ultimate_strength.
double equivalent_amplitude(double amplitude, double mean, double ultimate_strength);

/// Miner linear damage accumulation of @p cycles on a Basquin S-N curve.
///
/// @c D = sum(count_i / N_i), with @c N_i from cycles_to_failure() at the
/// amplitude of each cycle (half its range). Cycles at or below the endurance
/// limit contribute nothing. Damage of 1 or more predicts failure.
///
/// @throws std::invalid_argument for a negative range or count, a non-finite
///         value, or invalid curve parameters (see cycles_to_failure()).
double miner_damage(const std::vector<StressCycle> &cycles, double fatigue_strength,
                    double exponent, double endurance_limit = 0.0);

/// Safety factor against fatigue failure: 1 / damage.
///
/// Returns infinity when @p damage is zero (nothing accumulated) and zero when
/// it is infinite (immediate failure).
///
/// @throws std::invalid_argument when @p damage is negative or NaN.
double safety_factor(double damage);

} // namespace fem
