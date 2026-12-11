#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <random>
#include <vector>

namespace fem::uq {

/// Seedable pseudo-random engine shared by all samplers.
///
/// Every sampler takes a seed and draws only from this engine, so a run is
/// reproducible: the same seed yields the same samples. The code never relies
/// on std::uniform_real_distribution or std::uniform_int_distribution, whose
/// mapping from engine output is implementation-defined.
using Rng = std::mt19937_64;

/// Family of a one-dimensional input distribution.
enum class DistributionKind {
  uniform,  ///< Constant density on [lower, upper].
  normal,   ///< Gaussian with mean and standard deviation.
  lognormal ///< exp(Normal): X > 0 with ln(X) Gaussian.
};

/// One input variable of an uncertainty study.
///
/// A distribution is a kind plus two parameters:
///
/// | kind      | parameter_a           | parameter_b                |
/// |-----------|-----------------------|----------------------------|
/// | uniform   | lower bound           | upper bound                |
/// | normal    | mean                  | standard deviation (> 0)   |
/// | lognormal | mean of ln(X)         | standard deviation of ln(X) (> 0) |
///
/// The lognormal parameters describe the underlying normal distribution of
/// ln(X), so its median is exp(parameter_a) and its mean is
/// exp(parameter_a + parameter_b^2 / 2).
///
/// The factory functions below build and validate a distribution; prefer
/// them over filling the fields by hand.
struct Distribution {
  DistributionKind kind = DistributionKind::uniform;
  double parameter_a = 0.0;
  double parameter_b = 1.0;

  /// Uniform distribution on [lower, upper].
  ///
  /// @throws std::invalid_argument unless both bounds are finite and
  ///         lower < upper.
  static Distribution uniform(double lower, double upper);

  /// Normal distribution with @p mean and @p standard_deviation.
  ///
  /// @throws std::invalid_argument unless both arguments are finite and the
  ///         standard deviation is positive.
  static Distribution normal(double mean, double standard_deviation);

  /// Lognormal distribution whose logarithm is Normal(log_mean, log_standard_deviation).
  ///
  /// @throws std::invalid_argument unless both arguments are finite and the
  ///         log-standard deviation is positive.
  static Distribution lognormal(double log_mean, double log_standard_deviation);

  /// Checks the parameters.
  ///
  /// @throws std::invalid_argument with a human-readable reason when a
  ///         parameter is not finite or out of range.
  void validate() const;

  /// Draws one value from the distribution.
  ///
  /// Deterministic for a given engine state: the engine is the only source of
  /// randomness.
  double sample(Rng &rng) const;

  /// Inverse cumulative distribution: the value x with P(X <= x) = @p probability.
  ///
  /// @p probability must lie in [0, 1]. At the endpoints the unbounded
  /// distributions return their mathematical limits: normal gives -inf at 0
  /// and +inf at 1, lognormal gives 0 at 0 and +inf at 1.
  ///
  /// @throws std::invalid_argument when @p probability is not in [0, 1] or the
  ///         distribution parameters are invalid.
  double quantile(double probability) const;
};

/// Draws @p count independent samples from @p marginals by crude Monte Carlo.
///
/// The result has @p count rows, one per sample, and one column per marginal
/// (column j is drawn from marginals[j]). The samples are produced from
/// std::mt19937_64 seeded with @p seed, so the same seed yields the same
/// matrix.
///
/// @throws std::invalid_argument for an empty @p marginals, a zero count or an
///         invalid distribution.
std::vector<std::vector<double>> sample_monte_carlo(const std::vector<Distribution> &marginals,
                                                   std::size_t count, std::uint64_t seed);

/// Draws @p count samples with Latin hypercube sampling.
///
/// Every marginal is stratified into @p count equiprobable strata: each
/// stratum contains exactly one sample per dimension, which reduces the
/// variance of the resulting estimators compared with crude Monte Carlo. The
/// result layout and seeding are the same as sample_monte_carlo().
///
/// @throws std::invalid_argument for an empty @p marginals, a zero count or an
///         invalid distribution.
std::vector<std::vector<double>> sample_latin_hypercube(const std::vector<Distribution> &marginals,
                                                       std::size_t count, std::uint64_t seed);

/// Summary of one sample of scalar outputs.
struct SampleStatistics {
  std::size_t count = 0;           ///< Number of values.
  double mean = 0.0;               ///< Arithmetic mean.
  double variance = 0.0;           ///< Unbiased sample variance (n - 1 denominator).
  double standard_deviation = 0.0; ///< Square root of the variance.
  double minimum = 0.0;
  double maximum = 0.0;
};

/// Computes mean, variance, standard deviation, minimum and maximum.
///
/// The variance is the unbiased sample estimate with an n - 1 denominator; it
/// is reported as 0 for a single value, where it is undefined.
///
/// @throws std::invalid_argument for an empty or non-finite sample.
SampleStatistics summarize(const std::vector<double> &values);

/// Linear-interpolated percentile, the convention of numpy.
///
/// The sorted sample is treated as a piecewise linear function of the rank
/// (n - 1) * p / 100. @p p is a percentage in [0, 100]: percentile(v, 0) is the
/// minimum, percentile(v, 50) the median and percentile(v, 100) the maximum.
/// The input is not modified.
///
/// @throws std::invalid_argument for an empty or non-finite sample, or a
///         percentage outside [0, 100].
double percentile(const std::vector<double> &values, double p);

/// Two-sided confidence interval for the mean.
struct ConfidenceInterval {
  double lower = 0.0;
  double upper = 0.0;
  double confidence = 0.95; ///< Requested confidence level, e.g. 0.95.
};

/// Student's t confidence interval for the mean: mean +/- t * s / sqrt(n).
///
/// With n values, the half width uses n - 1 degrees of freedom and the
/// (1 + confidence) / 2 quantile of the t distribution, which is exact for
/// normal data and appropriate for the small samples produced by a
/// sensitivity study.
///
/// @param values     At least two finite values.
/// @param confidence Level in (0, 1), typically 0.95.
///
/// @throws std::invalid_argument when there are fewer than two values, a value
///         is not finite, or @p confidence is outside (0, 1).
ConfidenceInterval mean_confidence_interval(const std::vector<double> &values,
                                            double confidence = 0.95);

/// Scalar model evaluated by the sensitivity analysis.
using Model = std::function<double(const std::vector<double> &)>;

/// Settings of sobol_indices().
struct SobolOptions {
  /// Number N of base samples. The cost is (k + 2) * N model evaluations for
  /// k inputs; must be at least 2.
  std::size_t base_samples = 1024;
  /// Seed of the base sample matrices, so the indices are reproducible.
  std::uint64_t seed = 0;
};

/// Variance-based sensitivity indices of one model output.
struct SobolResult {
  /// First-order (main effect) index of every input, S_i = V_i / V.
  std::vector<double> first_order;
  /// Total-effect index of every input, ST_i = 1 - V_{-i} / V.
  std::vector<double> total;
  /// Estimated output variance V from all model evaluations.
  double variance = 0.0;
};

/// Sobol sensitivity indices by Saltelli sampling.
///
/// Two independent base matrices A and B of N = options.base_samples rows are
/// drawn with Latin hypercube sampling. For every input i a matrix AB_i is A
/// with column i replaced by B, and the model is evaluated on A, B and every
/// AB_i. With Y the model output and V the sample variance of all evaluations:
///
/// - first order (Saltelli et al. 2010):
///   S_i = mean(Y_B * (Y_ABi - Y_A)) / V
/// - total effect (Jansen 1999):
///   ST_i = mean((Y_A - Y_ABi)^2) / (2 V)
///
/// The estimators converge as O(1 / sqrt(N)); the indices are estimates, not
/// exact values. Negative small indices are normal for inputs with no effect.
///
/// References: Saltelli et al., "Variance based sensitivity analysis of model
/// output. Design and estimator for the total sensitivity index", Computer
/// Physics Communications 181 (2010); Jansen, "Analysis of variance designs
/// for numerical experiments", Math. Comput. Simulation 1999.
///
/// @throws std::invalid_argument for an empty model, empty @p marginals,
///         base_samples < 2 or an invalid distribution.
/// @throws std::runtime_error when the model returns a non-finite value or its
///         output has zero variance (the indices are undefined).
SobolResult sobol_indices(const std::vector<Distribution> &marginals, const Model &model,
                          const SobolOptions &options = {});

} // namespace fem::uq
