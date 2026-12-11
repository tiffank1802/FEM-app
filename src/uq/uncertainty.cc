#include <fem/uq/uncertainty.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

namespace fem::uq {
namespace {

void require_finite(double value, const char *what) {
  if (!std::isfinite(value)) {
    throw std::invalid_argument(std::string("uq: ") + what + " must be finite");
  }
}

/// Uniform draw in the open interval (0, 1) with 53 random bits.
///
/// The half-step offset keeps the value away from 0 and 1, so inverse CDFs of
/// unbounded distributions never see an infinite argument.
double canonical_uniform(Rng &rng) {
  return (static_cast<double>(rng() >> 11) + 0.5) * 0x1.0p-53;
}

/// Unbiased uniform integer in [0, bound) by rejection sampling.
std::uint64_t uniform_index(Rng &rng, std::uint64_t bound) {
  const std::uint64_t threshold = (std::uint64_t{0} - bound) % bound; // 2^64 % bound
  for (;;) {
    const std::uint64_t value = rng();
    if (value >= threshold) {
      return value % bound;
    }
  }
}

double normal_cdf(double x) { return 0.5 * std::erfc(-x / std::numbers::sqrt2); }

/// Inverse of the standard normal CDF.
///
/// Peter Acklam's rational approximation (relative error below 1.15e-9),
/// followed by one Halley refinement step on the CDF, which takes the result
/// to near machine precision in the central region.
double inverse_normal_cdf(double p) {
  if (p <= 0.0) {
    return -std::numeric_limits<double>::infinity();
  }
  if (p >= 1.0) {
    return std::numeric_limits<double>::infinity();
  }

  // Coefficients of the central and tail rational approximations.
  constexpr double a[] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
                          1.383577518672690e+02,  -3.066479806614716e+01, 2.506628277459239e+00};
  constexpr double b[] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                          6.680131188771972e+01,  -1.328068155288572e+01};
  constexpr double c[] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
                          -2.549732539343734e+00, 4.374664141464968e+00,  2.938163982698783e+00};
  constexpr double d[] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
                          3.754408661907416e+00};

  constexpr double p_low = 0.02425;
  constexpr double p_high = 1.0 - p_low;

  double x = 0.0;
  if (p < p_low) {
    const double q = std::sqrt(-2.0 * std::log(p));
    x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
  } else if (p <= p_high) {
    const double q = p - 0.5;
    const double r = q * q;
    x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
  } else {
    const double q = std::sqrt(-2.0 * std::log(1.0 - p));
    x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
  }

  // One Halley step: x <- x - (F(x) - p) / (f(x) - (F(x) - p) * x / 2).
  const double error = normal_cdf(x) - p;
  const double density = std::exp(-0.5 * x * x) / std::sqrt(2.0 * std::numbers::pi);
  if (density > 0.0) {
    x -= error / (density - 0.5 * error * x);
  }
  return x;
}

/// Continued fraction of the incomplete beta function (modified Lentz).
double beta_continued_fraction(double a, double b, double x) {
  constexpr int max_iterations = 300;
  constexpr double epsilon = 3e-14;
  constexpr double fp_min = 1e-300;

  const double qab = a + b;
  const double qap = a + 1.0;
  const double qam = a - 1.0;
  double c = 1.0;
  double d = 1.0 - qab * x / qap;
  if (std::abs(d) < fp_min) {
    d = fp_min;
  }
  d = 1.0 / d;
  double h = d;
  for (int m = 1; m <= max_iterations; ++m) {
    const int m2 = 2 * m;
    double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1.0 + aa * d;
    if (std::abs(d) < fp_min) {
      d = fp_min;
    }
    c = 1.0 + aa / c;
    if (std::abs(c) < fp_min) {
      c = fp_min;
    }
    d = 1.0 / d;
    h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1.0 + aa * d;
    if (std::abs(d) < fp_min) {
      d = fp_min;
    }
    c = 1.0 + aa / c;
    if (std::abs(c) < fp_min) {
      c = fp_min;
    }
    d = 1.0 / d;
    const double delta = d * c;
    h *= delta;
    if (std::abs(delta - 1.0) < epsilon) {
      break;
    }
  }
  return h;
}

/// Regularised incomplete beta function I_x(a, b).
double regularized_incomplete_beta(double a, double b, double x) {
  if (x <= 0.0) {
    return 0.0;
  }
  if (x >= 1.0) {
    return 1.0;
  }
  const double front =
      std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * std::log(x) +
               b * std::log1p(-x));
  if (x < (a + 1.0) / (a + b + 2.0)) {
    return front * beta_continued_fraction(a, b, x) / a;
  }
  return 1.0 - front * beta_continued_fraction(b, a, 1.0 - x) / b;
}

/// CDF of Student's t distribution with @p dof degrees of freedom.
double student_t_cdf(double t, double dof) {
  const double tail = 0.5 * regularized_incomplete_beta(0.5 * dof, 0.5, dof / (dof + t * t));
  return t >= 0.0 ? 1.0 - tail : tail;
}

/// Quantile of Student's t distribution, inverted from the CDF by bisection.
double student_t_quantile(double probability, double dof) {
  if (probability <= 0.5) {
    return -student_t_quantile(1.0 - probability, dof);
  }
  double lower = 0.0;
  double upper = 1e6;
  for (int iteration = 0; iteration < 200; ++iteration) {
    const double mid = 0.5 * (lower + upper);
    if (student_t_cdf(mid, dof) < probability) {
      lower = mid;
    } else {
      upper = mid;
    }
  }
  return 0.5 * (lower + upper);
}

void validate_marginals(const std::vector<Distribution> &marginals) {
  if (marginals.empty()) {
    throw std::invalid_argument("uq: at least one marginal distribution is required");
  }
  for (std::size_t i = 0; i < marginals.size(); ++i) {
    try {
      marginals[i].validate();
    } catch (const std::invalid_argument &error) {
      throw std::invalid_argument("uq: marginal " + std::to_string(i) + ": " + error.what());
    }
  }
}

/// Latin hypercube with an engine the caller owns, so composite designs such
/// as the Sobol base matrices share one deterministic stream.
std::vector<std::vector<double>> latin_hypercube_with_rng(
    const std::vector<Distribution> &marginals, std::size_t count, Rng &rng) {
  const std::size_t dimension = marginals.size();
  std::vector<std::vector<double>> samples(count, std::vector<double>(dimension));
  std::vector<std::size_t> strata(count);
  for (std::size_t j = 0; j < dimension; ++j) {
    for (std::size_t k = 0; k < count; ++k) {
      strata[k] = k;
    }
    for (std::size_t k = count; k > 1; --k) { // Fisher-Yates
      std::swap(strata[k - 1], strata[uniform_index(rng, k)]);
    }
    for (std::size_t k = 0; k < count; ++k) {
      const double u = (static_cast<double>(strata[k]) + canonical_uniform(rng)) /
                       static_cast<double>(count);
      samples[k][j] = marginals[j].quantile(u);
    }
  }
  return samples;
}

double evaluate(const Model &model, const std::vector<double> &x) {
  const double y = model(x);
  if (!std::isfinite(y)) {
    throw std::runtime_error("uq: the model returned a non-finite value");
  }
  return y;
}

} // namespace

Distribution Distribution::uniform(double lower, double upper) {
  Distribution distribution{DistributionKind::uniform, lower, upper};
  distribution.validate();
  return distribution;
}

Distribution Distribution::normal(double mean, double standard_deviation) {
  Distribution distribution{DistributionKind::normal, mean, standard_deviation};
  distribution.validate();
  return distribution;
}

Distribution Distribution::lognormal(double log_mean, double log_standard_deviation) {
  Distribution distribution{DistributionKind::lognormal, log_mean, log_standard_deviation};
  distribution.validate();
  return distribution;
}

void Distribution::validate() const {
  switch (kind) {
  case DistributionKind::uniform:
    require_finite(parameter_a, "the uniform lower bound");
    require_finite(parameter_b, "the uniform upper bound");
    if (!(parameter_a < parameter_b)) {
      throw std::invalid_argument("a uniform distribution requires lower < upper");
    }
    break;
  case DistributionKind::normal:
    require_finite(parameter_a, "the normal mean");
    require_finite(parameter_b, "the normal standard deviation");
    if (!(parameter_b > 0.0)) {
      throw std::invalid_argument("a normal distribution requires a positive standard deviation");
    }
    break;
  case DistributionKind::lognormal:
    require_finite(parameter_a, "the lognormal log-mean");
    require_finite(parameter_b, "the lognormal log-standard deviation");
    if (!(parameter_b > 0.0)) {
      throw std::invalid_argument(
          "a lognormal distribution requires a positive log-standard deviation");
    }
    break;
  }
}

double Distribution::sample(Rng &rng) const { return quantile(canonical_uniform(rng)); }

double Distribution::quantile(double probability) const {
  validate();
  if (!std::isfinite(probability) || probability < 0.0 || probability > 1.0) {
    throw std::invalid_argument("uq: a probability must lie in [0, 1]");
  }
  switch (kind) {
  case DistributionKind::uniform:
    return parameter_a + (parameter_b - parameter_a) * probability;
  case DistributionKind::normal:
    return parameter_a + parameter_b * inverse_normal_cdf(probability);
  case DistributionKind::lognormal:
    return std::exp(parameter_a + parameter_b * inverse_normal_cdf(probability));
  }
  return 0.0; // unreachable
}

std::vector<std::vector<double>> sample_monte_carlo(const std::vector<Distribution> &marginals,
                                                   std::size_t count, std::uint64_t seed) {
  validate_marginals(marginals);
  if (count == 0) {
    throw std::invalid_argument("uq: the sample count must be positive");
  }
  Rng rng(seed);
  std::vector<std::vector<double>> samples(count, std::vector<double>(marginals.size()));
  for (auto &row : samples) {
    for (std::size_t j = 0; j < marginals.size(); ++j) {
      row[j] = marginals[j].sample(rng);
    }
  }
  return samples;
}

std::vector<std::vector<double>> sample_latin_hypercube(const std::vector<Distribution> &marginals,
                                                       std::size_t count, std::uint64_t seed) {
  validate_marginals(marginals);
  if (count == 0) {
    throw std::invalid_argument("uq: the sample count must be positive");
  }
  Rng rng(seed);
  return latin_hypercube_with_rng(marginals, count, rng);
}

SampleStatistics summarize(const std::vector<double> &values) {
  if (values.empty()) {
    throw std::invalid_argument("uq: at least one value is required");
  }
  for (const double value : values) {
    require_finite(value, "every statistic input");
  }

  SampleStatistics statistics;
  statistics.count = values.size();
  statistics.minimum = *std::min_element(values.begin(), values.end());
  statistics.maximum = *std::max_element(values.begin(), values.end());

  double sum = 0.0;
  for (const double value : values) {
    sum += value;
  }
  statistics.mean = sum / static_cast<double>(values.size());

  double sum_squared_deviations = 0.0;
  for (const double value : values) {
    const double deviation = value - statistics.mean;
    sum_squared_deviations += deviation * deviation;
  }
  statistics.variance = values.size() > 1
                            ? sum_squared_deviations / static_cast<double>(values.size() - 1)
                            : 0.0;
  statistics.standard_deviation = std::sqrt(statistics.variance);
  return statistics;
}

double percentile(const std::vector<double> &values, double p) {
  if (values.empty()) {
    throw std::invalid_argument("uq: at least one value is required");
  }
  if (!std::isfinite(p) || p < 0.0 || p > 100.0) {
    throw std::invalid_argument("uq: a percentile must lie in [0, 100]");
  }
  for (const double value : values) {
    require_finite(value, "every percentile input");
  }

  std::vector<double> sorted = values;
  std::sort(sorted.begin(), sorted.end());
  const double rank = static_cast<double>(sorted.size() - 1) * p / 100.0;
  const auto lower = static_cast<std::size_t>(std::floor(rank));
  if (lower + 1 >= sorted.size()) {
    return sorted.back();
  }
  const double fraction = rank - static_cast<double>(lower);
  return sorted[lower] + fraction * (sorted[lower + 1] - sorted[lower]);
}

ConfidenceInterval mean_confidence_interval(const std::vector<double> &values, double confidence) {
  if (!std::isfinite(confidence) || confidence <= 0.0 || confidence >= 1.0) {
    throw std::invalid_argument("uq: the confidence level must lie in (0, 1)");
  }
  if (values.size() < 2) {
    throw std::invalid_argument("uq: a confidence interval needs at least two values");
  }
  const SampleStatistics statistics = summarize(values);
  const double degrees_of_freedom = static_cast<double>(values.size() - 1);
  const double probability = 0.5 * (1.0 + confidence);
  const double t = student_t_quantile(probability, degrees_of_freedom);
  const double half_width =
      t * statistics.standard_deviation / std::sqrt(static_cast<double>(values.size()));
  return {statistics.mean - half_width, statistics.mean + half_width, confidence};
}

SobolResult sobol_indices(const std::vector<Distribution> &marginals, const Model &model,
                          const SobolOptions &options) {
  if (!model) {
    throw std::invalid_argument("uq: the model callback must not be empty");
  }
  validate_marginals(marginals);
  if (options.base_samples < 2) {
    throw std::invalid_argument("uq: the Sobol estimator needs at least two base samples");
  }

  const std::size_t dimension = marginals.size();
  const std::size_t n = options.base_samples;
  Rng rng(options.seed);
  const std::vector<std::vector<double>> matrix_a = latin_hypercube_with_rng(marginals, n, rng);
  const std::vector<std::vector<double>> matrix_b = latin_hypercube_with_rng(marginals, n, rng);

  std::vector<double> y_a(n);
  std::vector<double> y_b(n);
  double sum = 0.0;
  double sum_squares = 0.0;
  std::size_t evaluations = 0;
  const auto accumulate = [&](double y) {
    sum += y;
    sum_squares += y * y;
    ++evaluations;
  };
  for (std::size_t k = 0; k < n; ++k) {
    y_a[k] = evaluate(model, matrix_a[k]);
    y_b[k] = evaluate(model, matrix_b[k]);
    accumulate(y_a[k]);
    accumulate(y_b[k]);
  }

  // Raw estimator sums per input; the variance they are divided by is only
  // known once every AB_i matrix has been evaluated.
  std::vector<double> first_order_sums(dimension, 0.0);
  std::vector<double> total_sums(dimension, 0.0);
  for (std::size_t i = 0; i < dimension; ++i) {
    for (std::size_t k = 0; k < n; ++k) {
      std::vector<double> row = matrix_a[k];
      row[i] = matrix_b[k][i];
      const double y_ab = evaluate(model, row);
      accumulate(y_ab);
      first_order_sums[i] += y_b[k] * (y_ab - y_a[k]);
      const double difference = y_a[k] - y_ab;
      total_sums[i] += difference * difference;
    }
  }

  // Pooled unbiased variance of every model evaluation, as recommended by
  // Saltelli et al. (2010).
  const double denominator = static_cast<double>(evaluations);
  const double variance = (sum_squares - sum * sum / denominator) / (denominator - 1.0);
  if (!(variance > 0.0)) {
    throw std::runtime_error(
        "uq: the model output has zero variance; Sobol indices are undefined");
  }

  SobolResult result;
  result.variance = variance;
  result.first_order.reserve(dimension);
  result.total.reserve(dimension);
  for (std::size_t i = 0; i < dimension; ++i) {
    result.first_order.push_back(first_order_sums[i] / static_cast<double>(n) / variance);
    result.total.push_back(total_sums[i] / (2.0 * static_cast<double>(n)) / variance);
  }
  return result;
}

} // namespace fem::uq
