#include <fem/uq/uncertainty.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace uq = fem::uq;

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

void check_close(double actual, double expected, double tolerance, const char *what) {
  if (!(std::abs(actual - expected) <= tolerance)) {
    std::cerr << "FAIL: " << what << " (expected " << expected << ", got " << actual
              << ", tolerance " << tolerance << ")\n";
    ++failures;
  }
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

/// Ishigami function f(x) = sin(x1) + a sin^2(x2) + b x3^4 sin(x1).
double ishigami(const std::vector<double> &x, double a = 7.0, double b = 0.1) {
  return std::sin(x[0]) + a * std::sin(x[1]) * std::sin(x[1]) +
         b * std::pow(x[2], 4.0) * std::sin(x[0]);
}

std::vector<uq::Distribution> unit_marginals() {
  return {uq::Distribution::uniform(0.0, 1.0), uq::Distribution::normal(0.0, 1.0),
          uq::Distribution::lognormal(0.0, 0.5)};
}

} // namespace

int main() {
  // --- distributions ------------------------------------------------------
  const uq::Distribution standard_normal = uq::Distribution::normal(0.0, 1.0);
  check_close(standard_normal.quantile(0.5), 0.0, 1e-12, "the normal median is the mean");
  check_close(standard_normal.quantile(0.975), 1.9599639845400534, 1e-9,
              "the normal 97.5% quantile is 1.96");
  check_close(standard_normal.quantile(0.025), -1.9599639845400534, 1e-9,
              "the normal quantile is symmetric");
  check_close(standard_normal.quantile(0.8413447460685429), 1.0, 1e-9,
              "the normal quantile inverts the CDF");
  check(std::isinf(standard_normal.quantile(1.0)), "the normal upper endpoint is +infinity");
  check_close(uq::Distribution::normal(2.0, 3.0).quantile(0.975), 7.87989195362016, 1e-9,
              "a normal mean and deviation scale the quantile");

  const uq::Distribution uniform = uq::Distribution::uniform(-2.0, 4.0);
  check_close(uniform.quantile(0.0), -2.0, 0.0, "the uniform lower endpoint is the bound");
  check_close(uniform.quantile(0.5), 1.0, 1e-15, "the uniform median is the midpoint");
  check_close(uniform.quantile(1.0), 4.0, 0.0, "the uniform upper endpoint is the bound");

  const uq::Distribution lognormal = uq::Distribution::lognormal(0.0, 1.0);
  check_close(lognormal.quantile(0.5), 1.0, 1e-12, "the lognormal median is exp(log-mean)");
  check_close(lognormal.quantile(0.9772498680518208), std::exp(2.0), 1e-9,
              "the lognormal quantile exponentiates the normal one");

  uq::Rng rng(1234);
  for (int i = 0; i < 100; ++i) {
    const double u = uniform.sample(rng);
    check(u >= -2.0 && u <= 4.0, "a uniform sample stays inside its bounds");
    check(std::isfinite(standard_normal.sample(rng)), "a normal sample is finite");
    check(lognormal.sample(rng) > 0.0, "a lognormal sample is positive");
  }

  check_throws([] { (void)uq::Distribution::uniform(1.0, 1.0); },
               "an empty uniform range is rejected");
  check_throws([] { (void)uq::Distribution::uniform(2.0, 1.0); },
               "an inverted uniform range is rejected");
  check_throws([] { (void)uq::Distribution::normal(0.0, 0.0); },
               "a zero normal standard deviation is rejected");
  check_throws([] { (void)uq::Distribution::normal(0.0, -1.0); },
               "a negative normal standard deviation is rejected");
  check_throws([] { (void)uq::Distribution::lognormal(0.0, -1.0); },
               "a negative lognormal log-standard deviation is rejected");
  check_throws([] { (void)uq::Distribution::normal(std::nan(""), 1.0); },
               "a NaN distribution parameter is rejected");
  check_throws([&] { (void)uniform.quantile(-0.1); }, "a probability below 0 is rejected");
  check_throws([&] { (void)uniform.quantile(1.1); }, "a probability above 1 is rejected");
  check_throws([&] { (void)uniform.quantile(std::nan("")); }, "a NaN probability is rejected");

  // --- sampling -----------------------------------------------------------
  const std::vector<uq::Distribution> marginals = unit_marginals();
  const auto monte_carlo = uq::sample_monte_carlo(marginals, 64, 7);
  check(monte_carlo == uq::sample_monte_carlo(marginals, 64, 7),
        "the same seed reproduces the Monte Carlo samples");
  check(monte_carlo != uq::sample_monte_carlo(marginals, 64, 8),
        "a different seed changes the Monte Carlo samples");
  check(monte_carlo.size() == 64 && monte_carlo.front().size() == 3,
        "Monte Carlo keeps the requested shape");

  // Latin hypercube stratification: every stratum of every dimension holds
  // exactly one sample.
  const std::size_t strata_count = 20;
  const auto latin = uq::sample_latin_hypercube({uq::Distribution::uniform(0.0, 1.0),
                                                uq::Distribution::uniform(0.0, 1.0)},
                                               strata_count, 42);
  for (std::size_t j = 0; j < 2; ++j) {
    std::vector<int> hits(strata_count, 0);
    for (const auto &row : latin) {
      const auto stratum =
          std::min(strata_count - 1, static_cast<std::size_t>(row[j] * strata_count));
      ++hits[stratum];
    }
    check(std::all_of(hits.begin(), hits.end(), [](int hit) { return hit == 1; }),
          "each Latin hypercube stratum holds exactly one sample");
  }
  check(latin == uq::sample_latin_hypercube({uq::Distribution::uniform(0.0, 1.0),
                                            uq::Distribution::uniform(0.0, 1.0)},
                                           strata_count, 42),
        "the same seed reproduces the Latin hypercube samples");

  check_throws([] { (void)uq::sample_monte_carlo({}, 4, 1); },
               "Monte Carlo without marginals is rejected");
  check_throws([&] { (void)uq::sample_monte_carlo(marginals, 0, 1); },
               "a zero Monte Carlo count is rejected");
  check_throws([&] { (void)uq::sample_latin_hypercube(marginals, 0, 1); },
               "a zero Latin hypercube count is rejected");

  // --- statistics ---------------------------------------------------------
  const std::vector<double> values{2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0};
  const uq::SampleStatistics statistics = uq::summarize(values);
  check(statistics.count == values.size(), "the statistics count the values");
  check_close(statistics.mean, 5.0, 1e-15, "the mean of 2,4,4,4,5,5,7,9 is 5");
  check_close(statistics.variance, 32.0 / 7.0, 1e-15, "the variance uses the n-1 denominator");
  check_close(statistics.standard_deviation, std::sqrt(32.0 / 7.0), 1e-15,
              "the standard deviation is the square root of the variance");
  check_close(statistics.minimum, 2.0, 0.0, "the minimum is reported");
  check_close(statistics.maximum, 9.0, 0.0, "the maximum is reported");
  check_close(uq::summarize({3.0}).variance, 0.0, 0.0, "a single value has no spread");

  const std::vector<double> ordered{1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0};
  check_close(uq::percentile(ordered, 0.0), 1.0, 0.0, "the 0th percentile is the minimum");
  check_close(uq::percentile(ordered, 25.0), 3.25, 1e-15,
              "the 25th percentile interpolates linearly");
  check_close(uq::percentile(ordered, 50.0), 5.5, 1e-15, "the median of 1..10 is 5.5");
  check_close(uq::percentile(ordered, 100.0), 10.0, 0.0, "the 100th percentile is the maximum");
  check_close(uq::percentile({7.0}, 42.0), 7.0, 0.0, "a single value is every percentile");

  const uq::ConfidenceInterval ci95 = uq::mean_confidence_interval(values);
  check_close(ci95.lower, 3.2125120817637898, 1e-9, "the 95% interval lower bound");
  check_close(ci95.upper, 6.78748791823621, 1e-9, "the 95% interval upper bound");
  check_close(ci95.confidence, 0.95, 0.0, "the interval reports its confidence level");
  const uq::ConfidenceInterval ci90 = uq::mean_confidence_interval(values, 0.90);
  check_close(ci90.lower, 3.5678331919050112, 1e-9, "the 90% interval lower bound");
  check_close(ci90.upper, 6.432166808094989, 1e-9, "the 90% interval upper bound");
  check(ci90.upper - ci90.lower < ci95.upper - ci95.lower,
        "a lower confidence level gives a tighter interval");

  check_throws([] { (void)uq::summarize({}); }, "an empty sample has no statistics");
  check_throws([] {
    (void)uq::summarize({1.0, std::numeric_limits<double>::infinity()});
  }, "a non-finite value is rejected by summarize");
  check_throws([&] { (void)uq::percentile(ordered, -1.0); },
               "a percentile below 0 is rejected");
  check_throws([&] { (void)uq::percentile(ordered, 101.0); },
               "a percentile above 100 is rejected");
  check_throws([&] { (void)uq::mean_confidence_interval({1.0}); },
               "a confidence interval needs two values");
  check_throws([&] { (void)uq::mean_confidence_interval(values, 0.0); },
               "a zero confidence level is rejected");
  check_throws([&] { (void)uq::mean_confidence_interval(values, 1.0); },
               "a unit confidence level is rejected");

  // --- Sobol indices on the Ishigami function ------------------------------
  // Analytic indices for a = 7, b = 0.1 and xi ~ Uniform(-pi, pi)
  // (Ishigami & Homma 1990): S1 = 0.3139, S2 = 0.4424, S3 = 0,
  // ST1 = 0.5576, ST2 = 0.4424, ST3 = 0.2439.
  const std::vector<uq::Distribution> ishigami_inputs = {
      uq::Distribution::uniform(-std::numbers::pi, std::numbers::pi),
      uq::Distribution::uniform(-std::numbers::pi, std::numbers::pi),
      uq::Distribution::uniform(-std::numbers::pi, std::numbers::pi)};
  const uq::Model ishigami_model = [](const std::vector<double> &x) { return ishigami(x); };

  uq::SobolOptions sobol_options;
  sobol_options.base_samples = 1 << 15;
  sobol_options.seed = 2024;
  const uq::SobolResult sobol = uq::sobol_indices(ishigami_inputs, ishigami_model, sobol_options);

  // Monte Carlo tolerance: the Saltelli estimators converge as O(1/sqrt(N)).
  // With N = 32768 base samples the standard error is about 0.005, so 0.02 is
  // a four-sigma guard that keeps the test stable while still failing on a
  // wrong estimator.
  constexpr double sobol_tolerance = 0.02;
  check_close(sobol.first_order[0], 0.3139, sobol_tolerance, "Ishigami S1");
  check_close(sobol.first_order[1], 0.4424, sobol_tolerance, "Ishigami S2");
  check_close(sobol.first_order[2], 0.0, sobol_tolerance, "Ishigami S3");
  check_close(sobol.total[0], 0.5576, sobol_tolerance, "Ishigami ST1");
  check_close(sobol.total[1], 0.4424, sobol_tolerance, "Ishigami ST2");
  check_close(sobol.total[2], 0.2439, sobol_tolerance, "Ishigami ST3");
  check(sobol.variance > 0.0, "the Sobol variance estimate is positive");
  check(sobol.first_order[0] + sobol.first_order[1] + sobol.first_order[2] <=
            1.0 + sobol_tolerance,
        "the first-order indices sum to at most 1");

  const uq::SobolResult repeated =
      uq::sobol_indices(ishigami_inputs, ishigami_model, sobol_options);
  check(repeated.first_order == sobol.first_order && repeated.total == sobol.total,
        "the same seed reproduces the Sobol indices");

  const uq::SobolOptions too_few_samples = [] {
    uq::SobolOptions options;
    options.base_samples = 1;
    return options;
  }();
  check_throws([&] { (void)uq::sobol_indices({}, ishigami_model, sobol_options); },
               "Sobol without marginals is rejected");
  check_throws([&] { (void)uq::sobol_indices(ishigami_inputs, uq::Model{}, sobol_options); },
               "Sobol with an empty model is rejected");
  check_throws(
      [&] { (void)uq::sobol_indices(ishigami_inputs, ishigami_model, too_few_samples); },
      "Sobol with one base sample is rejected");
  const uq::Model constant_model = [](const std::vector<double> &) { return 3.0; };
  check_throws([&] { (void)uq::sobol_indices(ishigami_inputs, constant_model, sobol_options); },
               "a constant model has no Sobol indices");
  const uq::Model non_finite_model = [](const std::vector<double> &) {
    return std::numeric_limits<double>::quiet_NaN();
  };
  check_throws(
      [&] { (void)uq::sobol_indices(ishigami_inputs, non_finite_model, sobol_options); },
      "a non-finite model output is rejected");

  return failures == 0 ? 0 : 1;
}
