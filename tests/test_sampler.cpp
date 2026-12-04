#include "montecarlo/sampler.hpp"
#include "test_framework.hpp"

#include <cmath>
#include <vector>
#include <numeric>

struct Statistics {
    double mean;
    double stddev;
};

// Calculate sample mean and standard deviation
Statistics calculate_statistics(const std::vector<double>& values) {

    const std::size_t N = values.size();

    const double mean = 
        std::accumulate(values.begin(), values.end(), 0.0) / static_cast<double>(N);

    double variance = 0.0;

    for (double x : values) {
        variance += std::pow(x - mean, 2);
    }

    variance /= (static_cast<double>(N) - 1);

    return {mean, std::sqrt(variance)};
}


void test_sampler_statistics() {

    constexpr unsigned int seed = 12345;
    constexpr std::size_t N = 1000000;

    montecarlo::Sampler sampler(seed);

    std::vector<double> a0, m, C, dS;

    // Generate samples
    for (std::size_t i=0; i<N; ++i) {

        montecarlo::Sample s = sampler.sample();

        a0.push_back(s.a0);
        m.push_back(s.m);
        C.push_back(s.C);
        dS.push_back(s.dS);
    }

    // Calculate sample statistics
    Statistics stats_a0 = calculate_statistics(a0);
    Statistics stats_m  = calculate_statistics(m);
    Statistics stats_C  = calculate_statistics(C);
    Statistics stats_dS = calculate_statistics(dS);


    // --------------------------------------------------
    // Expected theoretical values
    // --------------------------------------------------

    // a0: Lognormal distribution
    const double mu_a0 = std::log(100e-6);
    const double sigma_a0 = 0.35;

    const double mean_a0 = std::exp(mu_a0 + sigma_a0*sigma_a0/2);
    const double std_a0 = std::sqrt( (std::exp(sigma_a0*sigma_a0) - 1) *
                                      std::exp(2*mu_a0 + sigma_a0*sigma_a0) );


    // m: Normal distribution
    const double mean_m = 3.0;
    const double std_m = 0.1;


    // dS: Normal distribution
    const double mean_dS = 350.0;
    const double std_dS = 17.5;

    /*
     * C: Nonlinear function of m and Gaussian noise
     *
     * C = 10^(-6.843 - 1.253*m + noise_C)
     *   = f(m,eps)
     *
     * where eps ~ N(0, 0.1), and
     *
     * f(m,eps) = A * exp(j*eps) * exp(-k*m)
     * A = 10^(-6.843)
     * j = ln(10)
     * k = 1.253 * ln(10)
     *
     * ------------------------------------------------------------------
     * Mean
     * ------------------------------------------------------------------
     *
     * E[C] = E[f(m,eps)]
     *
     * E[f(m,eps)] = A * E[exp(j*eps)] * E[exp(-k*m)]
     *
     * Using the moment-generating function of a normal distribution:
     *
     * M_X(t) = E[exp(t*X)]
     *        = exp(mu*t + 0.5*sigma^2*t^2)
     *
     * for X ~ N(mu, sigma), we obtain:
     *
     * E[C] = A * exp(0.5*j^2*std_eps^2) * exp(-k*mean_m + 0.5*k^2*std_m^2)
     *
     * ------------------------------------------------------------------
     * Variance
     * ------------------------------------------------------------------
     *
     * Var[C] = Var[f(m,eps)]
     *
     * Var[f(m,eps)] = E[f(m,eps)^2] - E[f(m,eps)]^2
     * 
     * where independence of m and epsilon gives:
     *
     * E[f(m,eps)^2] = A^2 * E[exp(2*j*eps)] * E[exp(-2*k*m)]
     *
     * We already evaluated E[f(m,eps)] above, and we can evaluate E[f(m,eps)^2] 
     * using the same moment-generating function, with t = 2*j and t = -2*k.
     *
     * Therefore:
     *
     * Var[C] = A^2 * exp(2*j^2*std_eps^2) * exp(-2*k*mean_m + 2*k^2*std_m^2) - E[C]^2 
     *
     * Finally:
     *
     * std_C = sqrt(Var[C])
     */
    const double std_noise = 0.1;

    const double A = std::pow(10.0, -6.843);
    const double j = std::log(10.0);
    const double k = 1.253 * std::log(10.0);

    const double mean_C = A * std::exp(0.5*j*j*std_noise*std_noise) 
                            * std::exp(-k*mean_m + 0.5*k*k*std_m*std_m);

    const double variance_C =
        A*A * std::exp(2*j*j*std_noise*std_noise) * std::exp(-2*k*mean_m + 2*k*k*std_m*std_m)
        - mean_C*mean_C;

    const double std_C = std::sqrt(variance_C);


    // --------------------------------------------------
    // Check sample means
    // --------------------------------------------------

    constexpr double threshold = 5.0;

    CHECK_NEAR(stats_a0.mean, mean_a0, threshold * std_a0 / std::sqrt(N));
    CHECK_NEAR(stats_m.mean, mean_m, threshold * std_m / std::sqrt(N));
    CHECK_NEAR(stats_C.mean, mean_C, threshold * std_C / std::sqrt(N));
    CHECK_NEAR(stats_dS.mean, mean_dS, threshold * std_dS / std::sqrt(N));


    // --------------------------------------------------
    // Check sample standard deviations
    // --------------------------------------------------

    constexpr double relative_tolerance = 0.01;

    CHECK_REL(stats_a0.stddev, std_a0, relative_tolerance);
    CHECK_REL(stats_m.stddev, std_m, relative_tolerance);
    CHECK_REL(stats_C.stddev, std_C, relative_tolerance);
    CHECK_REL(stats_dS.stddev, std_dS, relative_tolerance);
}


int main() {

    RUN_TEST(test_sampler_statistics);

    return test::summary("Sampler tests");
}