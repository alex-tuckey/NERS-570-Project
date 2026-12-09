#ifndef MONTECARLO_SAMPLER_HPP
#define MONTECARLO_SAMPLER_HPP

#include <random>

namespace montecarlo {

    struct Sample {
        double a0; // starting crack size a0 is the largest pore size [m]
        double C;
        double m;
        double dS; // stress range [MPa]
    };

    class Sampler {

        private:

            std::mt19937 _generator;

            std::lognormal_distribution<double> _dist_a0;
            std::normal_distribution<double> _dist_m;
            std::normal_distribution<double> _noise_C;
            std::normal_distribution<double> _dist_dS;

        public:

            // constructor
            Sampler(unsigned int seed);

            Sample sample();

    };
}

#endif // MONTECARLO_SAMPLER_HPP