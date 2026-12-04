#include "montecarlo/sampler.hpp"

#include <cmath>

namespace montecarlo {

    Sampler::Sampler(unsigned int seed)
        : generator(seed),
          dist_a0(std::log(100e-6), 0.35),
          dist_m(3.0, 0.1),
          noise_C(0.0, 0.1),
          dist_dS(350.0, 17.5)
    {
    }

    Sample Sampler::sample() {

        Sample result;

        result.a0 = dist_a0(generator);
        result.m = dist_m(generator);
        result.C = pow(10, (-6.843 - 1.253 * result.m + noise_C(generator)) );
        result.dS = dist_dS(generator);

        return result;
    }

}