#include "montecarlo/sampler.hpp"

#include <cmath>

namespace montecarlo {

    Sampler::Sampler(unsigned int seed)
        : _generator(seed),
          _dist_a0(std::log(100e-6), 0.35),
          _dist_m(3.0, 0.1),
          _noise_C(0.0, 0.1),
          _dist_dS(350.0, 17.5)
    {
    }

    Sample Sampler::sample() {

        Sample result;

        result.a0 = _dist_a0(_generator);
        result.m = _dist_m(_generator);
        result.C = pow(10, (-6.843 - 1.253 * result.m + _noise_C(_generator)) );
        result.dS = _dist_dS(_generator);

        return result;
    }

}