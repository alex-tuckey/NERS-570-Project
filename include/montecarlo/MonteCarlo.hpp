#ifndef MONTECARLO_MONTECARLO_HPP
#define MONTECARLO_MONTECARLO_HPP

#include "montecarlo/sampler.hpp"
#include "crackgrowth/TimeIntegrator.hpp"

#include <cstddef>
#include <vector>

namespace montecarlo {

class MonteCarlo {

    private:

        Sampler& _sampler;
        crackgrowth::TimeIntegrator& _integrator;

        std::size_t _num_iterations;

        // Fixed crack-growth parameters
        double _aCrit;
        double _dN;

        // Monte Carlo statistics
        double _Nf_mean = 0.0;
        double _Nf_std = 0.0;

        // Store all samples for plotting or further analysis
        std::vector<double> _Nf_samples; 

        // Internal accumulator for Welford's algorithm
        double _M2 = 0.0;

        void calculate_statistics(double Nf, std::size_t n);

    public:

        // constructor
        MonteCarlo(Sampler& sampler,
                   crackgrowth::TimeIntegrator& integrator,
                   std::size_t num_iterations,
                   double aCrit,
                   double dN);

        void serialMC();
        void parallelMC();

        double get_mean() const { return _Nf_mean; }
        double get_std() const { return _Nf_std; }
    };

}

#endif
