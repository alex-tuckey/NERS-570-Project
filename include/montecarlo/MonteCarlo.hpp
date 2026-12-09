#ifndef MONTECARLO_MONTECARLO_HPP
#define MONTECARLO_MONTECARLO_HPP

#include "montecarlo/sampler.hpp"
#include "crackgrowth/TimeIntegrator.hpp"

#include <cstddef>
#include <vector>

namespace montecarlo {

class MonteCarlo {

    private:

        crackgrowth::TimeIntegrator& _integrator;

        // Fixed crack-growth parameters
        double _aCrit;
        double _dN;

        size_t _n_samples;
        unsigned int _seed;

        // Monte Carlo statistics
        double _Nf_mean = 0.0;
        double _Nf_std = 0.0;

        // Store all samples for plotting or further analysis
        std::vector<double> _Nf_samples; 

        // Internal accumulator for Welford's algorithm
        double _M2 = 0.0;

        void calculate_statistics(double Nf, std::size_t n);
        void save_results(const std::string& filename);

    public:

        // constructor
        MonteCarlo(crackgrowth::TimeIntegrator& integrator,
                   double aCrit,
                   double dN,
                   size_t n_samples,
                   unsigned int seed);

        void serialMC();
        void parallelMC(int n_threads, bool write_output = true);

        void set_n_samples(size_t n_samples) { _n_samples = n_samples; }
        double get_mean() const { return _Nf_mean; }
        double get_std() const { return _Nf_std; }
    };

}

#endif // MONTECARLO_MONTECARLO_HPP
