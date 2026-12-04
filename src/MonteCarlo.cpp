#include "montecarlo/MonteCarlo.hpp"
#include "crackgrowth/TimeIntegrator.hpp"
#include "crackgrowth/MaterialProperties.hpp"
#include "crackgrowth/ParisCrackModel.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif
#include <fstream>


namespace montecarlo {

    MonteCarlo::MonteCarlo(Sampler& sampler,
                           crackgrowth::TimeIntegrator& integrator,
                           std::size_t num_iterations,
                           double aCrit,
                           double dN)
        : _sampler(sampler),
          _integrator(integrator),
          _num_iterations(num_iterations),
          _aCrit(aCrit),
          _dN(dN)
    {
    }

    // Welford's online algorithm for calculating mean and variance
    void MonteCarlo::calculate_statistics(double Nf, std::size_t n) {

        double delta = Nf - _Nf_mean;
        
        _Nf_mean += delta / static_cast<double>(n);

        _M2 += delta * (Nf - _Nf_mean);
    }

    void MonteCarlo::serialMC() {

        // Reset statistics
        _Nf_mean = 0.0;
        _Nf_std = 0.0;
        _M2 = 0.0;

        for (std::size_t i = 1; i <= _num_iterations; ++i) {

            // Generate random parameters
            Sample s = _sampler.sample();

            // Construct crack-growth model using sampled parameters
            crackgrowth::MaterialProperties props;
            props.C = s.C;
            props.m = s.m;
            props.Y = 1.0; // geometry factor (assumed constant)
            props.deltaSigma = s.dS;
            props.a0 = s.a0;
            props.aCrit = _aCrit;
            crackgrowth::ParisCrackModel model(props);

            // Reset integrator history
            _integrator.reset();

            // Integrate until critical crack length is reached
            crackgrowth::SolveResult result = _integrator.solveToCritical(model, s.a0, _aCrit, _dN);

            // Update statistics
            MonteCarlo::calculate_statistics(result.cyclesToFailure, i);

            // Store individual Nf samples for further analysis
            _Nf_samples.push_back(result.cyclesToFailure);
        }

        _Nf_std = std::sqrt(_M2 / static_cast<double>(_num_iterations - 1));

        // Write Nf samples to a file for further analysis
        std::ofstream outfile("../plotting/serial/Nf_samples_" + _integrator.name() + ".txt");
        for (double Nf : _Nf_samples){
            outfile << Nf << '\n';
        }
        outfile.close();

    }

    void MonteCarlo::parallelMC() {

        // Reset statistics
        _Nf_mean = 0.0;
        _Nf_std = 0.0;
        _M2 = 0.0;

        // Allocate space for all Monte Carlo results
        _Nf_samples.resize(_num_iterations);

        #ifdef _OPENMP
        #pragma omp parallel {

            // different seeds for each thread to ensure independent random samples
            int thread_id = omp_get_thread_num();
            unsigned int seed = 12345 + thread_id;
            montecarlo::Sampler sampler(seed);

            // different integrator instances for each thread to avoid race conditions
            auto integrator_ptr = crackgrowth::makeIntegrator(_integrator.name());
            crackgrowth::TimeIntegrator& integrator_ref = *integrator_ptr;

            #pragma omp for
            for (std::size_t i = 1; i <= _num_iterations; ++i) {

                // Generate random parameters
                Sample s = sampler.sample();

                // Construct crack-growth model using sampled parameters
                crackgrowth::MaterialProperties props;
                props.C = s.C;
                props.m = s.m;
                props.Y = 1.0; // geometry factor (assumed constant)
                props.deltaSigma = s.dS;
                props.a0 = s.a0;
                props.aCrit = _aCrit;
                crackgrowth::ParisCrackModel model(props);

                // Reset integrator history
                integrator_ref.reset();

                // Integrate until critical crack length is reached
                crackgrowth::SolveResult result = integrator_ref.solveToCritical(model, s.a0, _aCrit, _dN);

                // Store individual Nf samples for further analysis
                // Note that a race condition is avoided here because each thread corresponds to a unique index i
                _Nf_samples[i - 1] = result.cyclesToFailure;
            }

        }
        #endif

        // Calculate mean and standard deviation using Welford's algorithm
        for (std::size_t i = 0; i < _Nf_samples.size(); ++i) {
            calculate_statistics(_Nf_samples[i], i + 1);
        }
        _Nf_std = std::sqrt(_M2 / static_cast<double>(_num_iterations - 1));

        // Write Nf samples to a file for further analysis
        std::ofstream outfile("../plotting/parallel/Nf_samples_" + _integrator.name() + ".txt");
        for (double Nf : _Nf_samples){
            outfile << Nf << '\n';
        }
        outfile.close();
    }

}