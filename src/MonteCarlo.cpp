#include "montecarlo/MonteCarlo.hpp"
#include "crackgrowth/TimeIntegrator.hpp"
#include "crackgrowth/IntegratorFactory.hpp"
#include "crackgrowth/MaterialProperties.hpp"
#include "crackgrowth/ParisCrackModel.hpp"

#include <omp.h>
#include <fstream>
#include <filesystem>

std::filesystem::path outdir =
    std::filesystem::path(PROJECT_SOURCE_DIR) / "plotting/";


namespace montecarlo {

    MonteCarlo::MonteCarlo(crackgrowth::TimeIntegrator& integrator,
                           double aCrit,
                           double dN,
                           std::size_t n_samples,
                           unsigned int seed)
        : _integrator(integrator),
          _aCrit(aCrit),
          _dN(dN),
          _n_samples(n_samples),
          _seed(seed)

    {
    }

    // Welford's online algorithm for calculating mean and variance
    void MonteCarlo::calculate_statistics(double Nf, std::size_t n) {
        double delta = Nf - _Nf_mean;
        _Nf_mean += delta / static_cast<double>(n);
        _M2 += delta * (Nf - _Nf_mean);
    }

    void MonteCarlo::save_results(const std::string& filename) {
        std::filesystem::path filepath(filename);
        std::filesystem::create_directories(filepath.parent_path());

        std::ofstream outfile(filename);
        if (!outfile.is_open()) {
            throw std::runtime_error("Failed to open file for writing: " + filename);
        }

        for (const auto& Nf : _Nf_samples) {
            outfile << Nf << "\n";
        }
        outfile.close();
    }

    void MonteCarlo::serialMC() {

        // Reset statistics
        _Nf_mean = 0.0;
        _Nf_std = 0.0;
        _M2 = 0.0;

        for (std::size_t si = 1; si <= _n_samples; ++si) {

            // each iteration gets a unique seed for reproducibility once parallelized
            unsigned int seed_si = _seed + static_cast<unsigned int>(si);

            montecarlo::Sampler sampler(seed_si);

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
            _integrator.reset();

            // Integrate until critical crack length is reached
            crackgrowth::SolveResult result = 
                        _integrator.solveToCritical(model, s.a0, _aCrit, _dN);

            // Update statistics
            MonteCarlo::calculate_statistics(result.cyclesToFailure, si);

            // Store individual Nf samples for further analysis
            _Nf_samples.push_back(result.cyclesToFailure);
        }

        // Calculate standard deviation using Welford's algorithm
        _Nf_std = std::sqrt(_M2 / static_cast<double>(_n_samples - 1));

        // Write Nf samples to a file for further analysis
        save_results( (outdir / ("B1." + _integrator.name())).string() );
    }

    void MonteCarlo::parallelMC(int n_threads, bool write_output) {

        // Reset statistics
        _Nf_mean = 0.0;
        _Nf_std = 0.0;
        _M2 = 0.0;

        // Allocate space for all Monte Carlo results
        _Nf_samples.resize(_n_samples);

        omp_set_num_threads(n_threads);

        #pragma omp parallel 
        {
            // different integrator instances for each thread to avoid race conditions
            auto integrator_ptr = crackgrowth::makeIntegrator(_integrator.name());
            crackgrowth::TimeIntegrator& integrator_ref = *integrator_ptr;

            #pragma omp for
            for (std::size_t si = 1; si <= _n_samples; ++si) {

                // each iteration gets the same seed as serial exectution
                unsigned int seed_si = _seed + static_cast<unsigned int>(si);

                montecarlo::Sampler sampler(seed_si);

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
                crackgrowth::SolveResult result = 
                            integrator_ref.solveToCritical(model, s.a0, _aCrit, _dN);

                // Store individual Nf samples for further analysis
                // Race condition avoided here because each thread corresponds to a unique si
                _Nf_samples[si - 1] = result.cyclesToFailure;
            }

        } // end parallel

        // Calculate mean and standard deviation using Welford's algorithm
        for (std::size_t si = 0; si < _n_samples; ++si) {
            calculate_statistics(_Nf_samples[si], si + 1);
        }
        _Nf_std = std::sqrt(_M2 / static_cast<double>(_n_samples - 1));

        // Write Nf samples to a file for further analysis if not benchmarking
        if (write_output) {
            save_results( (outdir / ("B2_threads=" + std::to_string(n_threads)
                           + "." + _integrator.name())).string() );
        }

    }

}