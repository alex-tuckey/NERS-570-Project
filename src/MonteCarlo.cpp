#include "montecarlo/MonteCarlo.hpp"
#include "crackgrowth/TimeIntegrator.hpp"
#include "crackgrowth/MaterialProperties.hpp"
#include "crackgrowth/ParisCrackModel.hpp"

#include <fstream>

namespace montecarlo {

    MonteCarlo::MonteCarlo(Sampler& sampler,
                           crackgrowth::TimeIntegrator& integrator,
                           std::size_t num_iterations,
                           double aCrit,
                           double dN)
        : sampler(sampler),
          integrator(integrator),
          num_iterations(num_iterations),
          aCrit(aCrit),
          dN(dN)
    {
    }

    // Welford's online algorithm for calculating mean and variance
    void MonteCarlo::calculate_statistics(double Nf, std::size_t n) {

        double delta = Nf - Nf_mean;
        
        Nf_mean += delta / static_cast<double>(n);

        M2 += delta * (Nf - Nf_mean);
    }

    void MonteCarlo::serialMC() {

        // Reset statistics
        Nf_mean = 0.0;
        Nf_std = 0.0;
        M2 = 0.0;

        for (std::size_t i = 1; i <= num_iterations; ++i) {

            // Generate random parameters
            Sample s = sampler.sample();

            // Construct crack-growth model using sampled parameters
            crackgrowth::MaterialProperties props;
            props.C = s.C;
            props.m = s.m;
            props.Y = 1.0; // geometry factor (assumed constant)
            props.deltaSigma = s.dS;
            props.a0 = s.a0;
            props.aCrit = aCrit;
            crackgrowth::ParisCrackModel model(props);

            // Reset integrator history
            integrator.reset();

            // Integrate until critical crack length is reached
            crackgrowth::SolveResult result = integrator.solveToCritical(model, s.a0, aCrit, dN);

            // Update statistics
            MonteCarlo::calculate_statistics(result.cyclesToFailure, i);

            // Store individual Nf samples for further analysis
            Nf_samples.push_back(result.cyclesToFailure);
        }

        Nf_std = std::sqrt(M2 / static_cast<double>(num_iterations - 1));

        // Write Nf samples to a file for further analysis
        std::ofstream outfile("../plotting/Nf_samples_" + integrator.name() + ".txt");
        for (double Nf : Nf_samples){
            outfile << Nf << '\n';
        }
        outfile.close();

    }

}