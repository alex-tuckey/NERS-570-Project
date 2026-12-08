// Task B2: Parallel Monte Carlo and scaling study
//
// Usage:
//   parallel_study [outdir]           write output to outdir (default ".")
//

#include "montecarlo/sampler.hpp"
#include "montecarlo/MonteCarlo.hpp"
#include "crackgrowth/IntegratorFactory.hpp"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <chrono>



constexpr unsigned int seed = 12345;
size_t samples = 100000; 
double aCrit = 2.0e-3; // [mm]
double dN = 100; 



void strong_scaling(const std::string& outdir) {

    for (const auto& name : crackgrowth::availableIntegrators()) {

        auto integrator_ptr = crackgrowth::makeIntegrator(name);
        crackgrowth::TimeIntegrator& integrator_ref = *integrator_ptr;

        montecarlo::MonteCarlo mc(
            integrator_ref,  
            aCrit, 
            dN,
            samples,
            seed
        );

        std::ofstream outfile(outdir + "/B2_strong_scaling." + name);
        outfile << std::right 
                << std::setw(10) << "Threads" 
                << std::setw(20) << "Time (ms)" << std::endl;

        for (int n_threads : {1, 2, 4, 8, 12, 16, 24, 32}) {
            auto p_start = std::chrono::steady_clock::now();
            mc.parallelMC(n_threads);
            auto p_end = std::chrono::steady_clock::now();
            auto p_duration = 
                std::chrono::duration_cast<std::chrono::milliseconds>(p_end - p_start);
            outfile << std::right 
                    << std::setw(10) << n_threads
                    << std::setw(20) << p_duration.count() << std::endl;
        }

        outfile.close();

    }

}


void weak_scaling(const std::string& outdir) {

    for (const auto& name : crackgrowth::availableIntegrators()) {

        auto integrator_ptr = crackgrowth::makeIntegrator(name);
        crackgrowth::TimeIntegrator& integrator_ref = *integrator_ptr;

        montecarlo::MonteCarlo mc(
            integrator_ref,  
            aCrit, 
            dN,
            samples,
            seed
        );

        std::ofstream outfile(outdir + "/B2_weak_scaling." + name);
        outfile << std::right 
                << std::setw(10) << "Threads" 
                << std::setw(20) << "Samples" 
                << std::setw(20) << "Time (ms)" << std::endl;

        for (int n_threads : {1, 2, 4, 8, 12, 16, 24, 32}) {
            auto p_start = std::chrono::steady_clock::now();
            mc.set_n_samples(samples * static_cast<size_t>(n_threads));
            mc.parallelMC(n_threads);
            auto p_end = std::chrono::steady_clock::now();
            auto p_duration = 
                std::chrono::duration_cast<std::chrono::milliseconds>(p_end - p_start);
            outfile << std::right 
                    << std::setw(10) << n_threads 
                    << std::setw(20) << samples * static_cast<size_t>(n_threads) 
                    << std::setw(20) << p_duration.count() << std::endl;
        }

        outfile.close();

    }

}


int main(int argc, char** argv) {

    const std::vector<std::string> args(argv + 1, argv + argc);
    const std::string outdir = args.empty() ? "." : args[0];

    std::cout << "Starting weak scaling test..." << std::endl;
    weak_scaling(outdir);
    std::cout << "Weak scaling test completed." << std::endl;

    std::cout << "Starting strong scaling test..." << std::endl;
    strong_scaling(outdir);
    std::cout << "Strong scaling test completed." << std::endl;

    return 0;

}
