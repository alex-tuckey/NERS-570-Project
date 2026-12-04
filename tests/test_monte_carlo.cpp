#include "montecarlo/MonteCarlo.hpp"
#include "crackgrowth/IntegratorFactory.hpp"
#include "test_framework.hpp"



void test_serial_MC_statistics() {

    constexpr unsigned int seed = 12345;
    constexpr std::size_t N = 100000;

    montecarlo::Sampler sampler(seed);

    for (const auto& name : crackgrowth::availableIntegrators()) {

        auto integrator_ptr = crackgrowth::makeIntegrator(name);
        crackgrowth::TimeIntegrator& integrator_ref = *integrator_ptr;

        montecarlo::MonteCarlo mc(sampler, integrator_ref, N, 2.0e-3, 100);

        mc.serialMC();

        const double mean_Nf = mc.get_mean();
        const double std_Nf = mc.get_std();

        // Expected mean Nf is approximately 26000 cycles for aCrit = 2 mm
        CHECK( (mean_Nf + std_Nf) >= 26000 && (mean_Nf - std_Nf) <= 26000 );
    }
}

void test_parallel_MC_statistics() {

    constexpr unsigned int seed = 12345;
    constexpr std::size_t N = 100000;

    montecarlo::Sampler sampler(seed);

    for (const auto& name : crackgrowth::availableIntegrators()) {

        auto integrator_ptr = crackgrowth::makeIntegrator(name);
        crackgrowth::TimeIntegrator& integrator_ref = *integrator_ptr;

        montecarlo::MonteCarlo mc(sampler, integrator_ref, N, 2.0e-3, 100);

        mc.parallelMC();

        const double mean_Nf = mc.get_mean();
        const double std_Nf = mc.get_std();

        // Expected mean Nf is approximately 26000 cycles for aCrit = 2 mm
        CHECK( (mean_Nf + std_Nf) >= 26000 && (mean_Nf - std_Nf) <= 26000 );
    }
}


int main() {

    RUN_TEST(test_serial_MC_statistics);
    #ifdef _OPENMP
    RUN_TEST(test_parallel_MC_statistics);
    #endif

    return test::summary("Monte Carlo tests");
}