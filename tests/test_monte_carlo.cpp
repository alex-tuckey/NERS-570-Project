#include "montecarlo/MonteCarlo.hpp"
#include "crackgrowth/IntegratorFactory.hpp"
#include "test_framework.hpp"



constexpr double aCrit = 2e-3; // [m]
constexpr double dN = 100;

constexpr std::size_t N = 10000;
constexpr unsigned int seed = 12345;

double rtol = 0.01;


void test_serial_MC_statistics() {

    for (const auto& name : crackgrowth::availableIntegrators()) {

        auto integrator_ptr = crackgrowth::makeIntegrator(name);
        crackgrowth::TimeIntegrator& integrator_ref = *integrator_ptr;

        montecarlo::MonteCarlo mc(
            integrator_ref, 
            aCrit, 
            dN, 
            N, 
            seed
        );

        mc.serialMC();

        const double mean_Nf = mc.get_mean();
        const double std_Nf = mc.get_std();

        // Expected mean Nf is approximately 26000 cycles for aCrit = 2 mm
        CHECK( (mean_Nf + std_Nf) >= 26000 && (mean_Nf - std_Nf) <= 26000 );
    }
}

void test_parallel_MC_statistics() {

    for (const auto& name : crackgrowth::availableIntegrators()) {

        auto integrator_ptr = crackgrowth::makeIntegrator(name);
        crackgrowth::TimeIntegrator& integrator_ref = *integrator_ptr;

        montecarlo::MonteCarlo mc(
            integrator_ref, 
            aCrit, 
            dN, 
            N, 
            seed
        );

        for (int n_threads : {1, 2, 4, 8, 12, 16, 24, 32}) {

            mc.parallelMC(n_threads);

            const double mean_Nf = mc.get_mean();
            const double std_Nf = mc.get_std();

            // Expected mean Nf is approximately 26000 cycles for aCrit = 2 mm
            CHECK( (mean_Nf + std_Nf) >= 26000 && (mean_Nf - std_Nf) <= 26000 );
        }
    }
}

void test_parallel_reproduces_serial() {

    for (const auto& name : crackgrowth::availableIntegrators()) {

        auto integrator_ptr = crackgrowth::makeIntegrator(name);
        crackgrowth::TimeIntegrator& integrator_ref = *integrator_ptr;

        montecarlo::MonteCarlo mc(
            integrator_ref, 
            aCrit, 
            dN, 
            N, 
            seed
        );
        
        mc.serialMC();

        const double mean_Nf_serial = mc.get_mean();
        const double std_Nf_serial = mc.get_std();

        for (int n_threads : {1, 2, 4, 8, 12, 16, 24, 32}) {

            mc.parallelMC(n_threads, false);

            const double mean_Nf = mc.get_mean();
            const double std_Nf = mc.get_std();

            CHECK_REL(mean_Nf_serial, mean_Nf, rtol);
            CHECK_REL(std_Nf_serial, std_Nf, rtol);
        }
    }
}


int main() {

    RUN_TEST(test_serial_MC_statistics);
    RUN_TEST(test_parallel_MC_statistics);
    RUN_TEST(test_parallel_reproduces_serial);

    return test::summary("Monte Carlo tests");
}