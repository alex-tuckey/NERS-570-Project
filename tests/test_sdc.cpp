// Unit and verification tests for the SDC integrator (task A2).

#include "crackgrowth/IntegratorFactory.hpp"
#include "crackgrowth/ParisCrackModel.hpp"
#include "crackgrowth/SDC.hpp"
#include "test_framework.hpp"

#include <cmath>
#include <cstdio>
#include <initializer_list>

using namespace crackgrowth;

namespace
{
    /// da/dN = lambda * a, exact solution a0 * exp(lambda * N).
    class ExponentialModel : public ODEModel
    {
        public:
            explicit ExponentialModel(double lambda) : _lambda(lambda) {}
            [[nodiscard]] double rhs(double N, double a) const override { (void)N; return _lambda * a; }
        private:
            double _lambda;
    };

    /// da/dN = 3 N^2, exact solution a0 + N^3. The right-hand side is a
    /// quadratic in N, which the 3-node quadrature integrates exactly.
    class QuadraticModel : public ODEModel
    {
        public:
            [[nodiscard]] double rhs(double N, double a) const override { (void)a; return 3.0 * N * N; }
    };

    MaterialProperties testProps()
    {
        // Illustrative values for testing only (not calibrated to AM Ti-6Al-4V).
        MaterialProperties p;
        p.C = 1.0e-11; p.m = 3.0; p.Y = 1.0; p.deltaSigma = 100.0;
        p.a0 = 1.0e-3; p.aCrit = 1.0e-2;
        return p;
    }

    void test_order_depends_on_sweeps()
    {
        CHECK(SDC(1).order() == 2);
        CHECK(SDC(2).order() == 3);
        CHECK(SDC(3).order() == 4);
        CHECK(SDC(5).order() == 4);   // capped at the 3-node collocation order
        CHECK_THROWS(SDC(0));
    }

    void test_quadrature_is_exact_for_quadratic()
    {
        // After one sweep the node values use the exact integral of f, so a
        // right-hand side that depends only on N (here 3N^2) is integrated exactly.
        const QuadraticModel model;
        const SDC sdc(1);
        CHECK_NEAR(sdc.trialStep(model, 1.0, 2.0, 0.5), 2.0 + (1.5 * 1.5 * 1.5 - 1.0), 1e-14);
    }

    void test_single_step_accuracy()
    {
        // One step of a' = a with 3 sweeps matches exp(h) to O(h^5).
        const ExponentialModel model(1.0);
        const SDC sdc(3);
        const double h = 0.1;
        CHECK_NEAR(sdc.trialStep(model, 0.0, 1.0, h), std::exp(h), 1e-7);
    }

    void test_cycles_to_failure_matches_exact()
    {
        const ParisCrackModel model(testProps());
        SDC sdc;
        const double exact = model.exactCyclesToFailure();
        const SolveResult r = sdc.solveToCritical(model, testProps().a0, testProps().aCrit, exact / 1000.0);
        CHECK_REL(r.cyclesToFailure, exact, 1e-10);
        CHECK_REL(r.finalCrackLength, testProps().aCrit, 1e-14);
    }

    void test_convergence_order()
    {
        // Each sweep adds one order: 1, 2, 3 sweeps -> orders 2, 3, 4.
        const ParisCrackModel model(testProps());
        const double exact = model.exactCyclesToFailure();

        for (int k : {1, 2, 3})
        {
            SDC sdc(k);
            std::printf("    sweeps = %d (expected order %d)\n", k, sdc.order());
            std::printf("    %10s %14s %8s\n", "steps", "rel. error", "order");
            double prevErr = 0.0;
            for (int n : {20, 40, 80, 160})
            {
                const SolveResult r = sdc.solveToCritical(model, testProps().a0, testProps().aCrit, exact / n);
                const double err = std::abs(r.cyclesToFailure - exact) / exact;
                if (prevErr > 0.0)
                {
                    const double p = std::log2(prevErr / err);
                    std::printf("    %10d %14.3e %8.2f\n", n, err, p);
                    if (n == 160) CHECK(std::abs(p - sdc.order()) < 0.3);   // check the finest pair
                }
                else
                    std::printf("    %10d %14.3e %8s\n", n, err, "-");
                prevErr = err;
            }
        }
    }

    void test_factory()
    {
        auto integrator = makeIntegrator("sdc");
        CHECK(integrator->name() == "sdc");
        CHECK(integrator->order() == 4);
    }
}

int main()
{
    RUN_TEST(test_order_depends_on_sweeps);
    RUN_TEST(test_quadrature_is_exact_for_quadratic);
    RUN_TEST(test_single_step_accuracy);
    RUN_TEST(test_cycles_to_failure_matches_exact);
    RUN_TEST(test_convergence_order);
    RUN_TEST(test_factory);
    return test::summary("test_sdc");
}
