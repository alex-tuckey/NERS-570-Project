// Unit and verification tests for TimeIntegrator and RK4 (task A1).

#include "crackgrowth/IntegratorFactory.hpp"
#include "crackgrowth/ParisCrackModel.hpp"
#include "crackgrowth/RK4.hpp"
#include "test_framework.hpp"

#include <cmath>
#include <initializer_list>
#include <cstdio>

using namespace crackgrowth;

namespace
{
    /// da/dN = lambda * a, exact solution a0 * exp(lambda * N). Used to test
    /// a single step on a problem with a very simple known answer.
    class ExponentialModel : public ODEModel
    {
        public:
            explicit ExponentialModel(double lambda) : _lambda(lambda) {}
            [[nodiscard]] double rhs(double N, double a) const override { (void)N; return _lambda * a; }
        private:
            double _lambda;
    };

    MaterialProperties testProps()
    {
        // Illustrative values for testing only (not calibrated to AM Ti-6Al-4V).
        MaterialProperties p;
        p.C = 1.0e-11; p.m = 3.0; p.Y = 1.0; p.deltaSigma = 100.0;
        p.a0 = 1.0e-3; p.aCrit = 1.0e-2;
        return p;
    }

    void test_single_step_matches_taylor_series()
    {
        // One RK4 step of a' = a matches exp(h) through the h^4 term.
        const ExponentialModel model(1.0);
        const RK4 rk4;
        const double h = 0.1;
        const double taylor4 = 1.0 + h + h * h / 2.0 + h * h * h / 6.0 + h * h * h * h / 24.0;
        CHECK_NEAR(rk4.trialStep(model, 0.0, 1.0, h), taylor4, 1e-15);
    }

    void test_integrate_to_fixed_N()
    {
        const ExponentialModel model(-0.5);
        RK4 rk4;
        CHECK_REL(rk4.integrateTo(model, 2.0, 3.0, 0.01), 2.0 * std::exp(-1.5), 1e-9);
        // last step is shortened when dN does not divide Nend
        CHECK_REL(rk4.integrateTo(model, 2.0, 3.05, 0.1), 2.0 * std::exp(-1.525), 1e-6);
    }

    void test_cycles_to_failure_matches_exact()
    {
        const ParisCrackModel model(testProps());
        RK4 rk4;
        const double exact = model.exactCyclesToFailure();
        const SolveResult r = rk4.solveToCritical(model, testProps().a0, testProps().aCrit, exact / 1000.0);

        CHECK_REL(r.cyclesToFailure, exact, 1e-10);
        CHECK_REL(r.finalCrackLength, testProps().aCrit, 1e-14);   // final step lands on aCrit
        CHECK(r.steps >= 1000 && r.steps <= 1001);
    }

    void test_convergence_order()
    {
        // Halving dN should cut the error by about 2^4 = 16 for RK4.
        const ParisCrackModel model(testProps());
        RK4 rk4;
        const double exact = model.exactCyclesToFailure();

        std::printf("    %10s %14s %8s\n", "steps", "rel. error", "order");
        double prevErr = 0.0;
        for (int n : {10, 20, 40, 80})
        {
            const SolveResult r = rk4.solveToCritical(model, testProps().a0, testProps().aCrit, exact / n);
            const double err = std::abs(r.cyclesToFailure - exact) / exact;
            if (prevErr > 0.0)
            {
                const double p = std::log2(prevErr / err);
                std::printf("    %10d %14.3e %8.2f\n", n, err, p);
                CHECK(std::abs(p - rk4.order()) < 0.3);
            }
            else
                std::printf("    %10d %14.3e %8s\n", n, err, "-");
            prevErr = err;
        }
    }

    void test_bad_input_throws()
    {
        const ParisCrackModel model(testProps());
        RK4 rk4;
        CHECK_THROWS(rk4.solveToCritical(model, 1.0e-3, 1.0e-2, 0.0));       // zero step
        CHECK_THROWS(rk4.solveToCritical(model, 1.0e-2, 1.0e-3, 100.0));     // aCrit below a0
        CHECK_THROWS(rk4.solveToCritical(model, 1.0e-3, 1.0e-2, 1.0, 10));   // too few steps allowed
    }

    void test_factory()
    {
        auto integrator = makeIntegrator("rk4");
        CHECK(integrator != nullptr);
        CHECK(integrator->name() == "rk4");
        CHECK(integrator->order() == 4);
        CHECK_THROWS(makeIntegrator("not-a-method"));
        CHECK(availableIntegrators().size() >= 1);
    }
}

int main()
{
    RUN_TEST(test_single_step_matches_taylor_series);
    RUN_TEST(test_integrate_to_fixed_N);
    RUN_TEST(test_cycles_to_failure_matches_exact);
    RUN_TEST(test_convergence_order);
    RUN_TEST(test_bad_input_throws);
    RUN_TEST(test_factory);
    return test::summary("test_rk4");
}
