// Unit and verification tests for the BDF2 integrator (task A2).

#include "crackgrowth/BDF2.hpp"
#include "crackgrowth/IntegratorFactory.hpp"
#include "crackgrowth/ParisCrackModel.hpp"
#include "crackgrowth/RK4.hpp"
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
            [[nodiscard]] double dRhsDa(double N, double a) const override { (void)N; (void)a; return _lambda; }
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

    void test_first_step_is_backward_euler()
    {
        // With no history, one step of a' = lambda*a is backward Euler: a / (1 - lambda h).
        const ExponentialModel model(-2.0);
        BDF2 bdf;
        const double h = 0.1;
        CHECK_REL(bdf.trialStep(model, 0.0, 1.0, h), 1.0 / (1.0 - (-2.0) * h), 1e-13);
    }

    void test_second_step_uses_bdf2_formula()
    {
        // Constant step BDF2: y2 = (4 y1 - y0)/3 + (2h/3) f(y2), solved exactly for a linear ODE.
        const ExponentialModel model(-2.0);
        BDF2 bdf;
        const double h = 0.1, y0 = 1.0;
        const double y1 = bdf.trialStep(model, 0.0, y0, h);
        bdf.accept(y0, y1, h);
        const double expected = (4.0 * y1 - y0) / 3.0 / (1.0 - 2.0 * h / 3.0 * (-2.0));
        CHECK_REL(bdf.trialStep(model, h, y1, h), expected, 1e-13);
    }

    void test_trial_step_does_not_change_state()
    {
        // trialStep may be called many times (bisection on the last step) without side effects.
        const ExponentialModel model(-1.0);
        BDF2 bdf;
        bdf.accept(1.0, 0.9, 0.1);
        const double first  = bdf.trialStep(model, 0.1, 0.9, 0.1);
        const double second = bdf.trialStep(model, 0.1, 0.9, 0.1);
        CHECK_NEAR(first, second, 0.0);
    }

    void test_reset_clears_history()
    {
        // Solving the same problem twice must give the same answer.
        const ParisCrackModel model(testProps());
        BDF2 bdf;
        const double dN = model.exactCyclesToFailure() / 200.0;
        const double first  = bdf.solveToCritical(model, testProps().a0, testProps().aCrit, dN).cyclesToFailure;
        const double second = bdf.solveToCritical(model, testProps().a0, testProps().aCrit, dN).cyclesToFailure;
        CHECK_REL(first, second, 1e-15);
    }

    void test_cycles_to_failure_matches_exact()
    {
        const ParisCrackModel model(testProps());
        BDF2 bdf;
        const double exact = model.exactCyclesToFailure();
        const SolveResult r = bdf.solveToCritical(model, testProps().a0, testProps().aCrit, exact / 1000.0);
        CHECK_REL(r.cyclesToFailure, exact, 1e-5);
        CHECK_REL(r.finalCrackLength, testProps().aCrit, 1e-14);
    }

    void test_convergence_order()
    {
        // Halving dN should cut the error by about 2^2 = 4 for BDF2.
        const ParisCrackModel model(testProps());
        BDF2 bdf;
        const double exact = model.exactCyclesToFailure();

        std::printf("    %10s %14s %8s\n", "steps", "rel. error", "order");
        double prevErr = 0.0;
        for (int n : {40, 80, 160, 320})
        {
            const SolveResult r = bdf.solveToCritical(model, testProps().a0, testProps().aCrit, exact / n);
            const double err = std::abs(r.cyclesToFailure - exact) / exact;
            if (prevErr > 0.0)
            {
                const double p = std::log2(prevErr / err);
                std::printf("    %10d %14.3e %8.2f\n", n, err, p);
                CHECK(std::abs(p - bdf.order()) < 0.3);
            }
            else
                std::printf("    %10d %14.3e %8s\n", n, err, "-");
            prevErr = err;
        }
    }

    void test_stable_on_stiff_problem()
    {
        // a' = -1000 a with h = 0.01 (lambda*h = -10). BDF2 is A-stable, so the
        // solution decays like the exact one; RK4 is unstable at this step size.
        const ExponentialModel stiff(-1000.0);
        BDF2 bdf;
        RK4 rk4;
        CHECK(std::abs(bdf.integrateTo(stiff, 1.0, 1.0, 0.01)) < 1.0e-6);
        CHECK(std::abs(rk4.integrateTo(stiff, 1.0, 1.0, 0.01)) > 1.0e6);
    }

    void test_factory()
    {
        auto integrator = makeIntegrator("bdf2");
        CHECK(integrator->name() == "bdf2");
        CHECK(integrator->order() == 2);
    }
}

int main()
{
    RUN_TEST(test_first_step_is_backward_euler);
    RUN_TEST(test_second_step_uses_bdf2_formula);
    RUN_TEST(test_trial_step_does_not_change_state);
    RUN_TEST(test_reset_clears_history);
    RUN_TEST(test_cycles_to_failure_matches_exact);
    RUN_TEST(test_convergence_order);
    RUN_TEST(test_stable_on_stiff_problem);
    RUN_TEST(test_factory);
    return test::summary("test_bdf2");
}
