// Unit tests for MaterialProperties and ParisCrackModel (task A1).

#include "crackgrowth/MaterialProperties.hpp"
#include "crackgrowth/ParisCrackModel.hpp"
#include "test_framework.hpp"

#include <cmath>
#include <initializer_list>
#include <numbers>

using namespace crackgrowth;

namespace
{
    // Illustrative values for testing only (not calibrated to AM Ti-6Al-4V).
    MaterialProperties testProps(double m = 3.0)
    {
        MaterialProperties p;
        p.C = 1.0e-11; p.m = m; p.Y = 1.0; p.deltaSigma = 100.0;
        p.a0 = 1.0e-3; p.aCrit = 1.0e-2;
        return p;
    }

    void test_valid_properties()
    {
        CHECK(testProps().isValid());

        MaterialProperties bad = testProps();
        bad.aCrit = bad.a0 / 2.0;               // final crack smaller than initial
        CHECK(!bad.isValid());
        CHECK_THROWS(ParisCrackModel model(bad));

        bad = testProps();
        bad.C = -1.0;                           // negative coefficient
        CHECK(!bad.isValid());
    }

    void test_rhs_matches_paris_law()
    {
        const MaterialProperties p = testProps();
        const ParisCrackModel model(p);
        const double a = 2.5e-3;

        const double dK = p.Y * p.deltaSigma * std::sqrt(std::numbers::pi * a);
        CHECK_REL(model.deltaK(a), dK, 1e-14);
        CHECK_REL(model.rhs(0.0, a), p.C * std::pow(dK, p.m), 1e-14);
        CHECK(model.rhs(0.0, 2.0 * a) > model.rhs(0.0, a));   // longer crack grows faster
    }

    void test_derivative_matches_finite_difference()
    {
        const ParisCrackModel model(testProps());
        const double a = 3.0e-3, h = 1.0e-9;
        const double fd = (model.rhs(0.0, a + h) - model.rhs(0.0, a - h)) / (2.0 * h);
        CHECK_REL(model.dRhsDa(0.0, a), fd, 1e-6);
    }

    void test_exact_solution_is_consistent()
    {
        for (double m : {2.0, 2.5, 3.0, 3.5})
        {
            const MaterialProperties p = testProps(m);
            const ParisCrackModel model(p);
            const double Nf = model.exactCyclesToFailure();

            CHECK(Nf > 0.0);
            CHECK_REL(model.exactCrackLength(0.0), p.a0, 1e-14);
            CHECK_REL(model.exactCrackLength(Nf), p.aCrit, 1e-10);   // a(N_f) = aCrit

            // N_f splits into two pieces at any intermediate crack length
            const double aMid = 4.0e-3;
            CHECK_REL(model.exactCyclesBetween(p.a0, aMid) + model.exactCyclesBetween(aMid, p.aCrit), Nf, 1e-12);
        }
    }

    void test_exact_solution_closed_form()
    {
        // m = 3: N_f = (a0^(-1/2) - af^(-1/2)) / (C (Y dS sqrt(pi))^3 * 1/2)
        const MaterialProperties p = testProps(3.0);
        const ParisCrackModel model(p);
        const double K = p.C * std::pow(p.Y * p.deltaSigma * std::sqrt(std::numbers::pi), 3.0);
        const double expected = (1.0 / std::sqrt(p.a0) - 1.0 / std::sqrt(p.aCrit)) / (0.5 * K);
        CHECK_REL(model.exactCyclesToFailure(), expected, 1e-12);
    }
}

int main()
{
    RUN_TEST(test_valid_properties);
    RUN_TEST(test_rhs_matches_paris_law);
    RUN_TEST(test_derivative_matches_finite_difference);
    RUN_TEST(test_exact_solution_is_consistent);
    RUN_TEST(test_exact_solution_closed_form);
    return test::summary("test_paris_model");
}
