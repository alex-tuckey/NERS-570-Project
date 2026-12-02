#include "crackgrowth/TimeIntegrator.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace crackgrowth
{
    namespace
    {
        void checkFinite(double a, const std::string& who)
        {
            if (!std::isfinite(a))
                throw std::runtime_error(who + ": solution became non-finite (step size too large?)");
        }
    }

    double TimeIntegrator::integrateTo(const ODEModel& model, double a0, double Nend, double dN)
    {
        if (dN <= 0.0 || Nend < 0.0 || a0 <= 0.0)
            throw std::invalid_argument("integrateTo: need dN > 0, Nend >= 0, a0 > 0");

        reset();
        double N = 0.0, a = a0;
        while (Nend - N > 1.0e-12 * dN)
        {
            const double h = std::min(dN, Nend - N);
            const double aNew = trialStep(model, N, a, h);
            checkFinite(aNew, name());
            accept(a, aNew, h);
            a = aNew;
            N += h;
        }
        return a;
    }

    SolveResult TimeIntegrator::solveToCritical(const ODEModel& model, double a0, double aCrit, double dN,
                                                std::size_t maxSteps)
    {
        if (dN <= 0.0 || a0 <= 0.0 || aCrit <= a0)
            throw std::invalid_argument("solveToCritical: need dN > 0 and 0 < a0 < aCrit");

        reset();
        SolveResult result;
        double N = 0.0, a = a0;

        while (true)
        {
            if (result.steps >= maxSteps)
                throw std::runtime_error("solveToCritical: exceeded maxSteps before reaching aCrit");

            double h = dN;
            double aNew = trialStep(model, N, a, h);
            checkFinite(aNew, name());

            if (aNew >= aCrit)
            {
                // Final step: find the step size h in (0, dN] that lands on aCrit.
                // a(h) increases with h for crack growth, so bisection is safe and
                // keeps the method's own order of accuracy for N_f.
                double lo = 0.0, hi = dN;
                for (int it = 0; it < 200 && hi - lo > 4.0 * std::numeric_limits<double>::epsilon() * hi; ++it)
                {
                    const double mid = 0.5 * (lo + hi);
                    if (trialStep(model, N, a, mid) >= aCrit) hi = mid;
                    else                                      lo = mid;
                }
                h = 0.5 * (lo + hi);
                aNew = aCrit;
            }

            accept(a, aNew, h);
            a = aNew;
            N += h;
            ++result.steps;

            if (a >= aCrit) break;
        }

        result.cyclesToFailure = N;
        result.finalCrackLength = a;
        return result;
    }
}
