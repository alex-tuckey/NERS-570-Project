#include "crackgrowth/BDF2.hpp"

#include <cmath>
#include <stdexcept>

namespace crackgrowth
{
    void BDF2::reset()
    {
        _hasPrev = false;
        _aPrev = 0.0;
        _hPrev = 0.0;
    }

    void BDF2::accept(double aOld, double aNew, double h)
    {
        (void)aNew;
        _aPrev = aOld;
        _hPrev = h;
        _hasPrev = true;
    }

    double BDF2::trialStep(const ODEModel& model, double N, double a, double h) const
    {
        // explicit Euler predictor as the Newton starting guess
        const double guess = a + h * model.rhs(N, a);

        if (!_hasPrev)
        {
            // first step: backward Euler, y - h f(y) = a
            return newtonSolve(model, N + h, h, a, guess);
        }

        // variable-step BDF2 with step ratio w = h / hPrev:
        //   y - (1+w)^2/(1+2w) a + w^2/(1+2w) aPrev = h (1+w)/(1+2w) f(y)
        const double w = h / _hPrev;
        const double c = ((1.0 + w) * (1.0 + w) * a - w * w * _aPrev) / (1.0 + 2.0 * w);
        const double beta = h * (1.0 + w) / (1.0 + 2.0 * w);
        return newtonSolve(model, N + h, beta, c, guess);
    }

    double BDF2::newtonSolve(const ODEModel& model, double N, double beta, double c, double guess)
    {
        double y = guess;
        for (int it = 0; it < 50; ++it)
        {
            const double g  = y - beta * model.rhs(N, y) - c;
            const double dg = 1.0 - beta * model.dRhsDa(N, y);
            const double yNew = y - g / dg;

            if (!std::isfinite(yNew))
                break;
            if (std::abs(yNew - y) <= 1.0e-14 * std::abs(yNew))
                return yNew;
            y = yNew;
        }
        throw std::runtime_error("BDF2: Newton iteration did not converge (step size too large?)");
    }
}
