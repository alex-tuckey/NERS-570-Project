#include "crackgrowth/RK4.hpp"

namespace crackgrowth
{
    double RK4::trialStep(const ODEModel& model, double N, double a, double h) const
    {
        const double k1 = model.rhs(N,           a);
        const double k2 = model.rhs(N + 0.5 * h, a + 0.5 * h * k1);
        const double k3 = model.rhs(N + 0.5 * h, a + 0.5 * h * k2);
        const double k4 = model.rhs(N + h,       a + h * k3);
        return a + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
}
