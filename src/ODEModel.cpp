#include "crackgrowth/ODEModel.hpp"

#include <algorithm>
#include <cmath>

namespace crackgrowth
{
    double ODEModel::dRhsDa(double N, double a) const
    {
        // central difference with a step scaled to the size of a
        const double h = 1.0e-6 * std::max(std::abs(a), 1.0e-12);
        return (rhs(N, a + h) - rhs(N, a - h)) / (2.0 * h);
    }
}
