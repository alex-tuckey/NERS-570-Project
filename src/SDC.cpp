#include "crackgrowth/SDC.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>

namespace crackgrowth
{
    namespace
    {
        // Gauss-Lobatto nodes on [0, 1]
        constexpr std::array<double, 3> kNodes = {0.0, 0.5, 1.0};

        // Integration matrix: kS[m][j] = integral from node m to node m+1 of the
        // Lagrange basis polynomial for node j (in units of the step size h).
        // Row 0 is [0, 1/2], row 1 is [1/2, 1]; each row sums to 1/2.
        constexpr std::array<std::array<double, 3>, 2> kS = {{
            {{ 5.0 / 24.0, 1.0 / 3.0, -1.0 / 24.0}},
            {{-1.0 / 24.0, 1.0 / 3.0,  5.0 / 24.0}},
        }};
    }

    SDC::SDC(int sweeps) : _sweeps(sweeps)
    {
        if (sweeps < 1)
            throw std::invalid_argument("SDC: need at least one correction sweep");
    }

    int SDC::order() const
    {
        return std::min(_sweeps + 1, 4);
    }

    double SDC::trialStep(const ODEModel& model, double N, double a, double h) const
    {
        std::array<double, 3> t{}, y{}, F{};
        for (std::size_t m = 0; m < 3; ++m)
            t[m] = N + kNodes[m] * h;

        // initial guess: forward Euler across the two substeps
        y[0] = a;
        for (std::size_t m = 0; m < 2; ++m)
            y[m + 1] = y[m] + (t[m + 1] - t[m]) * model.rhs(t[m], y[m]);

        // correction sweeps
        for (int k = 0; k < _sweeps; ++k)
        {
            for (std::size_t m = 0; m < 3; ++m)
                F[m] = model.rhs(t[m], y[m]);           // f at the previous sweep's values

            std::array<double, 3> yNew{};
            yNew[0] = a;
            for (std::size_t m = 0; m < 2; ++m)
            {
                const double integral = h * (kS[m][0] * F[0] + kS[m][1] * F[1] + kS[m][2] * F[2]);
                yNew[m + 1] = yNew[m]
                            + (t[m + 1] - t[m]) * (model.rhs(t[m], yNew[m]) - F[m])
                            + integral;
            }
            y = yNew;
        }
        return y[2];
    }
}
