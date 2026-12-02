#ifndef CRACKGROWTH_RK4_HPP
#define CRACKGROWTH_RK4_HPP

#include "crackgrowth/TimeIntegrator.hpp"

namespace crackgrowth
{
    /// Classical explicit fourth-order Runge-Kutta method.
    class RK4 : public TimeIntegrator
    {
        public:
            [[nodiscard]] std::string name() const override { return "rk4"; }
            [[nodiscard]] int order() const override { return 4; }

            [[nodiscard]] double trialStep(const ODEModel& model, double N, double a, double h) const override;
    };
}

#endif
