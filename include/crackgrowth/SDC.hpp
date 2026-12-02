#ifndef CRACKGROWTH_SDC_HPP
#define CRACKGROWTH_SDC_HPP

#include "crackgrowth/TimeIntegrator.hpp"

namespace crackgrowth
{
    /// Explicit spectral deferred correction (SDC).
    ///
    /// Each step uses three Gauss-Lobatto nodes (0, h/2, h). A forward Euler
    /// pass gives a first-order guess, and each correction sweep adds one order
    /// of accuracy, up to the fourth-order collocation limit for three nodes.
    /// So the order is min(sweeps + 1, 4); the default of 3 sweeps gives 4.
    class SDC : public TimeIntegrator
    {
        public:
            explicit SDC(int sweeps = 3);

            [[nodiscard]] std::string name() const override { return "sdc"; }
            [[nodiscard]] int order() const override;
            [[nodiscard]] int sweeps() const noexcept { return _sweeps; }

            [[nodiscard]] double trialStep(const ODEModel& model, double N, double a, double h) const override;

        private:
            int _sweeps;
    };
}

#endif
