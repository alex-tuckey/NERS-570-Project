#ifndef CRACKGROWTH_BDF2_HPP
#define CRACKGROWTH_BDF2_HPP

#include "crackgrowth/TimeIntegrator.hpp"

namespace crackgrowth
{
    /// Second-order backward differentiation formula (BDF2), implicit.
    ///
    /// Uses the variable-step form, so the shortened final step of
    /// solveToCritical() stays second order. The first step is backward Euler,
    /// since BDF2 needs one previous value. Each step solves the implicit
    /// equation with Newton's method using the model's dRhsDa().
    class BDF2 : public TimeIntegrator
    {
        public:
            [[nodiscard]] std::string name() const override { return "bdf2"; }
            [[nodiscard]] int order() const override { return 2; }

            void reset() override;
            [[nodiscard]] double trialStep(const ODEModel& model, double N, double a, double h) const override;
            void accept(double aOld, double aNew, double h) override;

        private:
            /// Solve y - beta * f(N, y) = c for y with Newton's method, starting from guess.
            [[nodiscard]] static double newtonSolve(const ODEModel& model, double N, double beta, double c, double guess);

            bool   _hasPrev = false; ///< true once one step has been accepted
            double _aPrev   = 0.0;   ///< a at the start of the last accepted step
            double _hPrev   = 0.0;   ///< size of the last accepted step
    };
}

#endif
