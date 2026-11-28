#ifndef CRACKGROWTH_TIME_INTEGRATOR_HPP
#define CRACKGROWTH_TIME_INTEGRATOR_HPP

#include "crackgrowth/ODEModel.hpp"

#include <cstddef>
#include <string>

namespace crackgrowth
{
    /// Result of integrating until the crack reaches its critical length.
    struct SolveResult
    {
        double      cyclesToFailure = 0.0; ///< N_f
        double      finalCrackLength = 0.0;
        std::size_t steps = 0;             ///< number of steps taken (including the final shortened one)
    };

    /// Base class for one-step and multi-step time integrators (Strategy pattern).
    ///
    /// A derived class implements trialStep(), which advances the solution by
    /// one step WITHOUT changing the integrator's state. Multi-step methods
    /// (e.g. BDF) keep their history and update it in accept(), which is only
    /// called once a step is kept. This split lets solveToCritical() try
    /// several sizes for the final step so it lands exactly on aCrit.
    class TimeIntegrator
    {
        public:
            virtual ~TimeIntegrator() = default;

            /// Short name used in output and by the factory (e.g. "rk4").
            [[nodiscard]] virtual std::string name() const = 0;

            /// Expected global order of accuracy.
            [[nodiscard]] virtual int order() const = 0;

            /// Clear any stored history before a new solve.
            virtual void reset() {}

            /// Value of a after one step of size h from (N, a). Must not change state.
            [[nodiscard]] virtual double trialStep(const ODEModel& model, double N, double a, double h) const = 0;

            /// Record an accepted step from aOld to aNew of size h (for multi-step methods).
            virtual void accept(double aOld, double aNew, double h) { (void)aOld; (void)aNew; (void)h; }

            /// Integrate from (0, a0) to N = Nend with steps of size dN
            /// (the last step is shortened to land exactly on Nend). Returns a(Nend).
            double integrateTo(const ODEModel& model, double a0, double Nend, double dN);

            /// Integrate from (0, a0) until a reaches aCrit, with steps of size dN.
            /// The final step is shortened (by bisection on its size) so that it
            /// lands on aCrit, which keeps N_f at the method's full order of accuracy.
            SolveResult solveToCritical(const ODEModel& model, double a0, double aCrit, double dN,
                                        std::size_t maxSteps = 100000000);
    };
}

#endif
