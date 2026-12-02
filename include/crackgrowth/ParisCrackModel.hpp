#ifndef CRACKGROWTH_PARIS_CRACK_MODEL_HPP
#define CRACKGROWTH_PARIS_CRACK_MODEL_HPP

#include "crackgrowth/MaterialProperties.hpp"
#include "crackgrowth/ODEModel.hpp"

namespace crackgrowth
{
    /// Fatigue crack growth by Paris' law:
    ///
    ///     da/dN = C (Delta K)^m,   Delta K = Y * deltaSigma * sqrt(pi * a)
    ///
    /// With constant C, m and Y the ODE has a closed-form solution, which is
    /// provided here so the numerical integrators can be verified against it.
    class ParisCrackModel : public ODEModel
    {
        public:
            explicit ParisCrackModel(const MaterialProperties& props);

            [[nodiscard]] double rhs(double N, double a) const override;
            [[nodiscard]] double dRhsDa(double N, double a) const override;

            /// Stress intensity factor range at crack length a [MPa*sqrt(m)].
            [[nodiscard]] double deltaK(double a) const;

            /// Exact number of cycles to grow the crack from aStart to aEnd.
            [[nodiscard]] double exactCyclesBetween(double aStart, double aEnd) const;

            /// Exact number of cycles from a0 to aCrit (the fatigue life N_f).
            [[nodiscard]] double exactCyclesToFailure() const;

            /// Exact crack length after N cycles, starting from a0.
            /// Only valid for N up to the point where the solution blows up.
            [[nodiscard]] double exactCrackLength(double N) const;

            [[nodiscard]] const MaterialProperties& properties() const noexcept { return _props; }

        private:
            MaterialProperties _props;
            double _K; ///< constant factor C * (Y * deltaSigma * sqrt(pi))^m, so f(a) = _K * a^(m/2)
    };
}

#endif
