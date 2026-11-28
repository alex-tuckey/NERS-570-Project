#ifndef CRACKGROWTH_ODE_MODEL_HPP
#define CRACKGROWTH_ODE_MODEL_HPP

namespace crackgrowth
{
    /// A scalar ODE da/dN = f(N, a).
    ///
    /// Integrators only see this interface, so any model (crack growth, or a
    /// simple test problem) can be solved with any integrator.
    class ODEModel
    {
        public:
            virtual ~ODEModel() = default;

            /// Right-hand side f(N, a).
            [[nodiscard]] virtual double rhs(double N, double a) const = 0;

            /// Partial derivative df/da, used by implicit methods (Newton solves).
            /// Default: central finite difference. Override with an exact
            /// derivative when one is available.
            [[nodiscard]] virtual double dRhsDa(double N, double a) const;
    };
}

#endif
