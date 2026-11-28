#include "crackgrowth/ParisCrackModel.hpp"

#include <cassert>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace crackgrowth
{
    namespace
    {
        // treat m within this distance of 2 as exactly 2 (the logarithmic case)
        constexpr double kMEqualsTwoTol = 1.0e-12;
    }

    ParisCrackModel::ParisCrackModel(const MaterialProperties& props) : _props(props)
    {
        if (!props.isValid())
            throw std::invalid_argument("ParisCrackModel: invalid material properties");

        _K = _props.C * std::pow(_props.Y * _props.deltaSigma * std::sqrt(std::numbers::pi), _props.m);
    }

    double ParisCrackModel::deltaK(double a) const
    {
        assert(a > 0.0);
        return _props.Y * _props.deltaSigma * std::sqrt(std::numbers::pi * a);
    }

    double ParisCrackModel::rhs(double N, double a) const
    {
        (void)N; // Paris' law does not depend on N directly
        assert(a > 0.0);
        return _K * std::pow(a, 0.5 * _props.m);
    }

    double ParisCrackModel::dRhsDa(double N, double a) const
    {
        // d/da [K a^(m/2)] = (m/2) K a^(m/2 - 1) = (m / (2a)) f(a)
        assert(a > 0.0);
        return 0.5 * _props.m / a * rhs(N, a);
    }

    double ParisCrackModel::exactCyclesBetween(double aStart, double aEnd) const
    {
        assert(aStart > 0.0 && aEnd >= aStart);

        // separate variables: dN = da / (K a^(m/2)), integrate from aStart to aEnd
        if (std::abs(_props.m - 2.0) < kMEqualsTwoTol)
            return std::log(aEnd / aStart) / _K;

        const double p = 1.0 - 0.5 * _props.m;
        return (std::pow(aEnd, p) - std::pow(aStart, p)) / (_K * p);
    }

    double ParisCrackModel::exactCyclesToFailure() const
    {
        return exactCyclesBetween(_props.a0, _props.aCrit);
    }

    double ParisCrackModel::exactCrackLength(double N) const
    {
        assert(N >= 0.0);

        if (std::abs(_props.m - 2.0) < kMEqualsTwoTol)
            return _props.a0 * std::exp(_K * N);

        // invert N(a) = (a^p - a0^p) / (K p)
        const double p = 1.0 - 0.5 * _props.m;
        const double base = std::pow(_props.a0, p) + _K * p * N;
        if (base <= 0.0)
            throw std::domain_error("ParisCrackModel::exactCrackLength: N is past the point where the crack length blows up");
        return std::pow(base, 1.0 / p);
    }
}
