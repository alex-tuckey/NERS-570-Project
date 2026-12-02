#ifndef CRACKGROWTH_MATERIAL_PROPERTIES_HPP
#define CRACKGROWTH_MATERIAL_PROPERTIES_HPP

namespace crackgrowth
{
    /// Inputs to the Paris-law crack growth model.
    ///
    /// Units: crack lengths in m, stress range in MPa, so Delta K is in MPa*sqrt(m)
    /// and C is in (m/cycle) / (MPa*sqrt(m))^m.
    struct MaterialProperties
    {
        double C          = 0.0; ///< Paris-law coefficient
        double m          = 0.0; ///< Paris-law exponent
        double Y          = 1.0; ///< geometry factor (about 1 for a small crack in a large plate)
        double deltaSigma = 0.0; ///< applied stress range [MPa]
        double a0         = 0.0; ///< initial crack length [m]
        double aCrit      = 0.0; ///< critical (final) crack length [m]

        /// True if every value is physically meaningful (all positive and a0 < aCrit).
        [[nodiscard]] bool isValid() const noexcept
        {
            return C > 0.0 && m > 0.0 && Y > 0.0 && deltaSigma > 0.0 &&
                   a0 > 0.0 && aCrit > a0;
        }
    };
}

#endif
