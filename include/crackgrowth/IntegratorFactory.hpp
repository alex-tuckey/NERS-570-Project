#ifndef CRACKGROWTH_INTEGRATOR_FACTORY_HPP
#define CRACKGROWTH_INTEGRATOR_FACTORY_HPP

#include "crackgrowth/TimeIntegrator.hpp"

#include <memory>
#include <string>
#include <vector>

namespace crackgrowth
{
    /// Create an integrator by name (Factory pattern), e.g. from an input file.
    /// Throws std::invalid_argument for an unknown name.
    std::unique_ptr<TimeIntegrator> makeIntegrator(const std::string& name);

    /// Names accepted by makeIntegrator().
    std::vector<std::string> availableIntegrators();
}

#endif
