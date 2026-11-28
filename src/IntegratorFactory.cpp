#include "crackgrowth/IntegratorFactory.hpp"
#include "crackgrowth/RK4.hpp"

#include <stdexcept>

namespace crackgrowth
{
    std::unique_ptr<TimeIntegrator> makeIntegrator(const std::string& name)
    {
        if (name == "rk4") return std::make_unique<RK4>();
        // A2 adds: "bdf2", "sdc"
        throw std::invalid_argument("makeIntegrator: unknown integrator '" + name + "'");
    }

    std::vector<std::string> availableIntegrators()
    {
        return {"rk4"};
    }
}
