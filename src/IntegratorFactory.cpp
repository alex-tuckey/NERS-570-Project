#include "crackgrowth/IntegratorFactory.hpp"
#include "crackgrowth/BDF2.hpp"
#include "crackgrowth/RK4.hpp"
#include "crackgrowth/SDC.hpp"

#include <stdexcept>

namespace crackgrowth
{
    std::unique_ptr<TimeIntegrator> makeIntegrator(const std::string& name)
    {
        if (name == "rk4")  return std::make_unique<RK4>();
        if (name == "bdf2") return std::make_unique<BDF2>();
        if (name == "sdc")  return std::make_unique<SDC>();   // 3 sweeps, 4th order
        throw std::invalid_argument("makeIntegrator: unknown integrator '" + name + "'");
    }

    std::vector<std::string> availableIntegrators()
    {
        return {"rk4", "bdf2", "sdc"};
    }
}
