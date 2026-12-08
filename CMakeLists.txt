cmake_minimum_required(VERSION 3.16)
project(recipe LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP REQUIRED)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug)
endif()

# Strict warnings, same spirit as the SpMV project
set(CRACKGROWTH_WARNINGS -Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion
                         -Wshadow -Wold-style-cast -Wfloat-equal -Werror)

# ---------------- library ----------------
add_library(crackgrowth
  src/ODEModel.cpp
  src/ParisCrackModel.cpp
  src/TimeIntegrator.cpp
  src/RK4.cpp
  src/BDF2.cpp
  src/SDC.cpp
  src/IntegratorFactory.cpp
  src/sampler.cpp
  src/MonteCarlo.cpp
)
target_include_directories(crackgrowth PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(crackgrowth PUBLIC OpenMP::OpenMP_CXX)
target_compile_options(crackgrowth PRIVATE ${CRACKGROWTH_WARNINGS})
target_compile_definitions(crackgrowth PRIVATE PROJECT_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

# ---------------- tests ----------------
enable_testing()
foreach(t test_paris_model test_rk4 test_bdf2 test_sdc test_sampler test_monte_carlo)
  add_executable(${t} tests/${t}.cpp)
  target_link_libraries(${t} PRIVATE crackgrowth)
  target_compile_options(${t} PRIVATE ${CRACKGROWTH_WARNINGS})
  add_test(NAME ${t} COMMAND ${t})
endforeach()

# ---------------- studies ----------------
add_executable(integrator_study benchmarks/integrator_study.cpp)
target_link_libraries(integrator_study PRIVATE crackgrowth)
target_compile_options(integrator_study PRIVATE ${CRACKGROWTH_WARNINGS})

add_executable(parallel_study benchmarks/parallel_study.cpp)
target_link_libraries(parallel_study PRIVATE crackgrowth)
target_compile_options(parallel_study PRIVATE ${CRACKGROWTH_WARNINGS})
set_target_properties(parallel_study PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/benchmarks)
