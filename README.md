# NERS-570-Project
Time Integration and Uncertainty Quantification for Fatigue Crack Growth in AM Ti-6Al-4V

## Requirements
- C++20 compatible compiler
- CMake >= 3.16
- OpenMP

## Building

Clone the repository:

    git clone https://github.com/alex-tuckey/NERS-570-Project/tree/main
    cd NERS-570-Project

Configure:

    cmake -S . -B build

Compile:

    cmake --build build

## Running tests

    ctest --test-dir build --output-on-failure

## Parallel scaling tests

    ./recipe