#ifndef NUMERICAL_SOLVER_H
#define NUMERICAL_SOLVER_H

#include "SimConfig.h"
#include "SimData.h"
#include <vector>
#include <complex>

class NumericalSolver {
public:
    NumericalSolver(const SimConfig& config, SimData& data);
    void deriv(double E, double F, const std::vector<std::complex<double>>& y,
               std::vector<std::complex<double>>& dpdt, double t);
    void RK4(double t);

private:
    const SimConfig& config_;
    SimData& data_;
};

#endif