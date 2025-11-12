#ifndef SIMULATION_H
#define SIMULATION_H

#include "SimConfig.h"
#include "SimData.h"
#include "FieldManager.h"
#include "NumericalSolver.h"
#include "IOManager.h"

class Simulation {
public:
    Simulation(int argc, char* argv[]);
    void run();

private:
    SimConfig config_;
    SimData data_;
    FieldManager field_manager_;
    NumericalSolver solver_;
    IOManager io_manager_;
};

#endif