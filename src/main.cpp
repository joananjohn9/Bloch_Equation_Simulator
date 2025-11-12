#include "Simulation.h"
#include "IOManager.h"

int main(int argc, char* argv[]){
    Simulation sim(argc, argv);
    sim.run();
    return 0;
    
}