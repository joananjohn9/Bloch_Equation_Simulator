#ifndef IO_MANAGER_H
#define IO_MANAGER_H

#include "SimConfig.h"
#include "SimData.h"
#include <fstream>
#include <complex>

class IOManager {
public:
    IOManager(const SimConfig& config);
    ~IOManager();
    void write_info();
    void write_output(double time, const SimData& data);

private:
    std::ofstream dataFile_, pFile_, nFile_, J_File_, Jp_File_, E_File_, F_File_;
    const SimConfig& config_;
};

void save_matrix_format(const std::string& filename, 
                        const std::vector<std::vector<std::complex<double>>>& quantity, 
                        const SimData& data, 
                        const std::vector<double>& t_values);


#endif