#ifndef FIELD_MANAGER_H
#define FIELD_MANAGER_H

#include "SimConfig.h"
#include <vector>

class FieldManager {
public:
    FieldManager(const SimConfig& config);
    void set_optical_field(double time, std::vector<double>& EE);
    void set_static_field(double time, std::vector<double>& FF);

private:
    const SimConfig& config_;
};

#endif