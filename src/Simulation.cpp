#include "Simulation.h"

Simulation::Simulation(int argc, char* argv[])
    : config_(argc, argv),
      data_(config_),
      field_manager_(config_),
      solver_(config_, data_),
      io_manager_(config_) {}

void Simulation::run() {
    io_manager_.write_info();
    data_.initialize();
    data_.init_coulomb();
    data_.set_kgrid();

    for (double time = config_.get_t_start(); time <= config_.get_t_end(); time += config_.get_dt()) {
        field_manager_.set_optical_field(time, data_.get_EE());
        field_manager_.set_static_field(time, data_.get_FF());
        io_manager_.write_output(time, data_);
        solver_.RK4(time);
    }


}