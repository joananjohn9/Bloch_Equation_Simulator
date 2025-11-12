#include "FieldManager.h"
#include <cmath>

FieldManager::FieldManager(const SimConfig& config) : config_(config) {}

void FieldManager::set_optical_field(double time, std::vector<double>& EE) {
    double t1 = time, t2 = time + config_.get_dt2(), t3 = time + config_.get_dt();
    double t0 = 0e-15, Dt = 100e-15 / (2.0*sqrt(log(2.0)));
    double num1 = t1 - t0, num2 = t2 - t0, num3 = t3 - t0;
    EE[0] = config_.get_E0() * std::exp(-(num1 * num1) / (Dt * Dt)) * std::cos(config_.get_wL() * t1) / SimConfig::h_cut;
    EE[1] = config_.get_E0() * std::exp(-(num2 * num2) / (Dt * Dt)) * std::cos(config_.get_wL() * t2) / SimConfig::h_cut;
    EE[2] = config_.get_E0() * std::exp(-(num3 * num3) / (Dt * Dt)) * std::cos(config_.get_wL() * t3) / SimConfig::h_cut;
}

void FieldManager::set_static_field(double time, std::vector<double>& FF) {
    double t1 = time, t2 = time + config_.get_dt2(), t3 = time + config_.get_dt();

    double t0 = config_.get_t0_DC();       // Start time of the first pulse
    double Dt = config_.get_Dt_DC() / (2.0 * sqrt(log(2.0))); // 100fs FWHM
    double num1 = t1-t0, num2 = t2-t0, num3 = t3-t0;

    FF[0] = config_.get_F0() *  std::exp(-(num1 * num1) / (Dt * Dt));
    FF[1] = config_.get_F0() * std::exp(-(num2 * num2) / (Dt * Dt));
    FF[2] = config_.get_F0() * std::exp(-(num2 * num2) / (Dt * Dt));
}
