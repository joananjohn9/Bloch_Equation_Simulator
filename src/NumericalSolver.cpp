#include "NumericalSolver.h"
#include "IOManager.h"  // ✅ Include for save_matrix_format
#include <complex>
#include <vector>
#include<cmath>
#include<iomanip>

NumericalSolver::NumericalSolver(const SimConfig& config, SimData& data)
    : config_(config), data_(data) {}

void NumericalSolver::deriv(double E, double F, const std::vector<std::complex<double>>& y,
                           std::vector<std::complex<double>>& dpdt, double t) {
    double E_tot = E+F ;
    for (int k = 0; k < config_.get_n_k(); k++) {
        std::complex<double> gR = SimConfig::mu * E_tot;
        if (config_.is_coulomb()) {
            for (int j = 0; j < config_.get_n_k(); j++) {
                gR += data_.get_Vcoul()[k][j] * y[data_.get_my_count()[0] + j];
            }
        }
        dpdt[data_.get_my_count()[0] + k] = -SimConfig::i * data_.get_w_k()[k] * y[data_.get_my_count()[0] + k] +
                                           SimConfig::i * gR * (1.0 - 2.0 * y[data_.get_my_count()[1] + k]) -
                                           y[data_.get_my_count()[0] + k] / SimConfig::T2;
        if (config_.is_gradient()) {
            dpdt[data_.get_my_count()[0] + k] += config_.get_a() * SimConfig::q * F *
                                                (y[data_.get_my_count()[0] + data_.get_NR()[k]] -
                                                 y[data_.get_my_count()[0] + data_.get_NL()[k]]) /
                                                config_.get_two_dk();
        }
        if (config_.is_non_linear()) {
            dpdt[data_.get_my_count()[1] + k] = -2.0 * std::imag(gR * std::conj(y[data_.get_my_count()[0] + k]));
        }
        if (config_.is_gradient() && config_.is_non_linear()) {
            dpdt[data_.get_my_count()[1] + k] += config_.get_a() * SimConfig::q * F *
                                                (y[data_.get_my_count()[1] + data_.get_NR()[k]] -
                                                 y[data_.get_my_count()[1] + data_.get_NL()[k]]) /
                                                config_.get_two_dk();
        }
    }
}

void NumericalSolver::RK4(double t) {
    /*static std::ofstream p_file("p_matrix.dat", std::ios::app);
    static std::ofstream n_file("n_matrix.dat", std::ios::app);

    // Ensure headers are written only once
    static bool header_written = false;
    if (!header_written) {
        p_file << "t";
        n_file << "t";
        for (int j = 0; j < config_.get_n_k(); ++j) {
            if (j % 20 == 0) {
                p_file << "\t" << "k" << j;
                n_file << "\t" << "k" << j;
            }
        }
        p_file << "\n";
        n_file << "\n";
        header_written = true;
    }*/

    // RK4 integration logic (same as yours)
    deriv(data_.get_EE()[0], data_.get_FF()[0], data_.get_p(), data_.get_k_1(), t);
    for (int j = 0; j < 2 * config_.get_n_k(); ++j) {
        data_.get_p_aux()[j] = data_.get_p()[j] + config_.get_dt2() * data_.get_k_1()[j];
    }
    deriv(data_.get_EE()[1], data_.get_FF()[1], data_.get_p_aux(), data_.get_k_2(), t);
    for (int j = 0; j < 2 * config_.get_n_k(); ++j) {
        data_.get_p_aux()[j] = data_.get_p()[j] + config_.get_dt2() * data_.get_k_2()[j];
    }
    deriv(data_.get_EE()[1], data_.get_FF()[1], data_.get_p_aux(), data_.get_k_3(), t);
    for (int j = 0; j < 2 * config_.get_n_k(); ++j) {
        data_.get_p_aux()[j] = data_.get_p()[j] + config_.get_dt() * data_.get_k_3()[j];
    }
    deriv(data_.get_EE()[2], data_.get_FF()[2], data_.get_p_aux(), data_.get_k_4(), t);
    for (int j = 0; j < 2 * config_.get_n_k(); ++j) {
        data_.get_p()[j] += (config_.get_dt() / 6.0) * 
            (data_.get_k_1()[j] + 2.0 * data_.get_k_2()[j] + 
             2.0 * data_.get_k_3()[j] + data_.get_k_4()[j]);
    }

    /*const double t_start = -500e-15;
    const double t_end = 500e-15;
    const double log_interval = 1e-15;
    const double tolerance = 1e-18;

    // Explicitly calculate step index and avoid fmod issues
    int step_index = static_cast<int>((t - t_start) / log_interval + 0.5);  // Round to nearest integer
    double expected_t = t_start + step_index * log_interval;

    if (t >= t_start && t <= t_end && std::abs(t - expected_t) < tolerance) {
        p_file << std::setprecision(8) << t;
        n_file << std::setprecision(8) << t;

        for (int j = 0; j < config_.get_n_k(); ++j) {
            if (j % 20 == 0) {
                p_file << "\t" << std::abs(data_.get_p()[j]);
                n_file << "\t" << std::abs(data_.get_p()[config_.get_n_k() + j]);
            }
        }
        p_file << "\n";
        n_file << "\n";

        // ✅ Force flushing the buffers to ensure data is written immediately
        p_file.flush();
        n_file.flush();
    }*/
}