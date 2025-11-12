#include "SimData.h"
#include <fstream>
#include <cmath>

SimData::SimData(const SimConfig& config) : config_(config) {
    E_v_.resize(config.get_n_k());
    E_c_.resize(config.get_n_k());
    w_k_.resize(config.get_n_k());
    kk_.resize(config.get_n_k());
    v_gr_.resize(config.get_n_k());
    p_.resize(2 * config.get_n_k());
    p_aux_.resize(2 * config.get_n_k());
    k_1_.resize(2 * config.get_n_k());
    k_2_.resize(2 * config.get_n_k());
    k_3_.resize(2 * config.get_n_k());
    k_4_.resize(2 * config.get_n_k());
    NL_.resize(config.get_n_k());
    NR_.resize(config.get_n_k());
    Vcoul_.resize(config.get_n_k(), std::vector<double>(config.get_n_k()));
    EE_.resize(3);
    FF_.resize(3);
    my_count_[0] = 0;
    my_count_[1] = config.get_n_k();
}

void SimData::initialize() {
    for (int k = 0; k < config_.get_n_k(); k++) {
        NL_[k] = k - 1;
        NR_[k] = k + 1;
        if (NL_[k] < 0) NL_[k] = config_.get_n_k() - 1;
        if (NR_[k] >= config_.get_n_k()) NR_[k] = 0;
        p_[k] = std::complex<double>(0.0, 0.0);
        p_aux_[k] = std::complex<double>(0.0, 0.0);
    }
}

void SimData::set_kgrid() {
    std::ofstream kfile("K_values.csv");
    std::ofstream cfile("Conduction Band.csv");
    std::ofstream vfile("Valence Band.csv");
    std::ofstream velocity("velocity.csv");
    std::ofstream w("W.csv");

    for (int k = 0; k < config_.get_n_k(); k++) {
        kk_[k] = (k * 2 * SimConfig::pi / config_.get_n_k() - SimConfig::pi);
        kfile << kk_[k] << std::endl;
        E_v_[k] = config_.get_Delta_E_v() / 2 * (std::cos(kk_[k]) - 1);
        vfile << E_v_[k] << std::endl;
        E_c_[k] = config_.get_Delta_E_c() / 2 * (1 - std::cos(kk_[k])) + config_.get_E_gap();
        cfile << E_c_[k] << std::endl;
        w_k_[k] = (E_c_[k] - E_v_[k]) / SimConfig::h_cut;
        w << w_k_[k] * SimConfig::h_cut << std::endl;
    }

    for (int j = 0; j < config_.get_n_k(); j++) {
        v_gr_[j] = config_.get_a() * (w_k_[NR_[j]] - w_k_[NL_[j]]) / config_.get_two_dk();
        velocity << v_gr_[j] << std::endl;
    }

    kfile.close();
    vfile.close();
    cfile.close();
    velocity.close();
    w.close();
}

void SimData::init_coulomb() {
    double a = 201116300000000;
    double b = 0.63661977236758138243;
    double qlim = config_.get_dk();
    double nullnull = 0.0;
    const double one_dk = qlim / 1e6;

    for (double kk = one_dk; kk < qlim; kk += one_dk) {
        nullnull += a * std::sqrt(1.0 / kk) * std::exp(-b * kk);
    }
    nullnull *= one_dk;

    for (int k = 0; k < config_.get_n_k(); k++) {
        for (int j = 0; j < config_.get_n_k(); j++) {
            Vcoul_[k][j] = nullnull;
            int q_ind = std::min(std::abs(k - j), config_.get_n_k() - std::abs(k - j));
            double q = q_ind * config_.get_dk();
            if (q > 0) {
                Vcoul_[k][j] = a * std::sqrt(1.0 / q) * std::exp(-b * q) * config_.get_dk();
            }
        }
    }
}