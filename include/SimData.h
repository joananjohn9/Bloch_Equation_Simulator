#ifndef SIM_DATA_H
#define SIM_DATA_H

#include "SimConfig.h"
#include <vector>
#include <complex>

class SimData {
public:
    std::vector<std::vector<std::complex<double>>> p_values;  // Stores p(k, t) matrix
    std::vector<std::vector<std::complex<double>>> n_values;  // Stores n(k, t) matrix
    std::vector<double> t_values; 
    SimData(const SimConfig& config);

    // Getters (const versions)
    const std::vector<double>& get_E_v() const { return E_v_; }
    const std::vector<double>& get_E_c() const { return E_c_; }
    const std::vector<double>& get_w_k() const { return w_k_; }
    const std::vector<double>& get_kk() const { return kk_; }
    const std::vector<double>& get_v_gr() const { return v_gr_; }
    const std::vector<std::complex<double>>& get_p() const { return p_; }
    const std::vector<std::complex<double>>& get_p_aux() const { return p_aux_; }
    const std::vector<std::complex<double>>& get_k_1() const { return k_1_; }
    const std::vector<std::complex<double>>& get_k_2() const { return k_2_; }
    const std::vector<std::complex<double>>& get_k_3() const { return k_3_; }
    const std::vector<std::complex<double>>& get_k_4() const { return k_4_; }
    const std::vector<int>& get_NL() const { return NL_; }
    const std::vector<int>& get_NR() const { return NR_; }
    const std::vector<std::vector<double>>& get_Vcoul() const { return Vcoul_; }
    const std::vector<double>& get_EE() const { return EE_; }
    const std::vector<double>& get_FF() const { return FF_; }
    const int* get_my_count() const { return my_count_; }

    // Non-const getters (if needed elsewhere)
    std::vector<double>& get_E_v() { return E_v_; }
    std::vector<double>& get_E_c() { return E_c_; }
    std::vector<double>& get_w_k() { return w_k_; }
    std::vector<double>& get_kk() { return w_k_; }
    std::vector<double>& get_v_gr() { return v_gr_; }
    std::vector<std::complex<double>>& get_p() { return p_; }
    std::vector<std::complex<double>>& get_p_aux() { return p_aux_; }
    std::vector<std::complex<double>>& get_k_1() { return k_1_; }
    std::vector<std::complex<double>>& get_k_2() { return k_2_; }
    std::vector<std::complex<double>>& get_k_3() { return k_3_; }
    std::vector<std::complex<double>>& get_k_4() { return k_4_; }
    std::vector<int>& get_NL() { return NL_; }
    std::vector<int>& get_NR() { return NR_; }
    std::vector<std::vector<double>>& get_Vcoul() { return Vcoul_; }
    std::vector<double>& get_EE() { return EE_; }
    std::vector<double>& get_FF() { return FF_; }

    void initialize();
    void set_kgrid();
    void init_coulomb();

private:
    std::vector<double> E_v_, E_c_, w_k_, kk_, v_gr_;
    std::vector<std::complex<double>> p_, p_aux_, k_1_, k_2_, k_3_, k_4_;
    std::vector<int> NL_, NR_;
    std::vector<std::vector<double>> Vcoul_;
    std::vector<double> EE_, FF_;
    int my_count_[2];
    const SimConfig& config_;
};

#endif