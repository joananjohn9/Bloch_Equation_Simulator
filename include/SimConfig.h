#ifndef SIM_CONFIG_H
#define SIM_CONFIG_H

#include <complex>
#include <string>
#include <vector>

// Define cmplx as an alias for std::complex<double>
typedef std::complex<double> cmplx;

class SimConfig {
public:
    // Physical constants
    static constexpr double q = 1.60218e-19;
    static constexpr double eV = 1.60218e-19;
    static constexpr double h_cut = 1.054571817e-34;
    static constexpr double T2 = 10e-15;
    static constexpr double T1 = 0;
    static constexpr double mu = 1.5 * q * 1e-10;
    static constexpr double pi = 3.14159265358979323846;
    static const cmplx i;

    // Constructor with command-line parsing
    SimConfig(int argc, char* argv[]);

    // Getters
    double get_F0() const { return F0_; }
    double get_E0() const { return E0_; }
    double get_a() const { return a_; }
    double get_wL() const { return wL_; }
    double get_E_gap() const { return E_gap_; }
    double get_Delta_E_v() const { return Delta_E_v_; }
    double get_Delta_E_c() const { return Delta_E_c_; }
    double get_Band_width() const { return Band_width_; }
    double get_t_start() const { return t_start_; }
    double get_t_end() const { return t_end_; }
    double get_dt() const { return dt_; }
    double get_two_dt() const { return two_dt_; }
    double get_dt2() const { return dt2_; }
    int get_n_t() const { return n_t_; }
    int get_n_k() const { return n_k_; }
    double get_dk() const { return dk_; }
    double get_two_dk() const { return two_dk_; }
    bool is_coulomb() const { return coulomb_; }
    bool is_gradient() const { return gradient_; }
    bool is_non_linear() const { return non_linear_; }
    const std::string& get_data_dir() const { return data_dir_; }
    const std::string& get_pfile() const { return pfile_; }
    const std::string& get_nfile() const { return nfile_; }
    const std::string& get_J_file() const { return J_file_; }
    const std::string& get_Jp_file() const { return Jp_file_; }
    const std::string& get_E_file() const { return E_file_; }
    const std::string& get_F_file() const { return F_file_; }
    double get_t0_DC() const { return t0_DC_; } // New getter for t0_DC
    double get_Dt_DC() const { return Dt_DC;} // Getter for DC field width

private:
    double F0_, E0_, a_, wL_, E_gap_, Delta_E_v_, Delta_E_c_, Band_width_;
    double t_start_, t_end_, dt_, two_dt_, dt2_;
    int n_t_, n_k_;
    double dk_, two_dk_;
    bool coulomb_, gradient_, non_linear_;
    std::string data_dir_, pfile_, nfile_, J_file_, Jp_file_, E_file_, F_file_;
    std::string status_coulomb_, status_gradient_, status_non_linear_;
    double t0_DC_; // New member for DC field t0
    double Dt_DC; // New member for DC field width

    void parse_args(int argc, char* argv[]);
};

#endif
