#include "IOManager.h"
#include <iostream>
#include <fstream>
#include <complex>
#include <vector>
#include <iomanip>

IOManager::IOManager(const SimConfig& config) : config_(config) {
    dataFile_.open(config.get_data_dir());
    pFile_.open(config.get_pfile());
    nFile_.open(config.get_nfile());
    J_File_.open(config.get_J_file());
    Jp_File_.open(config.get_Jp_file());
    E_File_.open(config.get_E_file());
    F_File_.open(config.get_F_file());
}

IOManager::~IOManager() {
    dataFile_.close();
    pFile_.close();
    nFile_.close();
    J_File_.close();
    Jp_File_.close();
    E_File_.close();
    F_File_.close();
}

void IOManager::write_info() {
    std::ofstream info("Info.txt");
    std::cout << "Optical Field amplitude \t" << config_.get_E0() * 1e-8 << " MV/cm" << std::endl;
    info << "Optical Field amplitude \t" << config_.get_E0() * 1e-8 << " MV/cm" << std::endl;
    std::cout << "Static Field \t" << config_.get_F0() * 1e-8 * SimConfig::h_cut << " MV/cm" << std::endl;
    info << "Static Field \t" << config_.get_F0() * 1e-8 * SimConfig::h_cut << " MV/cm" << std::endl;
    std::cout << "Laser Frequency \t" << config_.get_wL() * SimConfig::h_cut / SimConfig::eV << " eV/h_cut" << std::endl;
    info << "Laser Frequency \t" << config_.get_wL() * SimConfig::h_cut / SimConfig::eV << " eV/h_cut" << std::endl;
    std::cout << "Dephasing Time \t" << SimConfig::T2 * 1e15 << " fs" << std::endl;
    info << "Dephasing Time \t" << SimConfig::T2 * 1e15 << " fs" << std::endl;
    std::cout << "Lattice Constant \t" << config_.get_a() << std::endl;
    info << "Lattice Constant \t" << config_.get_a() << std::endl;
    std::cout << "Coulomb Parameter a: \t" << 201116300000000 << std::endl;
    info << "Coulomb Parameter a: \t" << 201116300000000 << std::endl;
    std::cout << "Bandwidth : \t" << (config_.get_Delta_E_v() + config_.get_Delta_E_c()) / SimConfig::eV << " eV" << std::endl;
    info << "Bandwidth : \t" << (config_.get_Delta_E_v() + config_.get_Delta_E_c()) / SimConfig::eV << " eV" << std::endl;
    std::cout << "Energy Gap : \t" << (config_.get_E_gap() / SimConfig::eV) << " eV" << std::endl;
    info << "Energy Gap : \t" << (config_.get_E_gap() / SimConfig::eV) << " eV" << std::endl;
    info.close();
}

void IOManager::write_output(double time, const SimData& data) {
    std::complex<double> totalP = 0.0, totaln = 0.0, totalJ = 0.0, totalJp = 0.0;
    for (int j = 0; j < config_.get_n_k(); j++) {
        totalP += SimConfig::mu * (data.get_p()[data.get_my_count()[0] + j] +
                                   std::conj(data.get_p()[data.get_my_count()[0] + j]));
        totalJp += SimConfig::mu * (data.get_p()[data.get_my_count()[0] + data.get_NR()[j]] -
                                    data.get_p()[data.get_my_count()[0] + data.get_NL()[j]]) / config_.get_two_dt();
        totalJ += SimConfig::q * data.get_v_gr()[j] * data.get_p()[data.get_my_count()[1] + j];
        totaln += data.get_p()[data.get_my_count()[1] + j];
    }
    totalP /= config_.get_n_k();
    totaln /= config_.get_n_k();
    totalJ /= config_.get_n_k();
    totalJp /= config_.get_n_k();

    dataFile_ << time << "\t"
              << std::real(totalP) << "\t" << std::imag(totalP) << "\t"
              << std::real(totalJp) << "\t" << std::imag(totalJp) << "\t"
              << std::real(totalJ) << "\t" << std::imag(totalJ) << "\t"
              << std::real(totaln) << "\t" << std::imag(totaln) << "\t"
              << data.get_EE()[0] << "\n";
    pFile_ << time << "\t" << std::real(totalP) << "\t" << std::imag(totalP) << "\n";
    nFile_ << time << "\t" << std::real(totaln) << "\t" << std::imag(totaln) << "\n";
    J_File_ << time << "\t" << std::real(totalJ) << "\t" << std::imag(totalJ) << "\n";
    Jp_File_ << time << "\t" << std::real(totalJp) << "\t" << std::imag(totalJp) << "\n";
    E_File_ << time << "\t" << data.get_EE()[0] << "\n";
    F_File_ << time << "\t" << data.get_FF()[0] << "\n";
}

void save_matrix_format(const std::string& filename, 
                        const std::vector<std::vector<std::complex<double>>>& quantity, 
                        const SimData& data, 
                        const std::vector<double>& t_values) 
{
    std::ofstream file(filename);
    file << std::fixed << std::setprecision(8);

    const std::vector<double>& k_values = data.get_kk(); // Correct k-grid access

    // Write header
    file << "t";
    for (const auto& k : k_values) {
        file << "\t" << k;
    }
    file << "\n";

    // Write data rows
    for (size_t i = 0; i < t_values.size(); ++i) {
        file << t_values[i];
        for (size_t j = 0; j < k_values.size(); ++j) {
            file << "\t" << std::abs(quantity[i][j]);  // Or .real(), .imag() based on need
        }
        file << "\n";
    }

    file.close();
}