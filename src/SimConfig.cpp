#include "SimConfig.h"
#include <cstring>
#include <cstdlib>
#include <iostream>

const cmplx SimConfig::i(0, 1);

SimConfig::SimConfig(int argc, char* argv[]) {
    // Initialize defaults
    F0_ = 1.0 * 1e6 / 1e-2 / h_cut;
    E0_ = 1.0 * 1e6 / 1e-2;
    a_ = 4.8e-10;
    wL_ = (1.62 / 1) * eV / h_cut;
    E_gap_ = 1.62 * eV;
    Delta_E_v_ = 1.22 * 0.15 * eV;
    Delta_E_c_ = 1.22 * 0.85 * eV;
    Band_width_ = (Delta_E_v_ + Delta_E_c_) / eV;
    t_start_ = -1000e-15;
    t_end_ = 2000e-15;
    dt_ = 5.0e-18;
    two_dt_ = 2 * dt_;
    dt2_ = dt_ / 2;
    n_t_ = static_cast<int>((t_end_ - t_start_) / dt_);
    n_k_ = 1000;
    dk_ = 2 * pi / n_k_;
    two_dk_ = 2 * dk_;
    coulomb_ = false;
    gradient_ = false;
    non_linear_ = false;
    data_dir_ = "Data";
    pfile_ = "P_total";
    nfile_ = "n_t";
    J_file_ = "J";
    Jp_file_ = "J_p";
    E_file_ = "Electric_Field";
    F_file_ = "DC_Field.dat";
    status_coulomb_ = " Coulomb Off";
    status_gradient_ = " Without Gradient";
    status_non_linear_ = " Linear";
    t0_DC_ = -450e-15; // Default t0 for DC field
    Dt_DC = 100e-15; // Default Dt for DC field

    parse_args(argc, argv);
}

void SimConfig::parse_args(int argc, char* argv[]) {
    while (*(++argv)) {
        if (!strcmp(*argv, "-Coulomb")) {
            coulomb_ = true;
            status_coulomb_ = " Coulomb ON";
            data_dir_ += " Coulomb ON";
            pfile_ += " Coulomb ON";
            nfile_ += " Coulomb ON";
            J_file_ += " Coulomb ON";
            Jp_file_ += " Coulomb ON";
            E_file_ += " Coulomb ON";
        }
        else if (!strcmp(*argv, "-Gradient")) {
            gradient_ = true;
            status_gradient_ = " With Gradient";
            data_dir_ += " With Gradient";
            pfile_ += " With Gradient";
            nfile_ += " With Gradient";
            J_file_ += " With Gradient";
            Jp_file_ += " With Gradient";
            E_file_ += " With Gradient";
        }
        else if (!strcmp(*argv, "-Non_Linear")) {
            non_linear_ = true;
            status_non_linear_ = " Non Linear";
            data_dir_ += " Non Linear";
            pfile_ += " Non Linear";
            nfile_ += " Non Linear";
            J_file_ += " Non Linear";
            Jp_file_ += " Non Linear";
            E_file_ += " Non Linear";
        }
        else if (!strcmp(*argv, "-F0")) {
            F0_ *= atof(*(++argv));
        }
        else if (!strcmp(*argv, "-wL")) {
            wL_ = atof(*(++argv)) * eV / h_cut;
        }
        else if (!strcmp(*argv, "-E_gap")) {
            E_gap_ = atof(*(++argv)) * eV;
        }
        else if (!strcmp(*argv, "-Lattice")) {
            a_ = atof(*(++argv)) * 1e-10;
        }
        else if (!strcmp(*argv, "-E_opt")) {
            E0_ = atof(*(++argv)) * 1e6 / 1e-2;
        }
        else if (!strcmp(*argv, "-t0_DC")) {
            t0_DC_ = atof(*(++argv)) * 1e-15; // Input in femtoseconds, convert to seconds
        }

        else if (!strcmp(*argv, "-Dt_DC")){
            Dt_DC = atof(*(++argv)) * 1e-15 ; //input in femtoseconds, convert to seconds
        }

        else {
            std::cerr << "Unknown flag: " << *argv << std::endl;
            exit(-1);
        }
    }

    data_dir_ += ".tsv";
    pfile_ = "P.dat";
    nfile_ += ".dat";
    J_file_ += ".dat";
    Jp_file_ += ".dat";
    E_file_ += ".dat";
}
