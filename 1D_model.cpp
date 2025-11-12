#include <iostream>
#include <complex>
#include <vector>
#include <fstream>
#include <string>
#include <algorithm>
#include <filesystem>

// ========================================================
// Type Definitions
using cmplx = std::complex<double>;
using double_vec = std::vector<double>;
using cmplx_vec = std::vector<cmplx>;
using ofstream = std::ofstream;
using std::endl;
using std::cout;
using std::cin;
using matr_double = std::vector<std::vector<double>>;
constexpr cmplx i(0.0, 1.0);

// Templates
template <typename T>
void fill_vec(std::vector<T>& vec, const T& value)
{
    std::fill(vec.begin(), vec.end(), value);
}

// ========================================================
// Fundamental Physical Constants (SI Units)
namespace phys {
    constexpr double q      = 1.60218e-19;       // Elementary charge (C)
    constexpr double eV     = 1.60218e-19;       // Electron volt (J)
    constexpr double h_cut  = 1.054571817e-34;   // Reduced Planck's constant (J·s)
    constexpr double pi     = 3.14159265358979323846;
    constexpr double fs     = 1e-15;             // Femtosecond (s)
}

// ========================================================
// Material and Simulation Constants
namespace sim {
    constexpr double T2     = 10 * phys::fs;             // Dephasing time
    constexpr double T1     = 0;                         // Relaxation time
    constexpr double mu     = 1.5 * phys::q * 1e-10;     // Dipole moment (C·m)
    double a      = 4.8e-10;                   // Lattice constant (m)
    constexpr double aa     = 201116300000000;               // Coulomb constant (arbitrary unit?)

    double E_gap  = 1.62 * phys::eV;
    double wL     = (E_gap / 10.0) / phys::h_cut;

    double F0     = 1e6 / 1e-2 / phys::h_cut;  // Optical field (in V/m/ħ)
    double E0     = 1e6 / 1e-2;                // Static field (in V/m)

    constexpr double Delta_E_v = 1.22 * 0.15 * phys::eV;
    constexpr double Delta_E_c = 1.22 * 0.85 * phys::eV;
    constexpr double Band_width = (Delta_E_v + Delta_E_c) / phys::eV;

    constexpr int n_k = 1000;
    constexpr double dk = 2.0 * phys::pi / n_k;
    constexpr double two_dk = 2.0 * dk;

    constexpr double t_start = -1000.0 * phys::fs;
    constexpr double t_end   =  2000.0 * phys::fs;
    constexpr double dt      = 0.005 * phys::fs;
    constexpr double two_dt  = 2.0 * dt;
    constexpr double half_dt = 0.5 * dt;

    int n_t = static_cast<int>((t_end - t_start) / dt);
}

// ========================================================
// I/O File Names
namespace files {
    std::string Data     = "Data";
    std::string Infofile = "Info.txt",
                pfile = "P.dat",
                nfile = "n_t.dat",
                J_file = "J.dat",
                Jp_file = "J_p.dat",
                E_file =  "Electric_Field.dat",
                F_file = "DC_Field.dat";

}

// ========================================================
// Feature Flags
namespace flags {
    bool Coulomb     = false;
    bool Gradient    = false;
    bool non_linear  = false;
}

// ========================================================
// Vectors needed (doubles)

double_vec E_v(sim::n_k),   //Energies of valence band
           E_c(sim::n_k),   //Energy of Conduction band
           w_k(sim::n_k),   // Angular frequencies
           kk(sim::n_k),    // Wave vector
           v_gr(sim::n_k),  //group velocity
           EE(3),           //Electric field instant value
           FF(3);   //DC field instant value


cmplx_vec  k_1(2*sim::n_k), 
           k_2(2*sim::n_k),
           k_3(2*sim::n_k),
           k_4(2*sim::n_k);

//Vectors needed (complex)
cmplx_vec p(2 * sim::n_k), p_aux(2 * sim::n_k);

int NL[sim::n_k], NR[sim::n_k];
int my_count[2];
matr_double Vcoul = matr_double(sim::n_k, double_vec(sim::n_k));


// ========================================================
// Function Declarations 

void init(void);
void info();
void set_kgrid(void);
void set_E(double time);
void set_F(double time);
void init_coulomb(void);//function to set potential interaction and coloumb
void deriv(double E, double F, cmplx_vec &p, cmplx_vec &dpdt, double_vec &w_k , double t );
void RK4(double t);
// ========================================================
// Main Entry
int main(int argc, char *argV[]) {

    while(*(++argV))
    {
        if ( !strcmp( *(argV), "-Coulomb"))
        {
            flags::Coulomb = true;

        }

        else if (! strcmp( *(argV), "-Gradient"))
        {
            flags::Gradient = true;
        }

        else if( !strcmp( *(argV), "-Non_Linear"))
        {
            flags::non_linear = true;
        }

        else if (!strcmp(*(argV), "-F0"))
        {
            double argF = atof(*(++argV));
            sim::F0 = sim::F0*argF;
        }

        else if (!strcmp(*(argV), "-wL"))
        {
            double argWL =  atof(*(++argV));
            sim::wL = argWL * phys::eV / phys::h_cut;
        }
        else if (!strcmp(*(argV), "-E_gap"))
            {
                double argE_gap = atof(*(++argV));
                sim::E_gap = argE_gap*phys::eV;
            }
        else if (!strcmp(*(argV), "-Lattice"))
            {
                double argLatt = atof(*(++argV));
                sim::a = argLatt*1e-10;
            }
            
            else if (!strcmp(*(argV), "-E_opt")) //Optical Field strength in MV/cm
            {
            	double argE_opt = atof(*(++argV));
            	sim::E0 = argE_opt*1e6/1e-2;
            }

        else 
            {
                std::cerr<<"Unknown flag"<< *(argV)<<endl;


                exit(-1);
            }

    }

    files::Data += ".dat";

    info();
    init();
    init_coulomb();
    set_kgrid();

    ofstream dataFile(files::Data),
             pFile(files::pfile),
             nFile(files::nfile),
             E_file(files::E_file),
             Jfile(files::J_file);
    
    for (double time = sim::t_start; time < sim::t_end; time+=sim::Dt)
    {
        set_E(time);
        set_F(time);

        //Initializing Macroscopic values
        cmplx totalP (0.0,0.0);
        cmplx totaln (0.0,0.0);
        cmplx totalJ (0.0,0.0);
        cmplx totalJp (0.0,0.0);

         for(int j = 0 ;  j< sim::n_k ; j++)
            {
                totalP +=  sim::mu*(p[my_count[0]+j] + conj(p[my_count[0]+j]));
                totalJp += sim::mu * ( p[ my_count[0] + NR[j] ] - p[ my_count[0] + NL[j] ] )/sim::two_dt;
                totalJ +=  phys::q * v_gr[j] * p[my_count[1]+j];
                totaln += p[my_count[1]+j];
            }

        totalP /= sim::n_k;
        totaln /= sim::n_k;
        totalJ /= sim::n_k ;
        totalJp /=sim:: n_k;

        dataFile << time << "\t"
                 << real(totalP) << "\t" << imag(totalP) << "\t"
                 << real(totalJp) << "\t" << imag(totalJp) << "\t"
                 << real(totalJ) << "\t" << imag(totalJ) << "\t"
                 << real(totaln) << "\t" << imag(totaln) << "\t"
                 << EE[0] << "\n";

        pFile << time << "\t" 
                  << real(totalP) << "\t" 
                  << imag(totalP) << "\n"; 
        
        nFile<<time<<"\t" 
                <<real(totaln)<<"\t"
                <<imag(totaln)<<"\n";
                
        Jfile<<time<<"\t" 
                <<real(totalJ)<<"\t"
                <<imag(totalJ)<<"\n";

        E_file<<time <<"\t" <<EE[0]<<"\n";

        RK4(time);



        
    }

    dataFile.close();
    pFile.close();
    nFile.close();
    Jfile.close();
    E_file.close();

    
    

   return 0; // You can start simulation logic here.
}


// =========================================================

//Function Definition 

// Initiating function
void init(void){
    
    // Initializing left and right neighbours 

    for (int k = 0 ; k < sim::n_k; k++)
    {
        NL[k] = (k == 0) ? sim::n_k - 1 : k-1;
        NR[k] = (k == sim::n_k-1) ? 0 : k+1 ;
    }

    fill_vec(p,cmplx(0.0,0.0));
    fill_vec(p_aux,cmplx(0.0,0.0));
    fill_vec(k_1,cmplx(0.0,0.0));
    fill_vec(k_2,cmplx(0.0,0.0));
    fill_vec(k_3,cmplx(0.0,0.0));
    fill_vec(k_4,cmplx(0.0,0.0));





    
    //count
    my_count[0]= 0 * sim::n_k;
    my_count[1] = 1 * sim::n_k;
    
    

}

//Info-writing function
void info()
{
    ofstream info(files::Infofile) ;
    
    //optical field
        cout<<"Optical Field amplitude \t" << sim::E0*1e-8 <<" MV/cm"<<endl;
        info<<"Optical Field amplitude \t" << sim::E0*1e-8 <<" MV/cm"<<endl;

        //DC field
        cout<< "Static Field \t"<< sim::F0*1e-8*phys::h_cut << " MV/cm" <<endl;
        info<< "Static Field \t"<< sim::F0*1e-8*phys::h_cut << " MV/cm" <<endl;


        //Laser frequency
        cout<<"Laser Frequency \t"<<sim::wL*phys::h_cut/phys::eV<<" eV/h_cut"<<endl;
        info<<"Laser Frequency \t"<<sim::wL*phys::h_cut/phys::eV<<" eV/h_cut"<<endl;

        //Dephasing time
        cout<< "Dephasing Time \t" <<sim::T2*1e15 << " fs" <<endl;
        info<< "Dephasing Time \t" <<sim::T2*1e15 << " fs" <<endl;

        //Lattice Constant
        cout<<"Lattice Constant \t" << sim::a << endl;
        info<<"Lattice Constant \t" << sim::a << endl;

        //Coulomb Parameters
        cout<<"Coulomb Parameter a: \t" << sim::aa <<endl;
        info<<"Coulomb Parameter a: \t" << sim::aa<<endl;


        //Bandwidth 
        cout<<"Bandwidth : \t" << ( sim::Delta_E_v + sim::Delta_E_c)/phys::eV <<"ev"<<endl;
        info<<"Bandwidth : \t" << ( sim::Delta_E_v + sim::Delta_E_c)/phys::eV <<"ev"<<endl;

        cout<<"Energy Gap : \t" << (sim::E_gap/phys::eV) <<"eV" <<endl;
        info<<"Energy Gap : \t" << (sim::E_gap/phys::eV) <<"eV" <<endl;



        info.close();

}


// Function to set kgrid
void set_kgrid(void){

    ofstream kfile("K_values.dat");
    ofstream cfile("Conduction_Band.dat");
    ofstream vfile("Valence_Band.dat");
    ofstream velocity("velocity.dat");
    ofstream w("W.dat");

    for(int k_index=0; k_index < sim::n_k; k_index++){

        //kvalues
        kk[k_index] = (k_index*2*phys::pi/(sim::n_k) - phys::pi); // divides the values from -pi/a to pi/a to n_k equal parts
        kfile << kk[k_index] << endl;

            // valence band energies
        E_v[k_index] = sim::Delta_E_v/2*(cos(kk[k_index]) - 1);
        vfile << E_v[k_index] << endl;

            // conduction band 
        E_c[k_index] = sim::Delta_E_c/2*(1 - cos(kk[k_index]) ) + sim::E_gap;
        cfile << E_c[k_index] << endl;

            // Angular Frequency
        w_k[k_index] = (sim::E_c[k_index] - sim::E_v[k_index]) / phys::h_cut; // Angular frequency in Hz
        w<<w_k[k_index]*phys::h_cut<<endl; // *eV converts every energies to Joules and h_cut is in Joules/Hz so value of w_ks will be Hz
        }
        for(int j = 0 ;  j <sim::n_k ; j++)
        {
            v_gr[j] = sim::a * (w_k[NR[j]] - w_k[NL[j]]) / sim::two_dk;
            velocity<<v_gr[j]<<endl;
        }

    kfile.close();
    vfile.close();
    velocity.close();
    cfile.close();
    w.close();
}

//For setting Electric field
void set_E(double time){

    double t1 = time, t2 = time + sim::half_dt, t3 = sim::half_dt;

    double t_start = -500e-15;
    double t_end = 500e-15;
    double edge_width = 50e-15;

    //Box 
    auto box_envelope = [&] (double t){
        double rise = 0.5 * (1 + std::tanh((t - t_start) / edge_width));
        double fall = 0.5 * ( 1 - std::tanh((t-t_end) / edge_width ));
        return rise*fall;
    };

    EE[0] =  sim::E0 * box_envelope(t1) * std::cos(sim::wL * t1) / phys::h_cut;
    EE[1] =  sim::E0 * box_envelope(t2) * std::cos(sim::wL * t2) / phys::h_cut;
    EE[2] =  sim::E0 * box_envelope(t3) * std::cos(sim::wL * t3) / phys::h_cut;

}

//For setting DC Field
void set_F(double time){

    double t1 = time, t2 = time+ sim::half_dt, t3 = time + sim::dt;

    double t0 = 0,
           Dt = 200e-15,
           num1 = t1-t0,
           num2 = t2-t0,
           num3 = t3 - t0;

    FF[0] = sim::F0 * exp(-(num1 * num1)/ (Dt*Dt));
    FF[1] = sim::F0 * exp(-(num2 * num2)/ (Dt*Dt));
    FF[2] = sim::F0 * exp(-(num3 * num3)/ (Dt*Dt));   

}


// Function to initalize coulomb interaction
void init_coulomb(void){

    double b = 0.63661977236758138243;

    constexpr double qlim = sim::dk;
    double nullnull = 0.0;
    constexpr double one_dk = qlim /1e6;

    //Integrating?
    for(double kk = one_dk; kk< qlim; kk+=one_dk)
    {
        nullnull += sim::aa*std::sqrt(1.0/kk)*exp(-b*kk);
    }

    nullnull *= one_dk; //scaling

    for(int k = 0 ; k < sim::n_k; k++){

        for(int j = 0; j < sim::n_k; j++)
        {
            Vcoul[k][j] = nullnull;

            int q_ind = std::min(std::abs(k-j), sim::n_k - std::abs(k-j));
            double qq = q_ind* sim::dk;

            if(qq >0)
            {
                Vcoul[k][j] = sim::aa*std::sqrt(1.0/qq)*exp(-b*qq)*dk;
            }
        }
    }

    

}



// Function to make derivative (helper)
void deriv(double E, double F, cmplx_vec &p, cmplx_vec &dpdt, double_vec &w_k , double t ){


    double E_tot = E+F;

    for (int k = 0; k < sim::n_k ; k++){
        
        //Start with basic generalised Rabi frequency without coulomb
        cmplx gR = sim::mu* E_tot;

        //Apply Coulomb interaction if coulomb is true

        if (flags::Coulomb)
        {
            for (int j =0 ; j < sim::n_k ; j++)
            {
                gR += Vcoul[k][j] * p[my_count[0]+j];
            }
        }

        //Calculate the rate of change of polarization 

        dpdt[my_count[0]+k] = - i * w_k[k] * p[my_count[0] +k] + i* gR*(1.0 - 2.0 * p[my_count[1]+k]) - p[my_count[0]+k]/sim::T2;

        if(flags::Gradient)
        {
            dpdt[my_count[0]+k] += sim::a*phys::q*E_tot*(p[ my_count[0] + NR[k] ] - p[ my_count[0] + NL[k] ])/sim::two_dk; //adding Gradient part to the p values

        }

        if(flags::non_linear)
        {
         dpdt[my_count[1] + k ] = -2.0*imag( gR* (conj( p[ my_count[0] + k ] ) ) ); //non-linear part    
        }

        if(flags::Gradient && flags::non_linear)
        {
            dpdt[my_count[1] + k ] += sim::a * phys::q * E_tot * (p[my_count[1]+NR[k]] - p[my_count[1]+NL[k]])/sim::two_dk;
        }
    }



}


void RK4(double t)
{
    deriv(EE[0],FF[0],p,k_1,w_k, t);

    for(int j = 0; j < 2 *sim::n_k; j++)
        {
            p_aux[j] = p[j] + sim::half_dt * k_1[j];
        }

    deriv(EE[1], FF[1], p_aux, k_2, w_k, t); // @ t+dt/2

        for(int j = 0; j < 2 * sim::n_k; j++)
        {
            p_aux[j] = p[j] + sim::half_dt * k_2[j];
        }

    deriv(EE[1], FF[1], p_aux, k_3, w_k, t); // @ t+dt/2

        for(int j = 0; j < 2 * sim::n_k; j++)
        {
            p_aux[j] = p[j] + sim::half_dt * k_3[j];
        }

    
    deriv(EE[2], FF[2],p_aux, k_4, w_k, t); // @ t+dt

        for(int j = 0; j < 2 *sim:: n_k; j++)
        {
            p[j] = p[j] + (sim::dt/6.0) * (k_1[j] + 2.0 * k_2[j] + 2.0 * k_3[j] + k_4[j]);
        }


}
