import os
# import subprocess  # Uncomment if you use run_script again
from collections import defaultdict
from loader import find_tsv_file, make_data_frame
from analyzer import extract_core_data, compute_fft, extract_SHG_peak
from utils import extract_field_value
import matplotlib.pyplot as plt
import numpy as np
from writer import write_vectors

def process_simulation_dir(dir_path,
                           apply_window=True,
                           window_type="blackman",
                           zero_padding_factor=4,
                           enable_fft=True,
                           output_base_dir="."):
    shg_results = defaultdict(list)
    shg_results_J = defaultdict(list)
    shg_results_I = defaultdict(list) 
    n_max_results = defaultdict(list)
    

    for root, dirs, files in os.walk(dir_path):
        try:
            parent_folder = os.path.basename(os.path.dirname(root))
            current_folder = os.path.basename(root)

            optical_field = extract_field_value(parent_folder, "Optical")
            dc_field = extract_field_value(current_folder, "DC")

            if optical_field is None or dc_field is None:
                continue

            print(f"\n🔍 Processing: Optical={optical_field} | DC={dc_field}")

            tsv_file = find_tsv_file(root, files)
            if not tsv_file:
                print(f"[WARN] No .tsv file found in {root}")
                continue

            data = make_data_frame(root, tsv_file)
            if data is None:
                continue

            # --- Analysis ---
            t, P, E, J, n = extract_core_data(root,data)
            dt = t[1] - t[0]

            total_nmax = np.max(n)

            if enable_fft:
                # --- FFT for Polarization ---
                freq, energy_eV, P_w = compute_fft(P, dt, window_type, zero_padding_factor)
                scaled_energy = energy_eV / 0.162
                write_vectors(root, "fft_P", E=scaled_energy, real=P_w.real, imag=P_w.imag, abs=abs(P_w))
                shg_peak,Energy_at_peak = extract_SHG_peak(scaled_energy, P_w, harmonic=2)
            
                if shg_peak is not None:
                    shg_results[dc_field].append((optical_field, shg_peak))
                   
                

                # --- FFT for Current ---
                freq_J, energy_eV_J, J_w = compute_fft(J, dt, window_type, zero_padding_factor)
                scaled_energy_J = energy_eV_J / 0.162
                write_vectors(root, "fft_J", E=scaled_energy_J, real=J_w.real, imag=J_w.imag, abs=abs(J_w))
                shg_peak_J, Energy_at_peak_J = extract_SHG_peak(scaled_energy_J, J_w, harmonic=2)
                
                if shg_peak_J is not None:
                    shg_results_J[dc_field].append((optical_field, shg_peak_J))

                # --- Finding I_rad ---
                I_rad = I_rad = (freq * freq * P_w  + 1j*freq*J_w) * (freq * freq * P_w  + 1j*freq*J_w)
                write_vectors(root,"fft_I_rad",E=scaled_energy,real=I_rad.real,imag=I_rad.imag, abs= abs(I_rad))
                shg_peak_I, Energy_at_peak_I = extract_SHG_peak(scaled_energy,I_rad,harmonic=2)
                if shg_peak_I is not None:
                    shg_results_I[dc_field].append((optical_field ,shg_peak_I))
                

                n_max_results[dc_field].append((optical_field,total_nmax))
                # --- Plotting --- 
                plt.figure(figsize=(16,9))
                plt.plot(scaled_energy_J,np.log(np.abs(J_w)))
                plt.plot(Energy_at_peak_J,np.log(np.abs(shg_peak_J)),"ro")
                plt.grid(True)
                plt.xlim(0,10)
                plt.xlabel("Scaled energy [e.V]")
                plt.ylabel(r"$J(\omega)$")
                plt.savefig(f"{root}/J(w) vs Scaled Energy (log scale).png")
                plt.close()

                plt.figure(figsize=(16,9))
                plt.plot(scaled_energy,np.log(np.abs(P_w)))
                plt.plot(Energy_at_peak,np.log(np.abs(shg_peak)),"ro")
                plt.grid(True)
                plt.xlim(0,10)
                plt.xlabel("Scaled energy [e.V]")
                plt.ylabel(r"$P(\omega)$")
                plt.savefig(f"{root}/P(w) vs Scaled Energy (log scale).png")
                plt.close()


                plt.figure(figsize=(16,9))
                plt.plot(scaled_energy,np.log(np.abs(I_rad)))
                plt.plot(Energy_at_peak_I,np.log(np.abs(shg_peak_I)),"ro")
                plt.grid(True)
                plt.xlim(0,10)
                plt.xlabel("Scaled energy [e.V]")
                plt.ylabel(r"$I_{rad}(\omega)$")
                plt.savefig(f"{root}/I_rad vs Scaled Energy (log scale).png")
                plt.close()


                plt.figure(figsize=(16, 9))
                plt.plot(t, E, label="E_opt")
                #plt.plot(t, DC*100,label="DC = 0.1MV/cm")
                plt.xlabel("Time [fs]")
                plt.ylabel("Field [a.u]")
                plt.legend()
                plt.grid(True)
                plt.savefig(f"{root}/E(t).png")
                plt.close()

                plt.figure(figsize=(16, 9))
                plt.plot(t, P)
                plt.xlabel("Time [fs]")
                plt.ylabel("P(t) [a.u]")
                plt.grid(True)
                plt.savefig(f"{root}/P(t).png")
                plt.close()

                


            # --- Optional external script calls ---
            # run_script(root, "tukey_window.py", "P.dat")
            # run_script(root, "gabor.py", "P.dat")

        except Exception as e:
            print(f"[ERROR] {root}: {e}")

    # --- Save SHG results ---
    # --- Save grouped SHG results ---
    
    
    
    
    for dc_field, results in shg_results.items():
        results.sort()
        summary_files_P = os.path.join(output_base_dir,f"SHG_Peak_vs_Optical_Field_P_DC_{dc_field:.3f}.dat")
        with open(summary_files_P, "w") as f:
            for field, peak in results:
                f.write(f"{field:.4f}\t{peak:.6e}\n")

    for dc_field, results in shg_results_J.items():        
        results.sort()
        summary_files_J = os.path.join(output_base_dir,f"SHG_Peak_vs_Optical_Field_J_DC_{dc_field:.3f}.dat")
        with open(summary_files_J, "w") as f:
            for field, peak in results:
                f.write(f"{field:.4f}\t{peak:.6e}\n")

    for dc_field, results in shg_results_I.items():
        results.sort()
        summary_files_I = os.path.join(output_base_dir,f"SHG_Peak_vs_Optical_Field_I_DC_{dc_field:.3f}.dat")
        with open(summary_files_I, "w") as f:
            for field, peak in results:
                f.write(f"{field:.4f}\t{peak:.6e}\n")

    for dc_field, results in n_max_results.items():
        summary_files_n = os.path.join(output_base_dir,f"total_n_max_{dc_field:.3f}.dat")
        results.sort()
        with open(summary_files_n, "w") as f:
            for field, peak in results:
                f.write(f"{field:.4f}\t{peak:.6e}\n")


