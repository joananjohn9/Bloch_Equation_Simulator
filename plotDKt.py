import os
import numpy as np
import matplotlib.pyplot as plt
import csv
import re
from post_process_2 import get_results_dir, extract_field_value, make_data_frame, find_tsv_file

# === Physical constants ===
e = 1.602176634e-19         # Elementary charge (C)
hbar = 1.054571817e-34      # Reduced Planck constant (J·s)
a = 4.8e-10                 # Lattice constant (m)
BZ_width = 2 * np.pi / a    # Brillouin zone width

def plotDK_t():
    # Physical constants (move inside to avoid scope error
    e = 1.602176634e-19         # Elementary charge (C)
    hbar = 1.054571817e-34      # Reduced Planck constant (J·s)
    a = 4.8e-10                 # Lattice constant (m)
    BZ_width = 2 * np.pi / a    # Brillouin zone width

    result_dirs = get_results_dir()
    

    for result_dir in result_dirs:

        match = re.search(r"Dt_DC_([0-9.]+)fs", result_dir)
        if not match:
            print(f"Skipping {result_dir} (Dt_DC not found)")
            continue

        Dt = float(match.group(1))


        for root, dirs, files in os.walk(result_dir):
            current_folder = os.path.basename(root)
            parent_folder = os.path.basename(os.path.dirname(root))
            grandparent_folder = os.path.basename(os.path.dirname(os.path.dirname(root)))

            # Extract parameter values from folder names
            optical_field = extract_field_value(parent_folder, "Optical")
            dc_field = extract_field_value(current_folder, "DC")
            dt_dc_value = extract_field_value(grandparent_folder, "Dt_DC")

            if optical_field is None or dc_field is None:
                continue

            print(f"[DEBUG] Dt_DC={dt_dc_value}, Optical={optical_field}, DC={dc_field}, Folder={root}")

            try:
                # Load data
                tsv_file = find_tsv_file(root, files)
                print(f"Checking directory {root}")
                print("Processing tsv file")
                data = make_data_frame(root, tsv_file)

                t = data["time"].to_numpy()              # Time in seconds
                E = data["Electric Field"].to_numpy()    # E_opt in MV/cm
                dt = t[1] - t[0]                          # Time step in seconds

                # Load DC field from file (also in MV/cm)
                DC_data = np.loadtxt(os.path.join(root, "DC_Field.dat"), delimiter="\t")
                DC = DC_data[:, 1]

                # Total field in V/m
                E_tot = (E + DC) * hbar  # Convert MV/cm → V/m

                # Compute Dk(t) in 1/m
                Dk = (e / hbar) * np.cumsum(E_tot * dt)

                

              
               




                # Wrap Dk into the first Brillouin zone: [-π/a, π/a]
                Dk_wrapped = (Dk + BZ_width / 2) % BZ_width - BZ_width / 2

                if dc_field != 0:
                  
                 output_dir = f"Dk_vs_time_E_opt{optical_field}"
                 output_path =  os.path.join(os.path.dirname(__file__), output_dir)
                 os.makedirs(output_path,exist_ok=True)
                 file_name = os.path.join(output_path,f"Dk_vs_t_{Dt}.dat")
                 file_name_wrapped = os.path.join(output_path,f"Dk_vs_t_wrapped_{Dt}.dat")
                 np.savetxt(
                     file_name,
                     np.column_stack((t,Dk)),
                     fmt="%.8e"
                 )
                 print(f"Saved file {file_name}")

                 np.savetxt(
                    file_name_wrapped,
                    np.column_stack((t,Dk_wrapped)),
                    fmt="%.8e"
                 )
                 print(f"Saved to file {file_name_wrapped}")
                
                else:
                    if optical_field !=0:
                         output_dir = f"Dk_vs_time_E_opt_with_DC_0_{optical_field}"
                         output_path =  os.path.join(os.path.dirname(__file__), output_dir)
                         os.makedirs(output_path,exist_ok=True)
                         file_name = os.path.join(output_path,f"Dk_vs_t_{Dt}.dat")
                         file_name_wrapped = os.path.join(output_path,f"Dk_vs_t_wrapped_{Dt}.dat")
                         np.savetxt(
                             file_name,
                             np.column_stack((t,Dk)),
                             fmt="%.8e"
                         )
                         print(f"Saved file {file_name}")
         
                         np.savetxt(
                            file_name_wrapped,
                            np.column_stack((t,Dk_wrapped)),
                            fmt="%.8e"
                         )
                         print(f"Saved to file {file_name_wrapped}")


                # Plot and save
                plt.figure(figsize=(12, 6))
                plt.plot(t * 1e15, Dk_wrapped, label="Wrapped Dk(t)")
                plt.axhline(np.pi / a, color='gray', linestyle=':', label="±π/a")
                plt.axhline(-np.pi / a, color='gray', linestyle=':')
                plt.xlabel("Time [fs]")
                plt.ylabel("D(k) [1/m]")
                plt.title("D(k)(t) Folded into First Brillouin Zone")
                plt.grid(True)
                plt.legend()
                plt.tight_layout()
                plt.savefig(os.path.join(root, "Dk_vs_time_wrapped.png"))
                plt.close()


                print(f"✅ Saved: {os.path.join(root, 'Dk_vs_time_wrapped.png')}")

                plt.figure(figsize=(12, 6))
                plt.plot(t * 1e15, Dk, label="Dk(t)")
                #plt.axhline(np.pi / a, color='gray', linestyle=':', label="±π/a")
                #plt.axhline(-np.pi / a, color='gray', linestyle=':')
                plt.xlabel("Time [fs]")
                plt.ylabel("D(k) [1/m]")
                plt.title("D(k)(t) vs time")
                plt.grid(True)
                plt.legend()
                plt.tight_layout()
                plt.savefig(os.path.join(root, "Dk_vs_time.png"))
                plt.close()

                print(f"✅ Saved: {os.path.join(root, 'Dk_vs_time.png')}")

            except Exception as e:
                print(f"❌ Failed in {root}: {e}")

if __name__ == "__main__":
    plotDK_t()
