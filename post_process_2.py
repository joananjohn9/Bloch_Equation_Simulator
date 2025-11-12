import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import csv
import re
import subprocess
from scipy.signal import stft
from scipy.ndimage import gaussian_filter1d
from joblib import Parallel, delayed
from multiprocessing import Pool
from tqdm import tqdm
from scipy.signal.windows import gaussian
from scipy.fft import fft, fftfreq, fftshift
from collections import defaultdict
import sys

SHG_peak_results_P = defaultdict(list)
SHG_peak_results_J = defaultdict(list)
SHG_peak_results_I = defaultdict(list)




def get_results_dir(base_path):
    print("Processing in directory:", os.path.abspath(base_path))
    result_dirs = [
        os.path.join(base_path, d)
        for d in os.listdir(base_path)
        if d.lower().startswith("simulation") and os.path.isdir(os.path.join(base_path, d))
    ]
    if not result_dirs:
        raise FileNotFoundError("No Simulation Directories found in: " + base_path)
    return result_dirs



    






def extract_field_value(folder_name, field_type):
    try:
        pattern = fr"{field_type}[_]field[_]([\d\.]+)"
        match = re.search(pattern, folder_name, re.IGNORECASE)
        return float(match.group(1)) if match else None
    except Exception as e:
        print(f"Error extracting {field_type} field from {folder_name}: {str(e)}")
        return None

def process_simulation_dir(dir):
    for root, dirs, files in os.walk(dir):
        try:
            current_folder = os.path.basename(root)
            parent_folder = os.path.basename(os.path.dirname(root))
            optical_field = extract_field_value(parent_folder, "Optical") if "Optical" in parent_folder else None
            dc_field = extract_field_value(current_folder, "DC") if "DC" in current_folder else None
            if optical_field is None:
                print("Skipping folder without optical field...")
                continue
            if dc_field is None:
                print("Skipping folder without DC field ...")
            print(f"Processing optical field {optical_field} | DC field {dc_field}")
            tsv_file = find_tsv_file(root, files)
            if tsv_file is None:
                print("Error can't find tsv file")
                break
            print(f"Found tsv file {tsv_file}")
            data = make_data_frame(root, tsv_file)
            if data is None:
                print("Error in tsv file")
            process_and_plot(root, data,optical_field,dc_field)
        except Exception as e:
            print(f"Unexpected Error in {root}: {str(e)}")

        run_script(root, "tukey_window.py","P.dat")
        run_script(root, "gabor.py","P.dat")




            


def run_script(root, script_name,data_file):
    script_path = os.path.join(root,script_name)
    data_path = os.path.join(root, data_file)
    if os.path.exists(script_name) and os.path.exists(data_file):
        print(f"Running {script_name} in {root}")
        try:
            subprocess.run(["python", script_name, data_file], cwd=root, check=True)
        except subprocess.CalledProcessError as e:
            print(f"Failed to run {script_name} in {root} : {e}")
    else:
        print(f"Missing {script_name} or {data_file}, skipping")
    

def find_tsv_file(file_path, files):
    print(f"Checking directory {file_path}") 
    return next((f for f in files if f.lower().endswith(".tsv")), None)

def make_data_frame(root, tsv_file):
    tsv_path = os.path.join(root, tsv_file)
    print("Processing tsv file")    
    try:
        data = pd.read_csv(tsv_path, delimiter="\t", header=None, names=[
            'time', 'real_totalP', 'imag_totalP', 'real_totalJp', 'imag_totalJp', 
            'real_totalJ', 'imag_totalJ', 'real_totaln', 'imag_totaln', 'Electric Field'])
        return data 
    except Exception as e:
        print(f"Error making data frame {str(e)} ")
        return None



def process_and_plot(root, data,optical_field,dc_field):

    print(f"Processing data at {root}")
    t = data["time"].astype(np.float64).to_numpy()
    P_total = data["real_totalP"].astype(np.float64).to_numpy()
    E = data["Electric Field"].astype(np.float64).to_numpy()
    J = data["real_totalJ"].astype(np.float64).to_numpy()
    h = 4.135667696e-15 #Planck's constant in eV s


    dt = t[1] - t[0]
    fs = 1/dt


    DC_field_data = np.loadtxt(os.path.join(root,"DC_Field.dat"), delimiter="\t")
    DC = DC_field_data[:,1]
    t_DC = DC_field_data[:,0]

    # --- FFT --- 
    
    

    freq = np.fft.fftfreq(len(t),dt)
    J_w = np.fft.fft(J)
    P_w = np.fft.fft(P_total)
    Energy_vals = h * freq
    scaled_Energy_vals = Energy_vals /0.162

    I_rad = (freq * freq * P_w  + 1j*freq*J_w) * (freq * freq * P_w  + 1j*freq*J_w)




    # --- Finding Second Harmonic Peaks ---
    peak_range = (1.8,2.2)
    peak_mask = (scaled_Energy_vals >= peak_range[0]) & (scaled_Energy_vals <= peak_range[1])
    Peak_J = J_w[peak_mask].max()
    Peak_P = P_w[peak_mask].max()
    Peak_I = I_rad[peak_mask].max()
    
    Energy_at_peak_J = scaled_Energy_vals[np.where(J_w == Peak_J)]
    Energy_at_peak_P = scaled_Energy_vals[np.where(P_w == Peak_P)]
    Energy_at_peak_I = scaled_Energy_vals[np.where(I_rad == Peak_I)]

    write_vectors(
        root=root,
        file_name="fft_P",
        E=Energy_vals / 0.162,
        real=P_w.real,
        imag=P_w.imag,
        abs=abs(P_w)
    )

    write_vectors(
        root=root,
        file_name = "I_rad",
        E = Energy_vals / 0.162,
        real = I_rad.real,
        imag= I_rad.imag,
        abs=abs(I_rad)
        )


    plt.figure(figsize=(8,5))
    plt.plot(scaled_Energy_vals,np.log(np.abs(J_w)))
    plt.plot(Energy_at_peak_J,np.log(np.abs(Peak_J)),"ro")
    plt.grid(True)
    plt.xlim(0,10)
    plt.xlabel("Scaled energy [e.V]")
    plt.ylabel(r"$J(\omega)$")
    plt.savefig(f"{root}/J(w) vs Scaled Energy (log scale).png")
    plt.close()

    plt.figure(figsize=(8,5))
    plt.plot(scaled_Energy_vals,np.log(np.abs(P_w)))
    plt.plot(Energy_at_peak_P,np.log(np.abs(Peak_P)),"ro")
    plt.grid(True)
    plt.xlim(0,10)
    plt.xlabel("Scaled energy [e.V]")
    plt.ylabel(r"$P(\omega)$")
    plt.savefig(f"{root}/P(w) vs Scaled Energy (log scale).png")
    plt.close()
    

    plt.figure(figsize=(8,5))
    plt.plot(scaled_Energy_vals,np.log(np.abs(I_rad)))
    plt.plot(Energy_at_peak_I,np.log(np.abs(Peak_I)),"ro")
    plt.grid(True)
    plt.xlim(0,10)
    plt.xlabel("Scaled energy [e.V]")
    plt.ylabel(r"$I_{rad}(\omega)$")
    plt.savefig(f"{root}/I_rad vs Scaled Energy (log scale).png")
    plt.close()
    

    plt.figure(figsize=(16, 9))
    plt.plot(t, E, label="E_opt")
    plt.plot(t, DC*100,label="DC = 0.1MV/cm")
    plt.xlabel("Time [fs]")
    plt.ylabel("Field [a.u]")
    plt.legend()
    plt.grid(True)
    plt.savefig(f"{root}/E(t).png")
    plt.close()

    plt.figure(figsize=(16, 9))
    plt.plot(t, P_total)
    plt.xlabel("Time [fs]")
    plt.ylabel("P(t) [a.u]")
    plt.grid(True)
    plt.savefig(f"{root}/P(t).png")
    plt.close()

    SHG_peak_results_J[optical_field].append((dc_field, np.abs(Peak_J)))
    SHG_peak_results_P[optical_field].append((dc_field, np.abs(Peak_P)))
    SHG_peak_results_I[optical_field].append((dc_field, np.abs(Peak_I)))

def write_peak_files():
    print("Writing the second harmonic peak ")
    for optical_field, vals in SHG_peak_results_J.items():
        vals_sorted = sorted(vals)
        with open(f"SHG_Peak_vs_OpticalField_J_DC_{optical_field:.3f}.dat", "w") as f:
            for optical_field, peak in vals_sorted:
                f.write(f"{optical_field}\t{peak}\n")
    for optical_field, vals in SHG_peak_results_P.items():
        vals_sorted = sorted(vals)
        with open(f"SHG_Peak_vs_OpticalField_P_DC_{optical_field:.3f}.dat", "w") as f:
            for optical_field, peak in vals_sorted:
                f.write(f"{optical_field}\t{peak}\n")
    for optical_field, vals in SHG_peak_results_I.items():
        vals_sorted = sorted(vals)
        with open(f"SHG_Peak_vs_OpticalField_I_DC_{optical_field:.3f}.dat", "w") as f:
            for optical_field, peak in vals_sorted:
                f.write(f"{optical_field}\t{peak}\n")





      
    
    
 

    
    

def write_vectors(root, file_name, **kwargs):
    file_path = os.path.join(root, f"{file_name}.dat")
    vectors = list(kwargs.values())
    length = len(vectors[0])
    if not all(len(vec) == length for vec in vectors):
        raise ValueError("All vectors must have the same length.")
    rows = zip(*vectors)
    with open(file_path, 'w') as file:
        writer = csv.writer(file, delimiter='\t')
        for row in rows:
            writer.writerow(row)


def n_max_vs_Dt(result_dirs):
    """
    Function to calculate n_max vs Dt and save to two files:
    - One for optical_field == 0
    - One for optical_field != 0
    """

    results_with_optical_field = []     # optical_field ≠ 0
    results_without_optical_field = []  # optical_field == 0

    for result_dir in result_dirs:
        # Extract Dt from folder name
        match = re.search(r'Dt_DC_([0-9.]+)fs', result_dir)
        if match:
            Dt = float(match.group(1))
        else:
            print(f"[WARNING] No match found for Dt in folder name: {result_dir}")
            continue

        for root, dirs, files in os.walk(result_dir):
            current_folder = os.path.basename(root)
            parent_folder = os.path.basename(os.path.dirname(root))

            # Extract field values
            optical_field = extract_field_value(parent_folder, "Optical")
            dc_field = extract_field_value(current_folder, "DC")

            print(f"[DEBUG] Dt={Dt}, Optical={optical_field}, DC={dc_field}, Folder={root}")

            # Skip if DC field is missing or equal to 0
            if dc_field is None or dc_field == 0:
                print(f"Skipping folder with missing or zero DC: {root}")
                continue

            # Skip if TSV file is missing or cannot be parsed
            try:
                tsv_file = find_tsv_file(root, files)
                if tsv_file is None:
                    print(f"[ERROR] TSV file not found in {root}")
                    continue

                data = make_data_frame(root, tsv_file)
                if data is None:
                    print(f"[ERROR] Failed to create DataFrame for {root}")
                    continue

                n_max = data["real_totaln"].max()

                # If optical_field is None, skip this folder
                if optical_field is None:
                    print(f"[WARNING] Optical field not found in: {parent_folder}")
                    continue

                # Classify based on whether optical_field == 0 or not
                if optical_field == 0:
                    results_without_optical_field.append((Dt, n_max))
                else:
                    results_with_optical_field.append((Dt, n_max))

            except Exception as e:
                print(f"[ERROR] Unexpected error in {root}: {e}")
                continue

    # Sort results
    results_with_optical_field.sort()
    results_without_optical_field.sort()

    # Save results to files
    with open("n_max_vs_Dt_with_optical_field.dat", "w") as f:
        for Dt, n_max in results_with_optical_field:
            f.write(f"{Dt}\t{n_max}\n")

    with open("n_max_vs_Dt_without_optical_field.dat", "w") as f:
        for Dt, n_max in results_without_optical_field:
            f.write(f"{Dt}\t{n_max}\n")

    print("✅ Results saved to:")
    print(" - n_max_vs_Dt_with_optical_field.dat")
    print(" - n_max_vs_Dt_without_optical_field.dat")

def findDk(result_dirs):
    """
    Function to calculate n_max vs Dt and save to two files:
    - One for optical_field == 0
    - One for optical_field != 0
    """

    results_with_optical_field = []     # optical_field ≠ 0
    results_without_optical_field = []  # optical_field == 0

    for result_dir in result_dirs:
        # Extract Dt from folder name
        match = re.search(r'Dt_DC_([0-9.]+)fs', result_dir)
        if match:
            Dt = float(match.group(1))
        else:
            print(f"[WARNING] No match found for Dt in folder name: {result_dir}")
            continue

        for root, dirs, files in os.walk(result_dir):
            current_folder = os.path.basename(root)
            parent_folder = os.path.basename(os.path.dirname(root))

            # Extract field values
            optical_field = extract_field_value(parent_folder, "Optical")
            dc_field = extract_field_value(current_folder, "DC")

            print(f"[DEBUG] Dt={Dt}, Optical={optical_field}, DC={dc_field}, Folder={root}")

            # Skip if DC field is missing or equal to 0
            if dc_field is None or dc_field == 0:
                print(f"Skipping folder with missing or zero DC: {root}")
                continue

            # Skip if TSV file is missing or cannot be parsed
            try:
                tsv_file = find_tsv_file(root, files)
                if tsv_file is None:
                    print(f"[ERROR] TSV file not found in {root}")
                    continue

                data = make_data_frame(root, tsv_file)
                if data is None:
                    print(f"[ERROR] Failed to create DataFrame for {root}")
                    continue

                t = data["time"].to_numpy()
                E = data["Electric Field"].to_numpy()
                dt = t[1] - t[0]
                q_e = 1.602176634e-19
                h_bar = 1.0545718e-34 

                DC_data = np.loadtxt(os.path.join(root,"DC_Field.dat"), delimiter="\t")
                DC = DC_data[:,1]

                E_tot = E + DC


                Dk = (q_e/h_bar) * np.trapezoid(E_tot, dx=dt) 


                n_max = Dk # To avoid more editing we use n_max as Dk

                # If optical_field is None, skip this folder
                if optical_field is None:
                    print(f"[WARNING] Optical field not found in: {parent_folder}")
                    continue

                # Classify based on whether optical_field == 0 or not
                if optical_field == 0:
                    results_without_optical_field.append((Dt, n_max))
                else:
                    results_with_optical_field.append((Dt, n_max))

            except Exception as e:
                print(f"[ERROR] Unexpected error in {root}: {e}")
                continue

    # Sort results
    results_with_optical_field.sort()
    results_without_optical_field.sort()

    # Save results to files
    with open("Dk_Dt_with_optical_field.dat", "w") as f:
        for Dt, n_max in results_with_optical_field:
            f.write(f"{Dt}\t{n_max}\n")

    with open("Dk_vs_Dt_without_optical_field.dat", "w") as f:
        for Dt, n_max in results_without_optical_field:
            f.write(f"{Dt}\t{n_max}\n")

    print("✅ Results saved to:")
    print(" - DK_vs_Dt_with_optical_field.dat")
    print(" - DK_vs_Dt_without_optical_field.dat")
        



            





    

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python post_process_2.py <relative_path_to_simulation_data>")
        sys.exit(1)

    base_path = sys.argv[1]
    result_dirs = get_results_dir(base_path)
    for result_dir in result_dirs:
        print(f"\nProcessing Results from Directory: {result_dir}")
        process_simulation_dir(result_dir)
    write_peak_files()


