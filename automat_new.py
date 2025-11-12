import os
import subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor

# Configuration
E_opts = [x for x in np.arange(0.0,10.5,0.5)] # Optical field values
F0s = [0.05,0.1,0.2]  # DC field values
#t0_DCs = [x for x in np.arange(-400,50,50)]  # t0_DC values in fs
Dt_DCs= [50.0]
base_dir = os.path.dirname(os.path.abspath(__file__))  # Script's directory
bin_dir = os.path.join(base_dir, "bin")
executable = os.path.join(bin_dir, "simulator")  # Path to simulator

# Verify executable
if not os.path.isfile(executable):
    raise FileNotFoundError(f"Executable '{executable}' does not exist!")
if not os.access(executable, os.X_OK):
    raise PermissionError(f"'{executable}' is not executable!")

def run_simulation(E_opt, F0, Dt_DC):
    # Create output directory: Simulation_results_Dephasing_time_10_fs_n_k_1000_Square_Pulse_t0_Xfs/Optical_field_Y/DC_field_Z/
    output_dir = os.path.join(
        base_dir,
        f"../Gaussian_Changing_DC/Simulation_results_Dephasing_time_10_fs_n_k_1000_Square_Pulse_Dt_DC_{Dt_DC}fs",
        f"Optical_field_{E_opt}",
        f"DC_field_{F0}"
    )
    os.makedirs(output_dir, exist_ok=True)

    # Command to run
    cmd = [
        executable,
        "-Gradient",
        "-Non_Linear",
        "-F0", str(F0),
        "-E_opt", str(E_opt),
        "-wL", "0.162",
        "-t0_DC", str(0), # centered in 0fs
        "-Dt_DC", str(Dt_DC)
    ]

    # Log file path
    log_file = os.path.join(output_dir, "simulation.log")

    # Run simulation from the output directory
    try:
        print(f"Running: Optical={E_opt}, DC={F0}, Dt_DC={Dt_DC}fs")
        with open(log_file, "w") as f:
            subprocess.run(
                cmd,
                check=True,
                cwd=output_dir,
                stdout=f,
                stderr=subprocess.STDOUT,
            )
        print(f"✅ Completed: Optical={E_opt}, DC={F0}, Dt_DC={Dt_DC}fs")
    except subprocess.CalledProcessError as e:
        print(f"❌ Failed: Optical={E_opt}, DC={F0}, t0_DC={t0_DC}fs")
        with open(os.path.join(output_dir, "ERROR.log"), "w") as f:
            f.write(f"Command failed: {e}\n")

# Run all parameter combinations
with ThreadPoolExecutor() as executor:
    for E_opt in E_opts:
        for F0 in F0s:
            for Dt_DC in Dt_DCs:
                executor.submit(run_simulation, E_opt, F0, Dt_DC)
