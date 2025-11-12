from loader import get_results_dir
from runner import process_simulation_dir
import sys 

def main():

    if len(sys.argv) < 2 :
        print("Usage main.py <directory>")

        


    
    # Path to the folder containing all "Simulation_results_*"
    simulation_root = sys.argv[1]
    

    # Get all folders starting with "simulation"
    result_dirs = get_results_dir(simulation_root)

    for result_dir in result_dirs:
        print(f"\n📁 Processing Results from: {result_dir}")
        process_simulation_dir(
            dir_path=result_dir,
            apply_window=True,
            window_type="blackman",
            zero_padding_factor=4,
            enable_fft=True,
            output_base_dir = simulation_root
        )

    print("\n✅ All simulations processed.")

if __name__ == "__main__":
    main()
