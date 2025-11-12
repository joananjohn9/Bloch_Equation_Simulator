import os
import pandas as pd

def get_results_dir(base_path="."):
    result_dirs = [
        os.path.join(base_path, d)
        for d in os.listdir(base_path)
        if d.lower().startswith("simulation") and os.path.isdir(os.path.join(base_path, d))
    ]
    if not result_dirs:
        raise FileNotFoundError(f"No simulation directories found in {base_path}")
    return result_dirs



def find_tsv_file(file_path, files):
    """
    Searches for a .tsv file in the given file list.
    """
    print(f"Checking directory {file_path}") 
    return next((f for f in files if f.lower().endswith(".tsv")), None)

def make_data_frame(root, tsv_file):
    """
    Loads the .tsv data into a DataFrame with predefined columns.
    """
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
