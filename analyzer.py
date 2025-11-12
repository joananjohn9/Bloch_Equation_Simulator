import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import stft
from scipy.ndimage import gaussian_filter1d
from writer import write_vectors

def extract_core_data(root, data): 
    '''Extracts data from the dataframes and makes necessary vectors'''

    print(f"Extracting data from {root}")

    try:
        t = data["time"].astype(np.float64).to_numpy() # Time Array
        P_total = data["real_totalP"].astype(np.float64).to_numpy() # Macroscopic Polarization 
        E = data["Electric Field"].astype(np.float64).to_numpy() # Electric Field
        J = data["real_totalJ"].astype(np.float64).to_numpy() # Current 
        n = data["real_totaln"].astype(np.float64).to_numpy() 


        if not(len(t)==len(P_total)==len(E)==len(J)):
            raise ValueError("Inconsistent in array lengths")
        
        return t, P_total, E, J,n
    
    except Exception as e:
        raise RuntimeError("Failed to extract core simulation data {e}")
    

def compute_fft(signal, dt, window_type="blackman", zero_padding_factor=4):
    '''
    Computes FFT of 1D signal 
    '''

    n =  len(signal)
    n_fft = zero_padding_factor*n

    if window_type =="blackman":
        window = np.blackman(n)

    elif window_type =="hann":
        window=np.hanning(n)

    else:
        window = np.ones(n)

    signal_windowed = signal * window

    fft_result = np.fft.fft(signal_windowed, n=n_fft)
    freq = np.fft.fftfreq(n_fft,dt)    

    pos = freq > 0
    freq = freq[pos]
    fft_result = fft_result[pos] 

    h_planck_eVs = 4.135667696e-15 
    energy_eV = h_planck_eVs * freq
    
    

    return freq, energy_eV,fft_result


def extract_SHG_peak(energy_eV, spectrum, harmonic=2, search_window = 0.2):
    
    peak_range = (harmonic-search_window, harmonic+search_window)
    mask = (energy_eV >= peak_range[0]) & (energy_eV <= peak_range[1])
    peak_value = spectrum[mask].max()
    energy_at_peak = energy_eV[np.where(spectrum == peak_value)]

    return np.abs(peak_value), energy_at_peak






