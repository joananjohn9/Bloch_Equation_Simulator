import matplotlib.pyplot as plt
import numpy as np

# Constants
e_charge = 1.602176634e-19  # Coulombs
hbar = 1.054571817e-34      # J·s
scaling_factor = e_charge / hbar  # e / ħ in SI units
a = 4.8e-10  # Lattice constant in meters
pi = np.pi

# File paths
file_with_optical = "Dk_Dt_with_optical_field.dat"
file_without_optical = "Dk_vs_Dt_without_optical_field.dat"

# Function to read data
def read_data(filepath):
    dt_vals, dk_vals = [], []
    with open(filepath, 'r') as f:
        for line in f:
            if line.strip():
                dt, dk = map(float, line.strip().split())
                dt_vals.append(dt)
                dk_vals.append(dk)
    return dt_vals, dk_vals

# Load data
dt_with, dk_with = read_data(file_with_optical)
dt_without, dk_without = read_data(file_without_optical)

# Convert D(k) to real units: [1/m]
dk_with_real = [(dk * hbar)  for dk in dk_with]
dk_without_real = [(dk *hbar)  for dk in dk_without]

# Normalize to Brillouin zone units: [π/a]
dk_with_bz = [(a * dk) / pi for dk in dk_with_real]
dk_without_bz = [(a * dk) / pi for dk in dk_without_real]

# Plot
plt.figure(figsize=(10, 6))
plt.plot(dt_with, dk_with_bz, label="With Optical Field", linewidth=2)
plt.plot(dt_without, dk_without_bz, label="Without Optical Field", linestyle='-', linewidth=2)
plt.axhline(1, color='gray', linestyle=':', label='BZ edge (π/a)')
plt.axhline(-1, color='gray', linestyle=':')
plt.xlabel("Width (f.s )")
plt.ylabel("D(k) [π/a]")
plt.title("D(k) vs Time Normalized to Brillouin Zone")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.savefig("Dk vs with Width")


# Brillouin zone width
BZ_width = 2 * np.pi / a

# Fold into [-π/a, π/a]
dk_with_folded = [(dk + BZ_width/2) % BZ_width - BZ_width/2 for dk in dk_with_real]
dk_without_folded = [(dk + BZ_width/2) % BZ_width - BZ_width/2 for dk in dk_without_real]

# Plot folded D(k)
plt.figure(figsize=(10, 6))
plt.plot(dt_with, dk_with_folded, label="With Optical Field (folded)", linewidth=2)
plt.plot(dt_without, dk_without_folded, label="Without Optical Field (folded)", linestyle='--', linewidth=2)
plt.axhline(BZ_width / 2, color='gray', linestyle=':', label='BZ Edge ±π/a')
plt.axhline(-BZ_width / 2, color='gray', linestyle=':')
plt.xlabel("Time (fs)")
plt.ylabel("D(k) mod 2π/a [1/m]")
plt.title("D(k) Folded into First Brillouin Zone")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.savefig("Dk folded into first Brillouin Zone")
plt.show()
