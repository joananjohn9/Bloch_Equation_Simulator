#!/usr/bin/env python3
import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# ---- presentation-friendly styling ----
mpl.rcParams.update({
    "font.family": "DejaVu Sans",  # or "Arial", "Liberation Sans"
    "font.size": 14,               # base size
    "axes.titlesize": 16,          # title a bit larger, not oversized
    "axes.labelsize": 14,
    "xtick.labelsize": 14,
    "ytick.labelsize": 14,
    "legend.fontsize": 15,
    "axes.titleweight": "bold",
    "axes.labelweight": "semibold",
    "figure.dpi": 160,
    "savefig.dpi": 300,
    "figure.autolayout": True,
    "axes.linewidth": 2.0,
    "xtick.major.width": 2.0,
    "ytick.major.width": 2.0,
    "grid.alpha": 0.3,
})

def get_data(filename):
    print("[Message]: Running get_data")
    data = np.loadtxt(filename, delimiter="\t", dtype=complex)
    x = np.abs(data[:, 0])
    y = np.abs(data[:, 1])
    return x, y

def power_law_model(x, a, n):
    return a * x ** n

def fit_fixed_power(x, y, n):
    # Fit y = a*x^n for given n (fix n, fit a)
    def model_fixed_n(x, a):
        return power_law_model(x, a, n)
    params, covariance = curve_fit(model_fixed_n, x, y)
    return params, covariance

def plot_curve_fit(x_fit, y_fit, params, title, n, x_min, x_max):
    a = params[0]
    x_plot = np.linspace(x_min, x_max, 300)
    y_plot = power_law_model(x_plot, a, n)
    plot_title = f"Curve fit {title} range {x_min} to {x_max} power {n}"

    fig, ax = plt.subplots(figsize=(14, 8))  # balanced for slides

    # data + fit
    ax.plot(x_fit, y_fit, "o", label="Data (fit range)", markersize=7)
    ax.plot(x_plot, y_plot, label=f"Fitted: {a:.3e}·x^{n}", linewidth=3)

    # titles/labels
    ax.set_title(plot_title, fontweight="bold", fontsize=12, pad=10)
    ax.set_xlabel("Optical Field [MV/cm]", fontweight="semibold", fontsize=12, labelpad=8)
    ax.set_ylabel(f"Peak SHG values of [arb.u]", fontweight="semibold", fontsize=12, labelpad=10)

    # make tick labels bold-ish for readability
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_fontweight("bold")

    # the scientific-notation offset (e.g., "1e−14")—make readable
    off = ax.yaxis.get_offset_text()
    off.set_size(14)
    off.set_fontweight("bold")

    ax.set_xlim(x_min, x_max)
    ax.grid(True)
    leg = ax.legend(frameon=True, framealpha=0.9, loc="upper left")
    for txt in leg.get_texts():
        txt.set_fontweight("bold")

    # save (both vector + raster)
    fname = plot_title.replace(" ", "_")
    plt.savefig(f"{fname}.pdf", bbox_inches="tight")
    plt.savefig(f"{fname}.png", bbox_inches="tight")
    print(f"Plots saved as {fname}.pdf and {fname}.png")
    plt.show()

def main():
    if len(sys.argv) != 6:
        print("Usage: python curve_fit.py <filename> <title> <power> <x_min> <x_max>")
        sys.exit(1)

    filename = sys.argv[1]
    title = sys.argv[2]
    power = float(sys.argv[3])
    x_min = float(sys.argv[4])
    x_max = float(sys.argv[5])

    x, y = get_data(filename)

    mask = (x >= x_min) & (x <= x_max)
    x_fit = x[mask]
    y_fit = y[mask]

    if len(x_fit) < 2:
        print("Not enough points in the fitting range!")
        sys.exit(1)

    params, covariance = fit_fixed_power(x_fit, y_fit, power)
    plot_curve_fit(x_fit, y_fit, params, title, power, x_min, x_max)

if __name__ == "__main__":
    main()
