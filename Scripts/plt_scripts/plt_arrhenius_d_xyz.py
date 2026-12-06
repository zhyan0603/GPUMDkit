"""
=============================================================================
GPUMDkit: A User-Friendly Toolkit for GPUMD and NEP
Repository: https://github.com/zhyan0603/GPUMDkit
Citation: Z. Yan et al., GPUMDkit: A User-Friendly Toolkit for GPUMD and NEP,
          MGE Advances, 2026, 4, e70074 (https://doi.org/10.1002/mgea.70074)
=============================================================================
Script:     plt_arrhenius_d_xyz.py
Category:   Plot Scripts
Purpose:    Calculate diffusion coefficients from msd.out in temperature
            folders for x/y/z directions, generate an Arrhenius plot, and
            extract activation energy for each component.
Usage:      gpumdkit.sh -plt D_xyz [save]
            python plt_arrhenius_d_xyz.py [save]
Arguments:
  save      Save the plot as 'Arrhenius_D_xyz.png' instead of displaying it
Output:
  Arrhenius_D_xyz.png  (if save is used)
Author:     Zihan YAN (yanzihan@westlake.edu.cn)
Last-modified: 2026-11-10
=============================================================================
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt
import scipy.constants as consts
from scipy.stats import linregress
import matplotlib.ticker as ticker
import warnings
warnings.filterwarnings('ignore')

# Plot style (self-contained; keep in sync across plt_*.py scripts)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
    "mathtext.fontset": "dejavusans",
    "font.size": 9,
    "axes.labelsize": 10,
    "axes.linewidth": 0.9,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.size": 3.5,
    "ytick.major.size": 3.5,
    "xtick.minor.size": 2.0,
    "ytick.minor.size": 2.0,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "legend.frameon": False,
    "legend.fontsize": 9,
    "figure.dpi": 100,
})
COLORS = {'Total': '#2A9D8F', 'X': '#D62828', 'Y': '#457B9D', 'Z': '#E9C46A'}

k = 8.617333262145e-5

def fit_arrhenius(T, D):
    """Fit Arrhenius equation to calculate activation energy for diffusion"""
    mask = ~np.isnan(D) & ~np.isnan(T) & (D > 0)
    T_valid, D_valid = T[mask], D[mask]
    if len(T_valid) < 2: 
        return None, None, None, None
    
    x = 1000 / T_valid
    y = np.log10(D_valid) 
    res = linregress(x, y)
    Ea = -res.slope * k * 1000 * np.log(10)  
    return Ea, res.intercept, res.slope, res.rvalue

def read_msd_file(msd_file):
    data = np.loadtxt(msd_file)
    dts = data[:, 0]
    msd_x = data[:, 1]
    msd_y = data[:, 2]
    msd_z = data[:, 3]
    msd_all = msd_x + msd_y + msd_z
    return dts, msd_all, msd_x, msd_y, msd_z

def tick_function(X):
    """Convert inverse temperature back to temperature for top axis"""
    V = 1000 / X  
    return ["%.0f" % z for z in V]

# Plot setup with PRL style
fig, ax = plt.subplots(figsize=(3.7, 3.4))

# Automatically find *K folders
raw_temps = []
raw_D_alls = []
raw_D_xs = []
raw_D_ys = []
raw_D_zs = []

current_dir = os.getcwd()
for folder in os.listdir(current_dir):
    if folder.endswith('K') and os.path.isdir(folder):
        try:
            temp = int(folder[:-1])  # Remove 'K' and convert to int
            msd_file = os.path.join(folder, 'msd.out')
            if os.path.exists(msd_file):
                dts, msd_all, msd_x, msd_y, msd_z = read_msd_file(msd_file)

                start = int(len(dts) * 0.4)
                end = int(len(dts) * 0.8)
                k_all, _ = np.polyfit(dts[start:end], msd_all[start:end], 1)
                k_x, _ = np.polyfit(dts[start:end], msd_x[start:end], 1)
                k_y, _ = np.polyfit(dts[start:end], msd_y[start:end], 1)
                k_z, _ = np.polyfit(dts[start:end], msd_z[start:end], 1)

                D_all = k_all * 1e-4 / 6
                D_x = k_x * 1e-4 / 2
                D_y = k_y * 1e-4 / 2
                D_z = k_z * 1e-4 / 2

                raw_temps.append(temp)
                raw_D_alls.append(D_all)
                raw_D_xs.append(D_x)
                raw_D_ys.append(D_y)
                raw_D_zs.append(D_z)
                
        except ValueError:
            continue  # Skip if folder name doesn't convert to int properly

# Sort by temperature
if len(raw_temps) == 0:
    print(" Error: no '<T>K' folder containing msd.out (e.g., 300K/msd.out) found in the current directory.")
    sys.exit(1)

if len(raw_temps) > 0:
    sorted_indices = np.argsort(raw_temps)
    temps = np.array(raw_temps)[sorted_indices]
    D_alls = np.array(raw_D_alls)[sorted_indices]
    D_xs = np.array(raw_D_xs)[sorted_indices]
    D_ys = np.array(raw_D_ys)[sorted_indices]
    D_zs = np.array(raw_D_zs)[sorted_indices]

    # Calculate activation energies for each direction
    Ea_all, intercept_all, slope_all, r_all = fit_arrhenius(temps, D_alls)
    Ea_x, intercept_x, slope_x, r_x = fit_arrhenius(temps, D_xs)
    Ea_y, intercept_y, slope_y, r_y = fit_arrhenius(temps, D_ys)
    Ea_z, intercept_z, slope_z, r_z = fit_arrhenius(temps, D_zs)

    # Prepare labels with activation energies
    def _format_ea_label(name, ea):
        return f'{name} ({ea:.3f} eV)' if ea is not None else f'{name} (N/A)'

    labels_with_ea = [
        (_format_ea_label('Total', Ea_all), D_alls, Ea_all, intercept_all, slope_all, r_all, COLORS['Total'], 'o'),
        (_format_ea_label('X', Ea_x), D_xs, Ea_x, intercept_x, slope_x, r_x, COLORS['X'], 's'),
        (_format_ea_label('Y', Ea_y), D_ys, Ea_y, intercept_y, slope_y, r_y, COLORS['Y'], '^'),
        (_format_ea_label('Z', Ea_z), D_zs, Ea_z, intercept_z, slope_z, r_z, COLORS['Z'], 'd')
    ]

    # Print activation energies
    for dir_label, ea_val, r_val in [('all', Ea_all, r_all), ('x', Ea_x, r_x), ('y', Ea_y, r_y), ('z', Ea_z, r_z)]:
        if ea_val is not None:
            print(f"Ea_{dir_label}: {ea_val:.3f} eV, R2 = {r_val ** 2:.4f}")
        else:
            print(f"Ea_{dir_label}: N/A (fewer than 2 positive points)")

    # Prepare data for plotting
    x_min, x_max = 1000/np.max(temps), 1000/np.min(temps)
    x_fit_range = np.linspace(x_min, x_max, 100)

    # Plot each direction
    for label, D_data, ea_val, intercept, slope, _r_val, color, marker in labels_with_ea:
        valid_mask = np.isfinite(D_data) & (D_data > 0)
        if ea_val is not None:
            y_fit_log10 = slope * x_fit_range + intercept
            ax.plot(x_fit_range, y_fit_log10, '--', c=color, linewidth=1.2)
        if np.any(valid_mask):
            ax.plot(1000/temps[valid_mask], np.log10(D_data[valid_mask]), marker, label=label,
                    c=color, markersize=7 if marker == 'o' else 6, markerfacecolor='none', markeredgewidth=1.3)

    # Generate temperature and diffusion coefficient arrays for export
    # Using total diffusion coefficient (D_all) for the export
    temp_array = temps.tolist()
    diff_coeff_array = D_alls.tolist()
    
    print("\nExportable arrays for Python:")
    print(f"temperatures = {temp_array}")
    print(f"diffusion_coeffs = [{', '.join([f'{val:.3e}' for val in diff_coeff_array])}]\n")

# Print diffusion coefficients table
w_t, w_all, w_xyz = 10, 15, 12
line = f"+{'-'*(w_t+2)}-{'-'*(w_all+2)}-{'-'*(w_xyz+2)}-{'-'*(w_xyz+2)}-{'-'*(w_xyz+2)}+"

print(line)
print(f"| {'Diffusion coefficients (unit: cm2/s)':^{len(line)-4}} |")
print(line)
print(f"| {'T (K)':^{w_t}} | {'D_all':^{w_all}} | {'D_x':^{w_xyz}} | {'D_y':^{w_xyz}} | {'D_z':^{w_xyz}} |")
print(line)

for temp, D_all, D_x, D_y, D_z in zip(temps, D_alls, D_xs, D_ys, D_zs):
    print(
        f"| {temp:^{w_t}d} | {D_all:^{w_all}.3e} | {D_x:^{w_xyz}.3e} | {D_y:^{w_xyz}.3e} | {D_z:^{w_xyz}.3e} |"
    )
print(line)

# Axes setup with PRL styling
ax.set_xlabel('1000/T (1/K)')
ax.set_ylabel(r'$\log_{10}(D)$ (cm$^2$/s)')

# Add legend
ax.legend(loc='lower left', handlelength=1.0, handletextpad=0.3)

# Add secondary x-axis on top showing actual temperature
ax_top = ax.secondary_xaxis('top')
ax_top.set_xlabel('Temperature (K)', labelpad=5)
xticks = ax.get_xticks()
ax_top.set_xticks(xticks)
ax_top.set_xticklabels([f'{int(1000/xt)}' if xt>0 else '' for xt in xticks])

# Format y-axis
ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%.1f'))

# Subplot geometry (figure fractions); tune these to adjust margins
fig.subplots_adjust(left=0.17, right=0.96, top=0.83, bottom=0.14)

# Check if last argument is 'save' and handle accordingly
should_save = len(sys.argv) > 1 and sys.argv[-1] == 'save'
if should_save:
    plt.savefig('Arrhenius_D_xyz.png', dpi=300)
else:
    # Check if the current backend is non-interactive
    from matplotlib import get_backend
    if get_backend().lower() in ['agg', 'cairo', 'pdf', 'ps', 'svg']:
        print("Unable to display the plot due to the non-interactive backend.")
        print("The plot has been automatically saved as 'Arrhenius_D_xyz.png'.")
        plt.savefig('Arrhenius_D_xyz.png', dpi=300)
    else:
        plt.show()
