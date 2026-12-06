"""
=============================================================================
GPUMDkit: A User-Friendly Toolkit for GPUMD and NEP
Repository: https://github.com/zhyan0603/GPUMDkit
Citation: Z. Yan et al., GPUMDkit: A User-Friendly Toolkit for GPUMD and NEP,
          MGE Advances, 2026, 4, e70074 (https://doi.org/10.1002/mgea.70074)
=============================================================================
Script:     plt_arrhenius_sigma_xyz.py
Category:   Plot Scripts
Purpose:    Calculate ionic conductivity from MSD and thermo data in temperature
            folders, plot Arrhenius relationship for x/y/z directions, and
            extract activation energy for each direction using the
            Nernst-Einstein relation.
Usage:      gpumdkit.sh -plt sigma_xyz [<element> <charge>] [save]
            python3 plt_arrhenius_sigma_xyz.py [<element> <charge>] [save]
Arguments:
  element   Mobile ion species counted in model.xyz (e.g., Li, Na, H)
  charge    Ion charge number z for Nernst-Einstein (e.g., 1 for Li+, 2 for Mg2+)
            (element and charge are asked for interactively when omitted)
  save      Save the plot as 'Arrhenius_sigma_xyz.png' instead of displaying it
Output:
  Arrhenius_sigma_xyz.png  (if save is used)
Author:     Zihan YAN (yanzihan@westlake.edu.cn)
Last-modified: 2026-11-06
=============================================================================
"""

import re
import os
import sys
import math

args = sys.argv[1:]
if args and args[0] in ("-h", "--help"):
    print(" Usage: gpumdkit.sh -plt sigma_xyz [<element> <charge>] [save]")
    print("    or: python3 plt_arrhenius_sigma_xyz.py [<element> <charge>] [save]")
    print("")
    print(" Arguments:")
    print("   element   Mobile ion species counted in model.xyz (e.g., Li, Na, H)")
    print("   charge    Ion charge number z (e.g., 1 for Li+, 2 for Mg2+)")
    print("   save      Save the plot as 'Arrhenius_sigma_xyz.png'")
    print("")
    print(" If <element> <charge> are omitted, they are asked for interactively.")
    print(" Example: gpumdkit.sh -plt sigma_xyz Li 1 save")
    print("")
    sys.exit(0)

def prompt_ion_species():
    """Ask once for '<element> <charge>' when they are not given on the command line."""
    print(" Input <element> <charge> of the mobile ion")
    print(" Example: Li 1   (others: Na 1, H 1, Mg 2)")
    print(" ------------>>")
    try:
        answer = input(" ").split()
    except (EOFError, KeyboardInterrupt):
        print("\n Error: no <element> <charge> provided.")
        sys.exit(1)
    if len(answer) != 2:
        print(" Error: expected exactly two values, e.g., 'Li 1'.")
        sys.exit(1)
    return answer[0], answer[1]


def is_number(text):
    """Return True when text parses as a float."""
    try:
        float(text)
        return True
    except ValueError:
        return False


explicit_species = len(args) >= 2 and not is_number(args[0]) and args[0] != "save" and is_number(args[1])
rest_args = args[2:] if explicit_species else args

if len(rest_args) > 1 or (rest_args and rest_args[0] != 'save'):
    print(" Error: unexpected arguments.")
    print(" Usage: gpumdkit.sh -plt sigma_xyz [<element> <charge>] [save]")
    print(" Example: gpumdkit.sh -plt sigma_xyz Li 1 save")
    sys.exit(1)

if explicit_species:
    ion_element, charge_text = args[0], args[1]
else:
    ion_element, charge_text = prompt_ion_species()

try:
    ion_charge = float(charge_text)
except ValueError:
    ion_charge = float("nan")
if not math.isfinite(ion_charge) or ion_charge == 0:
    print(f" Error: charge must be a non-zero number, got '{charge_text}'.")
    sys.exit(1)

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import get_backend
import scipy.constants as consts
from ase.io import read
from ase.data import chemical_symbols
from scipy.stats import linregress
import matplotlib.ticker as ticker
import warnings
warnings.filterwarnings('ignore', category=UserWarning, module='matplotlib')

if ion_element not in chemical_symbols[1:]:
    print(f" Error: '{ion_element}' is not a valid element symbol (e.g., Li, Na, H).")
    sys.exit(1)

def count_mobile_ions(atoms, element):
    """Count the requested species and stop with a hint if it is absent."""
    symbols = atoms.get_chemical_symbols()
    count = symbols.count(element)
    if count == 0:
        present = ", ".join(sorted(set(symbols)))
        print(f" Error: no {element} atoms found in model.xyz (elements present: {present}).")
        sys.exit(1)
    return count

def check_msd_group(run_in_path, atoms, element):
    """Warn when compute_msd in run.in does not track exactly the counted species."""
    if not os.path.isfile(run_in_path):
        return
    tokens = None
    with open(run_in_path, "r", encoding="utf-8", errors="ignore") as run_file:
        for line in run_file:
            parts = line.split("#", 1)[0].split()
            if parts and parts[0] == "compute_msd":
                tokens = parts
    if tokens is None:
        return
    symbols = np.array(atoms.get_chemical_symbols())
    if "all_groups" in tokens:
        print(f" [Warning] compute_msd uses all_groups; only msd.out columns 1-3 are used. "
              f"Check that they belong to a group containing only {element}.")
        return
    if "group" not in tokens:
        if np.any(symbols != element):
            print(f" [Warning] compute_msd has no group option, so msd.out averages over all atoms, "
                  f"not only {element}. Restrict compute_msd to a {element} group for a valid conductivity.")
        return
    index = tokens.index("group")
    try:
        method, group_id = int(tokens[index + 1]), int(tokens[index + 2])
    except (IndexError, ValueError):
        print(" [Warning] Could not parse the compute_msd group option; skipping the species check.")
        return
    groups = atoms.arrays.get("group")
    if groups is None:
        print(" [Warning] compute_msd uses a group but model.xyz has no group property; skipping the species check.")
        return
    groups = np.asarray(groups)
    if groups.ndim == 1:
        groups = groups[:, None]
    if method >= groups.shape[1]:
        print(f" [Warning] model.xyz has no grouping method {method}; skipping the species check.")
        return
    in_group = groups[:, method] == group_id
    group_symbols = sorted(set(symbols[in_group]))
    n_group = int(np.count_nonzero(in_group))
    n_element = int(np.count_nonzero(symbols == element))
    if group_symbols != [element]:
        print(f" [Warning] compute_msd group (method {method}, id {group_id}) contains "
              f"{', '.join(group_symbols) or 'no atoms'}, not only {element}.")
    elif n_group != n_element:
        print(f" [Warning] compute_msd group (method {method}, id {group_id}) contains {n_group} of "
              f"{n_element} {element} atoms, but the conductivity counts all {n_element}.")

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

k = 8.617333262145e-5

def fit_arrhenius(T, sigma_T):
    """Fit Arrhenius equation to calculate activation energy"""
    mask = ~np.isnan(sigma_T) & ~np.isnan(T) & (sigma_T > 0)
    T_valid, val_valid = T[mask], sigma_T[mask]
    if len(T_valid) < 2: 
        return None, None, None, None
    
    x = 1000 / T_valid
    y = np.log10(val_valid) 
    res = linregress(x, y)
    Ea = -res.slope * k * 1000 * np.log(10)  
    return Ea, res.intercept, res.slope, res.rvalue

def tick_function(X):
    """Convert inverse temperature back to temperature for top axis"""
    V = 1000 / X  
    return ["%.0f" % z for z in V]

# Get current directory and temperature folders (e.g., 400K, 500K)
base_dir = os.getcwd()
temp_folders = [f for f in os.listdir(base_dir) if re.match(r'\d+K$', f) and os.path.isdir(f)]
temp_folders = sorted(temp_folders, key=lambda x: int(x[:-1]))  # Sort by temperature

# Optional: Uncomment to manually specify temperatures
# temp_list = [400, 500, 600, 700]
# temp_folders = [f"{t}K" for t in temp_list if os.path.isdir(os.path.join(base_dir, f"{t}K"))]

if not temp_folders:
    raise ValueError("No valid temperature folders (e.g., 400K, 500K) found in current directory")

# Define colors following PRL style
default_colors = ['#2A9D8F', '#D62828', '#457B9D', '#E9C46A']

# Get structure label from current directory name
cell = os.path.basename(base_dir)

# Read model.xyz from the first temperature folder
xyz_file = os.path.join(base_dir, temp_folders[0], 'model.xyz')
if not os.path.exists(xyz_file):
    raise FileNotFoundError(f"Missing {temp_folders[0]}/model.xyz file")

# Count the requested mobile ions
atoms = read(xyz_file, format='extxyz')
num_ions = count_mobile_ions(atoms, ion_element)
print(f"[Info] Counting {num_ions} {ion_element} atoms in {temp_folders[0]}/model.xyz, charge z = {ion_charge:g}")

# Check for replicate parameter in run.in
run_in_path = os.path.join(base_dir, temp_folders[0], 'run.in')
check_msd_group(run_in_path, atoms, ion_element)
rep_factor = 1
if os.path.exists(run_in_path):
    with open(run_in_path, 'r') as f:
        for line in f:
            if line.strip().startswith('replicate'):
                parts = line.split()
                if len(parts) >= 4:
                    try:
                        rep_x = int(parts[1])
                        rep_y = int(parts[2])
                        rep_z = int(parts[3])
                        rep_factor = rep_x * rep_y * rep_z
                        print(f"[Info] Detected replicate {rep_x} {rep_y} {rep_z}, multiplying ion count by {rep_factor}")
                        num_ions *= rep_factor
                        break
                    except ValueError:
                        print("[Warning] Invalid replicate format, assuming no replication")
else:
    print("[Note] No run.in file found, assuming no replication")

# Initialize lists for plotting and data storage
group_Ts = []
group_sigmaTs_all = []
group_sigmaTs_x = []
group_sigmaTs_y = []
group_sigmaTs_z = []
group_sigmas_all = []
group_sigmas_x = []
group_sigmas_y = []
group_sigmas_z = []

# Create figure
fig, ax = plt.subplots(figsize=(3.7, 3.4))

# Process each temperature folder
for temp_folder in temp_folders:
    temp = int(temp_folder[:-1])  # Extract temperature value
    folder_path = os.path.join(base_dir, temp_folder)
    thermo_file = os.path.join(folder_path, 'thermo.out')
    msd_file = os.path.join(folder_path, 'msd.out')

    if not os.path.exists(thermo_file) or not os.path.exists(msd_file):
        print(f"[Warning] Missing thermo.out or msd.out in {temp_folder}, skipping")
        continue

    try:
        # Extract volume from thermo.out
        data = np.loadtxt(thermo_file)
        num_columns = data.shape[1]
        if num_columns == 12:
            vol = data[:, 9] * data[:, 10] * data[:, 11]
        elif num_columns == 18:
            a = np.column_stack((data[:, 9], data[:, 10], data[:, 11]))
            b = np.column_stack((data[:, 12], data[:, 13], data[:, 14]))
            c = np.column_stack((data[:, 15], data[:, 16], data[:, 17]))
            vol = np.abs(np.einsum('ij,ij->i', a, np.cross(b, c)))
        else:
            raise ValueError("Unsupported number of columns in thermo.out")
        volume = np.mean(vol)

        # Read MSD data
        data = np.loadtxt(msd_file)
        dts = data[:, 0]
        msd_x = data[:, 1]
        msd_y = data[:, 2]
        msd_z = data[:, 3]
        msd_all = msd_x + msd_y + msd_z
        start = int(len(dts) * 0.4)
        end = int(len(dts) * 0.8)

        # Calculate diffusivity
        k_all, _ = np.polyfit(dts[start:end], msd_all[start:end], 1)
        k_x, _ = np.polyfit(dts[start:end], msd_x[start:end], 1)
        k_y, _ = np.polyfit(dts[start:end], msd_y[start:end], 1)
        k_z, _ = np.polyfit(dts[start:end], msd_z[start:end], 1)

        D_all = k_all * 1e-4 / 6  # Convert A/ps to cm/s
        D_x = k_x * 1e-4 / 2
        D_y = k_y * 1e-4 / 2
        D_z = k_z * 1e-4 / 2

        # Calculate conductivity
        z = ion_charge  # Species charge from the command line
        vol_cm3 = volume * 1e-24  # Convert volume to cm^3
        conversion_factor = (num_ions / (vol_cm3 * consts.N_A) * z**2 * (consts.N_A * consts.e)**2 / (consts.R * temp))
        sigma_all = conversion_factor * D_all
        sigma_x = conversion_factor * D_x
        sigma_y = conversion_factor * D_y
        sigma_z = conversion_factor * D_z
        sigmaT_all = sigma_all * temp
        sigmaT_x = sigma_x * temp
        sigmaT_y = sigma_y * temp
        sigmaT_z = sigma_z * temp

        if not any(np.isfinite(v) and v > 0 for v in [sigmaT_all, sigmaT_x, sigmaT_y, sigmaT_z]):
            print(f"[Skip] {temp_folder}: No positive finite sigma_T values in any direction")
            continue

        group_Ts.append(temp)
        group_sigmaTs_all.append(sigmaT_all)
        group_sigmaTs_x.append(sigmaT_x)
        group_sigmaTs_y.append(sigmaT_y)
        group_sigmaTs_z.append(sigmaT_z)
        group_sigmas_all.append(sigma_all)
        group_sigmas_x.append(sigma_x)
        group_sigmas_y.append(sigma_y)
        group_sigmas_z.append(sigma_z)

    except Exception as e:
        print(f"[Error] Processing {temp_folder}: {e}")
        continue

if len(group_Ts) < 2:
    raise ValueError("Insufficient data points for fitting, need at least two temperatures")

# Sort by temperature
sorted_indices = np.argsort(group_Ts)
group_Ts = np.array(group_Ts)[sorted_indices]
group_sigmaTs_all = np.array(group_sigmaTs_all)[sorted_indices]
group_sigmaTs_x = np.array(group_sigmaTs_x)[sorted_indices]
group_sigmaTs_y = np.array(group_sigmaTs_y)[sorted_indices]
group_sigmaTs_z = np.array(group_sigmaTs_z)[sorted_indices]
group_sigmas_all = np.array(group_sigmas_all)[sorted_indices]
group_sigmas_x = np.array(group_sigmas_x)[sorted_indices]
group_sigmas_y = np.array(group_sigmas_y)[sorted_indices]
group_sigmas_z = np.array(group_sigmas_z)[sorted_indices]

# Prepare data for plotting
x_min, x_max = 1000/np.max(group_Ts), 1000/np.min(group_Ts)
x_fit_range = np.linspace(x_min, x_max, 100)

# Calculate activation energies for each direction
Ea_all, intercept_all, slope_all, r_all = fit_arrhenius(group_Ts, group_sigmaTs_all)
Ea_x, intercept_x, slope_x, r_x = fit_arrhenius(group_Ts, group_sigmaTs_x)
Ea_y, intercept_y, slope_y, r_y = fit_arrhenius(group_Ts, group_sigmaTs_y)
Ea_z, intercept_z, slope_z, r_z = fit_arrhenius(group_Ts, group_sigmaTs_z)

# Prepare labels with activation energies
def _format_ea_label(name, ea):
    return f'{name} ({ea:.3f} eV)' if ea is not None else f'{name} (N/A)'

labels_with_ea = [
    (_format_ea_label('Total', Ea_all), group_sigmaTs_all, Ea_all, intercept_all, slope_all, r_all, '#457B9D', 'o'),
    (_format_ea_label('X', Ea_x), group_sigmaTs_x, Ea_x, intercept_x, slope_x, r_x, '#D62828', 's'),
    (_format_ea_label('Y', Ea_y), group_sigmaTs_y, Ea_y, intercept_y, slope_y, r_y, '#2A9D8F', '^'),
    (_format_ea_label('Z', Ea_z), group_sigmaTs_z, Ea_z, intercept_z, slope_z, r_z, '#E9C46A', 'd')
]

# Print conductivity tables
w_t, w_all, w_xyz = 10, 16, 12
line = f"+{'-'*(w_t+2)}-{'-'*(w_all+2)}-{'-'*(w_xyz+2)}-{'-'*(w_xyz+2)}-{'-'*(w_xyz+2)}+"

print(line)
print(f"| {'Conductivity (unit: S/cm)':^{len(line)-4}} |")
print(line)
print(f"| {'T (K)':^{w_t}} | {'Sigma_all':^{w_all}} | {'Sigma_x':^{w_xyz}} | {'Sigma_y':^{w_xyz}} | {'Sigma_z':^{w_xyz}} |")
print(line)
for temp, s_all, s_x, s_y, s_z in zip(group_Ts, group_sigmas_all, group_sigmas_x, group_sigmas_y, group_sigmas_z):
    print(
        f"| {temp:^{w_t}d} | {s_all:^{w_all}.3e} | {s_x:^{w_xyz}.3e} | {s_y:^{w_xyz}.3e} | {s_z:^{w_xyz}.3e} |"
    )
print(line)

print(line)
print(f"| {'Sigma*T (unit: K S/cm)':^{len(line)-4}} |")
print(line)
print(f"| {'T (K)':^{w_t}} | {'SigmaT_all':^{w_all}} | {'SigmaT_x':^{w_xyz}} | {'SigmaT_y':^{w_xyz}} | {'SigmaT_z':^{w_xyz}} |")
print(line)
for temp, s_all, s_x, s_y, s_z in zip(group_Ts, group_sigmaTs_all, group_sigmaTs_x, group_sigmaTs_y, group_sigmaTs_z):
    print(
        f"| {temp:^{w_t}d} | {s_all:^{w_all}.3e} | {s_x:^{w_xyz}.3e} | {s_y:^{w_xyz}.3e} | {s_z:^{w_xyz}.3e} |"
    )
print(line)

# Print activation energies
for dir_label, ea_val, r_val in [('total', Ea_all, r_all), ('x', Ea_x, r_x), ('y', Ea_y, r_y), ('z', Ea_z, r_z)]:
    prefix = "\n" if dir_label == 'total' else ""
    if ea_val is not None:
        print(f"{prefix}{cell}, Ea_{dir_label}: {ea_val:.3f} eV, R2 = {r_val ** 2:.4f}")
    else:
        print(f"{prefix}{cell}, Ea_{dir_label}: N/A (fewer than 2 positive points)")

# Plot each direction
for label, sigmaT_data, ea_val, intercept, slope, _r_val, color, marker in labels_with_ea:
    valid_mask = np.isfinite(sigmaT_data) & (sigmaT_data > 0)
    if ea_val is not None:
        y_fit_log10 = slope * x_fit_range + intercept
        ax.plot(x_fit_range, y_fit_log10, '--', c=color, linewidth=1.2)
    if np.any(valid_mask):
        ax.plot(1000/group_Ts[valid_mask], np.log10(sigmaT_data[valid_mask]), marker, label=label,
                c=color, markersize=7 if marker == 'o' else 6, markerfacecolor='none', markeredgewidth=1.3)

# Set axis labels with proper formatting
ax.set_xlabel('1000/T (1/K)')
ax.set_ylabel(r'$\log_{10}(\sigma T)$ (S$\cdot$K/cm)')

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

# Calculate conductivity at 300K for each direction
target_T = 300
for dir_label, slope_val, intercept_val in [
    ('total', slope_all, intercept_all),
    ('x', slope_x, intercept_x),
    ('y', slope_y, intercept_y),
    ('z', slope_z, intercept_z),
]:
    if slope_val is not None and intercept_val is not None:
        sig_300 = (10**(slope_val * (1000/target_T) + intercept_val)) / target_T
        print(f"at {target_T}K, {cell}: Sigma_{dir_label} = {sig_300:.3e} S/cm")
    else:
        print(f"at {target_T}K, {cell}: Sigma_{dir_label} = N/A")

# Subplot geometry (figure fractions); tune these to adjust margins
fig.subplots_adjust(left=0.17, right=0.96, top=0.83, bottom=0.14)

if rest_args and rest_args[-1] == 'save':
    plt.savefig('Arrhenius_sigma_xyz.png', dpi=300)
else:
    if get_backend().lower() in ['agg', 'cairo', 'pdf', 'ps', 'svg']:
        print("Unable to display the plot due to the non-interactive backend.")
        print("The plot has been automatically saved as 'Arrhenius_sigma_xyz.png'.")
        plt.savefig('Arrhenius_sigma_xyz.png', dpi=300)
    else:
        plt.show()
