"""
=============================================================================
GPUMDkit: A User-Friendly Toolkit for GPUMD and NEP
Repository: https://github.com/zhyan0603/GPUMDkit
Citation: Z. Yan et al., GPUMDkit: A User-Friendly Toolkit for GPUMD and NEP,
          MGE Advances, 2026, 4, e70074 (https://doi.org/10.1002/mgea.70074)
=============================================================================
Script:     find_outliers.py
Category:   Analyzer Scripts
Purpose:    Find outlier structures in NEP training data based on RMSE
            thresholds for energy, force, and stress. Selected outliers
            are saved to selected.xyz, and the remaining to remained.xyz.
Usage:      gpumdkit.sh
            choose 502) Find outliers of extxyz
            python find_outliers.py [energy_thresh_meV force_thresh_meV [stress_thresh_GPa]]
Arguments:
  energy_thresh_meV  (optional) Energy RMSE threshold in meV/atom
  force_thresh_meV   (optional) Force RMSE threshold in meV/Angstrom
  stress_thresh_GPa  (optional) Stress RMSE threshold in GPa; omit it to skip
                     stress screening when thresholds are given on the command line
Input files:
  train.xyz          Training structures
  energy_train.out   NEP vs DFT energy per structure
  force_train.out    NEP vs DFT force components
  stress_train.out   NEP vs DFT stress components (optional)
Output:
  selected.xyz       High-error structures
  remained.xyz       Structures below all thresholds
  selected_remained.png  Comparison plot
Author:     Zihan YAN (yanzihan@westlake.edu.cn)
Last-modified: 2026-11-11
=============================================================================
"""

import sys
import os


def print_usage():
    print(" Usage: gpumdkit.sh")
    print("        choose 502) Find outliers of extxyz")
    print("    or: python find_outliers.py [energy_thresh_meV force_thresh_meV [stress_thresh_GPa]]")
    print("")
    print(" Arguments:")
    print("   energy_thresh_meV  Optional energy RMSE threshold in meV/atom")
    print("   force_thresh_meV   Optional force RMSE threshold in meV/Angstrom")
    print("   stress_thresh_GPa  Optional stress RMSE threshold in GPa (omit to skip stress screening)")
    print("")
    print(" Input files:")
    print("   train.xyz")
    print("   energy_train.out")
    print("   force_train.out")
    print("   stress_train.out  (optional)")
    print("")
    print(" Output:")
    print("   selected.xyz")
    print("   remained.xyz")
    print("   selected_remained.png")
    print("")
    print(" Example: in interactive mode, choose 502 and enter thresholds when prompted")
    print("          python find_outliers.py 20 100 1.0")
    print("")


args = sys.argv[1:]
if args and args[0] in ("-h", "--help"):
    print_usage()
    sys.exit(0)
if args and len(args) not in (2, 3):
    print_usage()
    sys.exit(1)

energy_thresh = force_thresh = stress_thresh = None
if args:
    try:
        energy_thresh = float(args[0]) / 1000  # Convert meV/atom to eV/atom
        force_thresh = float(args[1]) / 1000   # Convert meV/Angstrom to eV/Angstrom
        if len(args) == 3:
            stress_thresh = float(args[2])     # GPa, no conversion needed
    except ValueError:
        print(" Error: thresholds must be numbers.")
        print("")
        print_usage()
        sys.exit(1)

# Function to parse xyz file and get natoms list and frames
def parse_xyz(filename):
    """
    Reads an XYZ file and returns a list of atom counts per structure and a list of frames.
    Each frame contains the number of atoms, comment line, and atom coordinates.
    """
    natoms = []
    frames = []
    with open(filename, 'r') as f:
        while True:
            line = f.readline().strip()
            if not line:
                break
            nat = int(line)
            natoms.append(nat)
            comment = f.readline().strip()
            atoms = []
            for _ in range(nat):
                atoms.append(f.readline().strip())
            frames.append((nat, comment, atoms))
    return natoms, frames

# Function to write xyz file
def write_xyz(filename, selected_frames):
    """
    Writes a list of frames to an XYZ file.
    Each frame includes the number of atoms, comment line, and atom coordinates.
    """
    with open(filename, 'w') as f:
        for nat, comment, atoms in selected_frames:
            f.write(f"{nat}\n")
            f.write(f"{comment}\n")
            for atom in atoms:
                f.write(f"{atom}\n")

# Function to calculate RMSE
def calculate_rmse(pred, actual):
    """
    Calculates the RMSE between predicted and actual values.
    Returns infinity if the input arrays are empty to avoid premature termination.
    """
    if len(pred) == 0:
        return 0.0
    return np.sqrt(np.mean((pred - actual) ** 2))

# Generalized select outliers
def select_outliers(rmse_func, err_func, thresh, candidates):
    """
    Iteratively removes structures with the highest errors until the RMSE is below the threshold.
    Args:
        rmse_func: Function to compute RMSE for the current set of structures.
        err_func: Function to compute per-structure errors for ranking.
        thresh: RMSE threshold (in meV/atom for energy, meV/Å for force, GPa for stress).
        candidates: Original frame indices eligible for this error metric.
    Returns:
        A set of indices of structures to be selected (high-error structures).
    """
    indices = list(candidates)
    selected = set()
    current_rmse = rmse_func(indices)
    if current_rmse <= thresh:
        return selected
    while current_rmse > thresh and len(indices) > 0:
        errors = err_func(indices)
        max_err_idx = np.argmax(errors)
        global_idx = indices.pop(max_err_idx)
        selected.add(global_idx)
        current_rmse = rmse_func(indices)
    return selected

# Load data
required_files = ['energy_train.out', 'force_train.out', 'train.xyz']
for f in required_files:
    if not os.path.isfile(f):
        print(f" Error: required file '{f}' not found.")
        sys.exit(1)

import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
})

energy_train = np.loadtxt('energy_train.out', ndmin=2)
force_train = np.loadtxt('force_train.out', ndmin=2)
natoms_list, frames = parse_xyz('train.xyz')
n_struct = len(natoms_list)
cum = np.cumsum([0] + natoms_list)
if not n_struct or energy_train.shape != (n_struct, 2) or force_train.shape != (cum[-1], 6):
    print(" Error: energy_train.out or force_train.out does not match train.xyz.")
    sys.exit(1)

stress_train = np.zeros((n_struct, 12))
valid_stress = np.zeros(n_struct, dtype=bool)
if os.path.isfile('stress_train.out') and os.path.getsize('stress_train.out') > 0:
    stress_train = np.loadtxt('stress_train.out', ndmin=2)
    if stress_train.shape != (n_struct, 12):
        print(" Error: stress_train.out does not match train.xyz.")
        sys.exit(1)
    valid_stress = np.all(
        np.isfinite(stress_train) & (np.abs(stress_train) <= 1e6) & (stress_train != -1e6),
        axis=1,
    )
stress_indices = np.flatnonzero(valid_stress)
if not len(stress_indices):
    print(" No valid stress labels. Screening by energy and force.")

if energy_thresh is None:
    try:
        energy_thresh = float(input(" Enter energy RMSE threshold (meV/atom): ")) / 1000
        force_thresh = float(input(" Enter force RMSE threshold (meV/Å): ")) / 1000
        if len(stress_indices):
            stress_thresh = float(input(" Enter stress RMSE threshold (GPa): "))
    except (EOFError, ValueError):
        print(" Error: enter numeric RMSE thresholds.")
        sys.exit(1)
elif stress_thresh is None and len(stress_indices):
    print(" No stress threshold given. Screening by energy and force.")

energy_rmse_func = lambda inds: calculate_rmse(energy_train[inds, 0], energy_train[inds, 1])
energy_err_func = lambda inds: np.abs(energy_train[inds, 0] - energy_train[inds, 1])

stress_rmse_func = lambda inds: np.mean([calculate_rmse(stress_train[inds, i], stress_train[inds, i+6]) for i in range(6)])
stress_err_func = lambda inds: np.sqrt(np.mean((stress_train[inds, :6] - stress_train[inds, 6:12]) ** 2, axis=1))

# Sum the squared force errors per frame once. Dataset RMSE still weights each atom equally.
atom_counts = np.asarray(natoms_list)
force_sq = (force_train[:, :3] - force_train[:, 3:6]) ** 2
force_sq_by_frame = np.asarray([force_sq[start:end].sum(axis=0)
                                for start, end in zip(cum[:-1], cum[1:])])
force_frame_rmse = np.sqrt(force_sq_by_frame.mean(axis=1) / atom_counts)

def force_rmse_func(indices):
    if not indices:
        return 0.0
    return np.sqrt(force_sq_by_frame[indices].sum(axis=0) / atom_counts[indices].sum()).mean()

all_indices = range(n_struct)
selected_energy = select_outliers(energy_rmse_func, energy_err_func, energy_thresh, all_indices)
selected_force = select_outliers(force_rmse_func, lambda inds: force_frame_rmse[inds], force_thresh, all_indices)
selected_stress = (
    select_outliers(stress_rmse_func, stress_err_func, stress_thresh, stress_indices)
    if len(stress_indices) and stress_thresh is not None else set()
)

# Union
selected_all = selected_energy | selected_stress | selected_force
left_set = set(range(n_struct)) - selected_all
left_indices = sorted(left_set)
selected_indices = sorted(selected_all)

# Save files
selected_frames = [frames[i] for i in selected_indices]
left_frames = [frames[i] for i in left_indices]
write_xyz('selected.xyz', selected_frames)
write_xyz('remained.xyz', left_frames)

# Colors
Remained_color = '#237B9F'
selected_color = '#EC817E' 

# Function to calculate dynamic axis limits
def calculate_limits(data1, data2, padding=0.08):
    all_data = np.concatenate((data1, data2))
    if len(all_data) == 0:
        return -1, 1
    data_min = np.min(all_data)
    data_max = np.max(all_data)
    data_range = data_max - data_min
    return data_min - padding * data_range, data_max + padding * data_range

# Create subplot
fig, axs = plt.subplots(1, 3, figsize=(12, 3.3), dpi=100)

# Energy plot
energy_left = energy_train[left_indices] if left_indices else np.empty((0, 2))
energy_select = energy_train[selected_indices] if selected_indices else np.empty((0, 2))
xmin_energy, xmax_energy = calculate_limits(energy_train[:, 1], energy_train[:, 0])
axs[0].set_xlim(xmin_energy, xmax_energy)
axs[0].set_ylim(xmin_energy, xmax_energy)
axs[0].plot(energy_left[:, 1], energy_left[:, 0], '.', markersize=10, label='Remained', color=Remained_color)
axs[0].plot(energy_select[:, 1], energy_select[:, 0], '.', markersize=10, label='Selected', color=selected_color)
axs[0].plot([xmin_energy, xmax_energy], [xmin_energy, xmax_energy], linewidth=1, color='red')
axs[0].set_xlabel('DFT energy (eV/atom)', fontsize=10)
axs[0].set_ylabel('NEP energy (eV/atom)', fontsize=10)
axs[0].legend(frameon=False)
axs[0].tick_params(axis='both', labelsize=10)

# RMSE for energy
energy_rmse = calculate_rmse(energy_left[:, 0], energy_left[:, 1]) * 1000
axs[0].text(0.3, 0.1, f'RMSE (Rem): {energy_rmse:.2f} meV/atom', transform=axs[0].transAxes, fontsize=10, verticalalignment='center')

# Force plot
force_left = np.vstack([force_train[cum[i]:cum[i+1]] for i in left_indices]) if left_indices else np.empty((0,6))
force_select = np.vstack([force_train[cum[i]:cum[i+1]] for i in selected_indices]) if selected_indices else np.empty((0,6))
xmin_force, xmax_force = calculate_limits(force_train[:, 3:6].reshape(-1), force_train[:, 0:3].reshape(-1))
axs[1].set_xlim(xmin_force, xmax_force)
axs[1].set_ylim(xmin_force, xmax_force)
axs[1].plot(force_left[:, 3:6].reshape(-1), force_left[:, 0:3].reshape(-1), '.', markersize=10, label='Remained', color=Remained_color)
axs[1].plot(force_select[:, 3:6].reshape(-1), force_select[:, 0:3].reshape(-1), '.', markersize=10, label='Selected', color=selected_color)
axs[1].plot([xmin_force, xmax_force], [xmin_force, xmax_force], linewidth=1, color='red')
axs[1].set_xlabel(r'DFT force (eV/Å)', fontsize=10)
axs[1].set_ylabel(r'NEP force (eV/Å)', fontsize=10)
axs[1].tick_params(axis='both', labelsize=10)
axs[1].legend(frameon=False)

# RMSE for force
if len(force_left) > 0:
    force_rmse_comps = [calculate_rmse(force_left[:, i], force_left[:, i + 3]) for i in range(3)]
    mean_force_rmse = np.mean(force_rmse_comps) * 1000
else:
    mean_force_rmse = 0.0
axs[1].text(0.35, 0.1, rf'RMSE (Rem): {mean_force_rmse:.2f} meV/Å', transform=axs[1].transAxes, fontsize=10, verticalalignment='center')

# Stress plot
if not len(stress_indices):
    axs[2].axis('off')
    axs[2].text(0.5, 0.5, 'No reference stress', ha='center', va='center')
else:
    stress_left_idx = [i for i in left_indices if valid_stress[i]]
    stress_select_idx = [i for i in selected_indices if valid_stress[i]]
    stress_left = stress_train[stress_left_idx] if stress_left_idx else np.empty((0, 12))
    stress_select = stress_train[stress_select_idx] if stress_select_idx else np.empty((0, 12))
    xmin_stress, xmax_stress = calculate_limits(stress_train[valid_stress, 6:12].reshape(-1), stress_train[valid_stress, 0:6].reshape(-1))
    axs[2].set_xlim(xmin_stress, xmax_stress)
    axs[2].set_ylim(xmin_stress, xmax_stress)
    axs[2].plot(stress_left[:, 6:12].reshape(-1), stress_left[:, 0:6].reshape(-1), '.', markersize=10, label='Remained', color=Remained_color)
    axs[2].plot(stress_select[:, 6:12].reshape(-1), stress_select[:, 0:6].reshape(-1), '.', markersize=10, label='Selected', color=selected_color)
    axs[2].plot([xmin_stress, xmax_stress], [xmin_stress, xmax_stress], linewidth=1, color='red')
    axs[2].set_xlabel('DFT stress (GPa)', fontsize=10)
    axs[2].set_ylabel('NEP stress (GPa)', fontsize=10)
    axs[2].tick_params(axis='both', labelsize=10)
    axs[2].legend(frameon=False)

    # RMSE for stress
    if len(stress_left) > 0:
        stress_rmse_comps = [calculate_rmse(stress_left[:, i], stress_left[:, i + 6]) for i in range(6)]
        mean_stress_rmse = np.mean(stress_rmse_comps)
    else:
        mean_stress_rmse = 0.0
    axs[2].text(0.4, 0.1, f'RMSE (Rem): {mean_stress_rmse:.3f} GPa', transform=axs[2].transAxes, fontsize=10, verticalalignment='center')

    # Adjust layout
plt.tight_layout()
fig.subplots_adjust(top=0.968, bottom=0.16, left=0.086, right=0.983, hspace=0.2, wspace=0.25)
plt.savefig('selected_remained.png', dpi=300)
