"""
=============================================================================
GPUMDkit: A User-Friendly Toolkit for GPUMD and NEP
Repository: https://github.com/zhyan0603/GPUMDkit
Citation: Z. Yan et al., GPUMDkit: A User-Friendly Toolkit for GPUMD and NEP,
          MGE Advances, 2026, 4, e70074 (https://doi.org/10.1002/mgea.70074)
=============================================================================
Script:     out2exyz.py
Category:   Format Conversion Scripts
Purpose:    Convert VASP OUTCAR files to extended XYZ format with energy,
            forces, and virial information.
Usage:      gpumdkit.sh -out2exyz <directory>
            python out2exyz.py <directory>
Arguments:
  directory  Root directory to search for OUTCAR files
Output:
  train.xyz  Converted structures in extxyz format
Author:     Zihan YAN (yanzihan@westlake.edu.cn)
Last-modified: 2026-11-10
=============================================================================
"""

import os, sys

args = sys.argv[1:]
if len(args) < 1 or args[0] in ("-h", "--help"):
    print(" Usage: gpumdkit.sh -out2exyz <directory>")
    print("    or: python out2exyz.py <directory>")
    print("")
    print(" Arguments:")
    print("   directory   Root directory to search for OUTCAR files")
    print("")
    print(" Output:")
    print("   train.xyz   Converted structures in extxyz format")
    print("")
    print(" Example: gpumdkit.sh -out2exyz .")
    print("")
    sys.exit(0 if args and args[0] in ("-h", "--help") else 1)

import numpy as np
from ase.io import read, write
from ase import Atoms, Atom
from tqdm import tqdm

def Convert_atoms(atom):
    """Store the virial and free energy; return False when the frame has no stress."""
    has_stress = 'stress' in atom.calc.results
    if has_stress:
        xx,yy,zz,yz,xz,xy = -atom.calc.results['stress']*atom.get_volume()
        atom.info['virial'] = np.array([(xx, xy, xz), (xy, yy, yz), (xz, yz, zz)])
        del atom.calc.results['stress']
    atom.calc.results['energy'] = atom.calc.results['free_energy']
    del atom.calc.results['free_energy']
    return has_stress

def find_outcar(start_path='.'):
    result = []
    for root, dirs, files in os.walk(start_path):
        if 'OUTCAR' in files:
            result.append(os.path.join(root, 'OUTCAR'))
    return result

def is_converged(outcar_path):
    with open(outcar_path, 'r') as f:
        lines = f.readlines()
    
    nsw = None
    nelm = None
    actual_steps = 0
    has_ediff = False
    
    for line in lines:
        stripped_line = line.strip()
        
        if 'number of steps for IOM' in line:
            # Typical: "   NSW    =      0    number of steps for IOM"
            parts = line.split('=')
            if len(parts) > 1:
                nsw_str = parts[1].split()[0]
                try:
                    nsw = int(nsw_str)
                except ValueError:
                    pass
        
        if 'NELM' in line and 'of ELM steps' in line:
            # Typical: "   NELM   =     60;   NELMDL=      0     of ELM steps"
            parts = line.split('=')
            if len(parts) > 1:
                nelm_str = parts[1].split(';')[0].strip()
                try:
                    nelm = int(nelm_str)
                except ValueError:
                    pass
        
        if 'Iteration' in stripped_line:
            actual_steps += 1
        
        if 'aborting loop because EDIFF is reached' in line:
            has_ediff = True
    
    if nsw is None or nelm is None:
        return False  # Couldn't parse essential info, treat as non-converged
    
    if nsw != 0:
        return True  # Following the shell script logic: assume converged if NSW != 0
    
    # For NSW == 0
    if has_ediff:
        if actual_steps < nelm:
            return True
        else:
            return False
    else:
        return False

if not os.path.isdir(sys.argv[1]):
    print(f" Error: directory '{sys.argv[1]}' does not exist.")
    sys.exit(1)

file_list = find_outcar(start_path=sys.argv[1])
if not file_list:
    print(f" Error: no OUTCAR found under '{sys.argv[1]}'; train.xyz was not written.")
    sys.exit(1)

cnum = 0     # total number of configuration
no_stress_num = 0   # frames without stress, written without virial
atoms_list, err_list, non_converged_list = [], [], []
for file_path in tqdm(file_list):
    if not is_converged(file_path):
        non_converged_list.append(file_path)
        continue
    
    try:
        atoms = read(file_path, format='vasp-out', index=":")
    except Exception:
        err_list.append(file_path)
        continue
    
    try:
        converted = []
        missing_stress = 0
        for ai in range(len(atoms)):
            if not Convert_atoms(atoms[ai]):
                missing_stress += 1
            converted.append(atoms[ai])
    except Exception:
        err_list.append(file_path)
        continue
    atoms_list.extend(converted)
    no_stress_num += missing_stress
    cnum += len(converted)

if not atoms_list:
    print(" Error: no valid converged configurations found; train.xyz was not written.")
    sys.exit(1)

write('train.xyz', atoms_list, format='extxyz')
print(' The total number of configurations is: {} \n'.format(cnum))
if no_stress_num:
    print(f" Note: {no_stress_num} configurations have no stress in OUTCAR (e.g. ISIF = 0)")
    print("       and were written without virial.\n")

if err_list:
    print(" The list of failed calculation files is as follows.")
    for err_filename in err_list:
        print(err_filename)
else:
    print(" All reads are successful!")

if non_converged_list:
    print(" The list of non-converged calculation files is as follows.")
    for non_conv_filename in non_converged_list:
        print(non_conv_filename)
else:
    print(" All calculations are converged!")
