<div align="center">
  <h1>🔄 Format Conversion Scripts</h1>
    <p style="text-align: justify;">This directory contains utilities for converting between different file formats commonly used in computational materials science.</p>
</div>

## Overview

The format conversion scripts provide seamless interconversion between:
- **VASP** (POSCAR, OUTCAR) ↔ extxyz
- **CP2K** output → extxyz
- **ABACUS** output → extxyz  
- **LAMMPS** dump or data file → extxyz
- **CIF** → POSCAR/extxyz
- **DeepMD** `npy` datasets → extxyz
- Adding metadata (group labels, weights)
- Frame extraction and manipulation

---

## Quick Command Reference

| Source Format | Target Format | Command |
|---------------|---------------|---------|
| OUTCAR | extxyz | `gpumdkit.sh -out2xyz <dir>` |
| OUTCAR with BEC data | extxyz | `gpumdkit.sh -out2xyz_bec <dir>` |
| OUTCAR | extxyz | `gpumdkit.sh -out2exyz <dir>` |
| POSCAR | extxyz | `gpumdkit.sh -pos2exyz <poscar> <xyz>` |
| extxyz | POSCAR | `gpumdkit.sh -exyz2pos <xyz>` |
| POSCAR | LAMMPS | `gpumdkit.sh -pos2lmp <poscar> <lmp>` |
| XDATCAR | extxyz | `gpumdkit.sh -xdat2exyz XDATCAR dump.xyz` |
| LAMMPS dump or data | extxyz | `gpumdkit.sh -lmp2exyz <dump_or_data> <elem...>` |
| CIF | extxyz | `gpumdkit.sh -cif2exyz <input.cif> <output.xyz>` |
| CIF | POSCAR | `gpumdkit.sh -cif2pos <input.cif> <output.vasp>` |
| Add groups | - | `gpumdkit.sh -addgroup <poscar> <elem...>` |
| Add weight | - | `gpumdkit.sh -addweight <in> <out> <weight>` |
| Replicate1 | - | `gpumdkit.sh -replicate input.vasp output.vasp 2 2 2` |
| Replicate2 | - | `gpumdkit.sh -replicate input.vasp output.vasp <target_num>` |
| Get frame | - | `gpumdkit.sh -get_frame <extxyz> <index>` |
| Clean extxyz | - | `gpumdkit.sh -clean_xyz <input.xyz> <output.xyz>` |
| ASE traj | extxyz | `gpumdkit.sh -traj2exyz <input.traj> <output.xyz>` |
| DeepMD `npy` directory | extxyz | `gpumdkit.sh -dp2xyz <input_dir/> [output.xyz]` |

---

## Scripts

### dp2xyz.py

Recursively converts DeepMD `npy` datasets to extxyz. The directory must
contain DeepMD dataset files such as `type.raw`, `type_map.raw`, and `set.000/`.

```bash
gpumdkit.sh -dp2xyz database train.xyz
```

The output argument is optional and defaults to `train.xyz`. This conversion
requires `dpdata` and `ase`; use `gpumdkit.sh -doctor` to check whether the
optional package is available before running it.

---

### add_groups.py

---

This script adds group labels to structures based on specified elements.

#### Usage

```
python add_groups.py <filename> <Symbols1> <Symbols2> ...
```

- `<filename>`: The path to the input file (e.g., POSCAR).
- `<Symbols>`: Space-separated list of element symbols to group (e.g., Li Y Cl).

#### Example

```sh
python add_groups.py POSCAR Li Y Cl
```

#### Command-Line Mode Example

```
gpumdkit.sh -addgroup POSCAR Li Y Cl
```

This command will read the `POSCAR` file and add group labels for the elements `Li`, `Y`, and `Cl`. The output will be saved to a file named `model.xyz`.



### add_weight.py

---

This script adds weight labels to structures.

#### Usage

```
python add_weight.py <input_file> <output_file> <new_weight>
```

- `<input_file>`: The path to the input file (e.g., train.xyz).
- `<output_file>`: The path to the output file (e.g., train_weighted.xyz).
- `<new_weight>`: The `weight` you need to change.

#### Example

```sh
python add_weight.py train.xyz train_weighted.xyz 5
```

#### Command-Line Mode Example

```
gpumdkit.sh -addweight train.xyz train_weighted.xyz 5
```

This command will read the `train.xyz` file and add `Weight=5` labels for all structures. The output will be saved to a file named `train_weighted.xyz`.



### exyz2pos.py

---

This script converts all frames in an `extxyz` file to `POSCAR` format.

#### Usage

```sh
python exyz2pos.py <extxyz_file>
```

#### Example

```sh
python exyz2pos.py structs.xyz
```

#### Command-Line Mode Example

```
gpumdkit.sh -exyz2pos structs.xyz
```

This command converts all frames in `structs.xyz` to `POSCAR_1.vasp`,
`POSCAR_2.vasp`, and so on in the current directory. Atoms are grouped by
element using the order in which each element first appears in the input
trajectory, and velocities are not exported.



### pos2exyz.py

---

This script converts a `POSCAR` file to `extxyz` format.

#### Usage

```
python pos2exyz.py <POSCAR_file> <extxyz_file>
```

- `<POSCAR_file>`: The path to the input `POSCAR` file.
- `<extxyz_file>`: The desired name for the output `extxyz` file.

#### Example

```
python pos2exyz.py POSCAR model.xyz
```

#### Command-Line Mode Example

```
gpumdkit.sh -pos2exyz POSCAR model.xyz
```

This command will read the `POSCAR` file and convert it to `model.xyz` in `extxyz` format.



### pos2lmp.py

---

This script converts a `POSCAR` file to `lammps-data` format.

#### Usage

```
python pos2lmp.py <poscar_file> <lammps_data_file>
```

- `<poscar_file>`: The path to the input `POSCAR` file.
- `<lammps_data_file>`: The desired name for the output `lammps-data` file.

#### Example

```
python pos2lmp.py POSCAR lammps.data
```

#### Command-Line Mode Example

```
gpumdkit.sh -pos2lmp POSCAR lammps.data
```

This command will read the `POSCAR` file and convert it to `lammps.data` in `lammps-data` format.



### split_single_xyz.py

---

This script splits an `extxyz` file into individual frames, each written to a separate file.

#### Usage

```
python split_single_xyz.py <extxyz_file>
```

This command will split all frames in `extxyz_file` into separate files named `model_1.xyz`, `model_2.xyz`, and so on.



### out2exyz.py

---

This script searches a directory for VASP `OUTCAR` files and writes the converged configurations to `train.xyz` in extxyz format.

#### Usage

```
python out2exyz.py <directory>
```

#### Example

```sh
python out2exyz.py ./
```

#### Command-Line Mode Example

```
gpumdkit.sh -out2exyz ./
```

The output file is `train.xyz` in the terminal's current directory, not necessarily the input directory. Existing `train.xyz` is overwritten. The shell route `gpumdkit.sh -out2xyz <directory>` (also menu `101`) instead deletes/recreates `NEPdataset/` in the current directory and writes `NEPdataset/train.xyz`; back up existing results before repeating it.

### out2xyz_bec.sh

This shell converter searches recursively for VASP `OUTCAR` files and writes one
final configuration per file to `NEPdataset/train.xyz`. When an OUTCAR contains
a complete `BORN EFFECTIVE CHARGES` block, the output includes the per-atom
`bec:R:9` property. OUTCARs without a BEC block are converted without that
property and produce a warning.

```sh
gpumdkit.sh -out2xyz_bec ./
```

Like the regular shell route, this command deletes and recreates an existing
`NEPdataset/` in the terminal's current directory.



### cif2pos.py

---

This script converts a CIF file to VASP POSCAR format.

#### Usage

```
python cif2pos.py <input.cif> <output.vasp>
```

#### Example

```sh
python cif2pos.py input.cif POSCAR.vasp
```

#### Command-Line Mode Example

```
gpumdkit.sh -cif2pos input.cif POSCAR.vasp
```



### cif2exyz.py

---

This script converts a CIF file to extxyz format.

#### Usage

```
python cif2exyz.py <input.cif> <output.xyz>
```

#### Example

```sh
python cif2exyz.py input.cif model.xyz
```

#### Command-Line Mode Example

```
gpumdkit.sh -cif2exyz input.cif model.xyz
```



### xdatcar2exyz.py

---

This script converts a VASP `XDATCAR` trajectory to extxyz format.

#### Usage

```
python xdatcar2exyz.py <XDATCAR> <output.xyz>
```

#### Example

```sh
python xdatcar2exyz.py XDATCAR dump.xyz
```

#### Command-Line Mode Example

```
gpumdkit.sh -xdat2exyz XDATCAR dump.xyz
```



### lmp2exyz.py

---

This script converts a LAMMPS text dump (all frames) or data file (one structure, `units metal`) to `extxyz`. Compressed inputs (`.gz`, `.bz2`, `.xz`) are detected automatically. For text dumps, only atomic coordinates and cell vectors are kept (calculator placeholders and non-structural columns such as forces, velocities, charges, or custom fields are stripped). For data files the box origin is moved to zero, atoms are wrapped into the cell, and velocities (Å/fs), masses, and charges are kept when present.

#### Usage

```
python lmp2exyz.py <input_file> <element1> <element2> ...
```

- `<input_file>`: The LAMMPS text dump or data file.
- `<element>`: The order of the specified elements.

#### Example

```sh
python lmp2exyz.py dump.lammpstrj Li Y Cl
```

#### Command-Line Mode Example

```
gpumdkit.sh -lmp2exyz dump.lammpstrj Li Y Cl
gpumdkit.sh -lmp2exyz model.data Li Y Cl
```

The result is written to `dump.xyz`.



### get_frame.py

---

This script will read the `extxyz` file and return the specified frame by its 1-based index.

#### Usage

```
python get_frame.py <extxyz_file> <frame_index>
```

- `<extxyz_file>`: The path to the input `extxyz` file.
- `<frame_index>`: The 1-based index of the specified frame; the first frame is `1`.

#### Example

```sh
python get_frame.py dump.xyz 1000
```

#### Command-Line Mode Example

```
gpumdkit.sh -get_frame dump.xyz 1000
```

You will get the `frame_1000.xyz` file after perform the script.



### clean_xyz.py

---

This script removes stress, virial, force, and calculator result information from an extxyz file and writes the cleaned structures to a new extxyz file.

#### Usage

```
python clean_xyz.py <input.xyz> <output.xyz>
```

#### Example

```sh
python clean_xyz.py train.xyz train_clean.xyz
```

#### Command-Line Mode Example

```
gpumdkit.sh -clean_xyz train.xyz train_clean.xyz
```



### traj2exyz.py

---

This script converts an ASE `.traj` file to extxyz format.

#### Usage

```
python traj2exyz.py <input.traj> <output.xyz>
```

#### Example

```sh
python traj2exyz.py input.traj output.xyz
```

#### Command-Line Mode Example

```
gpumdkit.sh -traj2exyz input.traj output.xyz
```



## Contributing

To add new format converters:

1. **Follow naming**: `<source>2<target>.py`
2. **Handle errors**: Validate input format before processing
3. **Document**: Add usage to this README
4. **Update gpumdkit.sh**: Add command-line flag if appropriate

See [CONTRIBUTING.md](../../CONTRIBUTING.md) for detailed guidelines.

---

Thank you for using GPUMDkit! If you have questions about format conversion, please open an issue on our [GitHub repository](https://github.com/zhyan0603/GPUMDkit/issues) or contact Zihan YAN (yanzihan@westlake.edu.cn).
