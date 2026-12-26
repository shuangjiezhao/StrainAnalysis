# Strain Analysis Toolkit

## Overview
The Strain Analysis Toolkit is a powerful Python package designed for in-depth analysis and visualization of structural deformations in 2D materials, such as graphene and Covalent Organic Frameworks (COFs). It provides a comprehensive set of tools to quantify and understand atomic-scale strain, enabling researchers to gain valuable insights into the mechanical behavior of these materials.

## Bonds that form or break
Bonds before and after relaxation are paired by atom and periodic image, so both structures must list the same atoms in the same order. If a bond exists on only one side, `prepare_G` and `prepare_COF` give a warning and list it as `(i, j, cell_offset)`:

- `bonds_formed`: bonds only in the optimized structure. Their `bond_diff` and `bond_strain` are `nan`, and `in_plane` draws them in grey.
- `bonds_broken`: bonds only in the original structure. They have no entry in `bond_diff`.

`prepare_COF` uses the same names with a `_cof` suffix.

## Units of the in-plane map
`in_plane` shows the change in bond length in Å by default. Pass `unit='percent'` to show percent strain, (after - before) / before * 100, instead. `vmin` and `vmax` are in the chosen unit.

```python
fig, ax = sa.in_plane(color=['green', 'yellow'], linewidth=1.5, unit='percent')
```

The percent values are stored in `bond_strain` (`bond_strain_cof` for a COF), in the same order as `bond_diff`.

## Strain tensor of each atom
A bond length change does not show the direction of the strain. `prepare_G` and `prepare_COF` therefore also fit a strain tensor to the bonds around each atom and store it in percent, one entry per atom:

- `strain_xx`: stretch along x
- `strain_yy`: stretch along y
- `strain_xy`: shear. This is the tensor component, half of the engineering shear angle.

`prepare_COF` uses the same names with a `_cof` suffix. `strain_map` draws one component:

```python
fig, ax = sa.strain_map(color=['blue', 'lightgrey', 'red'], component='xx')
```

Rotating or tilting a layer as a whole gives no strain, so ripples are not mistaken for compression. x and y are the axes of the original structure.

An atom needs two or more bonds that are not along one line. Atoms without a value, such as the hydrogen atoms of a COF, are `nan` and grey in the map. Atoms with only two bonds, at the edge of a flake or in a COF linker, also pick up changes in the bond angle, so read their values with care.

## Maps of the COF
`in_plane`, `out_plane` and `strain_map` draw the graphene by default. Pass `layer='cof'` to draw the COF after calling `prepare_COF`:

```python
fig, ax = sa.in_plane(color=['green', 'yellow'], linewidth=1.5, unit='percent', layer='cof')
fig, ax = sa.out_plane(color=['blue', 'red'], layer='cof')
```

The height map shows where each COF atom sits relative to the mean height of the relaxed COF. It is not the distance to the graphene, and not the change in height during relaxation.

## Key Features
- Atomic layer separation analysis
- Interlayer distance calculation
- Detailed strain mapping in both in-plane and out-of-plane directions
- Strain tensor of each atom (stretch along x and y, shear)
- Graphene and COF structure manipulation
- Customizable visualization options

## Installation

### Prerequisites
- Python 3.8 or higher
- NumPy
- Matplotlib
- ASE (Atomic Simulation Environment)

### Install via pip
```bash
pip install git+https://github.com/shuangjiezhao/StrainAnalysis.git
```
This also installs NumPy, Matplotlib and ASE if they are missing.

## Usage
This example runs as it is. It builds a small graphene sheet with a porous carbon sheet on top as a stand-in for a COF, and bends both slightly to imitate a relaxed structure.

```python
import matplotlib.pyplot as plt
import numpy as np
from ase.build import graphene

from strain_analysis import StrainAnalysis

# Build the original structure: graphene with a porous sheet 3.4 Å above it.
# For your own data, use ase.io.read("your_file") for both structures instead.
sheet = graphene(size=(6, 6, 1), vacuum=10)
sheet.pbc = True
frame = sheet.copy()
frame.positions[:, 2] += 3.4
pore_centre = frame.cell.cartesian_positions([10 / 18, 11 / 18, 0])  # centre of a hexagon
distance = np.linalg.norm((frame.positions - pore_centre)[:, :2], axis=1)
del frame[distance < 3.0]
original_structure = sheet + frame

# Imitate a relaxed structure with a smooth ripple
optimized_structure = original_structure.copy()
phase = 2 * np.pi * original_structure.get_scaled_positions()[:, 0]
optimized_structure.positions[:, 0] += 0.05 * np.sin(phase)
optimized_structure.positions[:, 2] += 0.3 * np.cos(phase)

# Initialize strain analysis
sa = StrainAnalysis()

# Separate layers (here index 0 is the graphene and index 1 the COF)
layers_before = sa.layer_sep(original_structure, True)
layers_after = sa.layer_sep(optimized_structure, True)

# Generate 2 x 2 flakes of each layer. The reference keeps relaxed atoms that
# crossed a cell boundary next to their original position.
graphene_before = sa.flake_generator(layers_before[0], 2, 2, 1)
graphene_after = sa.flake_generator(layers_after[0], 2, 2, 1, reference=layers_before[0])
cof_before = sa.flake_generator(layers_before[1], 2, 2, 1)
cof_after = sa.flake_generator(layers_after[1], 2, 2, 1, reference=layers_before[1])

# Height (z, in Å) that counts as zero out-of-plane displacement:
# here, the mean height of the original graphene layer
reference_distance = sa.d_vacuum(layers_before[0])

# Prepare the graphene data (needed by out_plane and in_plane)
sa.prepare_G(graphene_before, graphene_after, reference_distance)

# Prepare the COF data (needed by add_COF and layer='cof')
sa.prepare_COF(cof_before, cof_after)

# Map the out-of-plane displacement
fig, ax = sa.out_plane(color=['blue', 'red'])

# Map the in-plane bond length changes
fig, ax = sa.in_plane(color=['green', 'yellow'], linewidth=1.5)

# Map the stretch along x, atom by atom, for the graphene and the COF
sa.strain_map(color=['blue', 'lightgrey', 'red'], component='xx')
sa.strain_map(color=['blue', 'lightgrey', 'red'], component='xx', layer='cof')

# Map the height of the COF
sa.out_plane(color=['blue', 'red'], layer='cof')

# Draw the COF on top of the in-plane map and save it as ./cof_frame.png.
# The folder must already exist and its path must end with a slash.
sa.add_COF(fig, ax, 'black', 'cof_frame', './', clear_after='False')

plt.show()
```

`from optimized_strain_analysis import StrainAnalysis` also still works.

## Contributing
We welcome contributions to this project! If you have any ideas, bug fixes, or feature requests, please feel free to submit a pull request. Before starting, please review the contributing guidelines.

## License
This project is licensed under the MIT License.
