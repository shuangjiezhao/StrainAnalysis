# Strain Analysis Toolkit

## Overview
The Strain Analysis Toolkit is a powerful Python package designed for in-depth analysis and visualization of structural deformations in 2D materials, such as graphene and Covalent Organic Frameworks (COFs). It provides a comprehensive set of tools to quantify and understand atomic-scale strain, enabling researchers to gain valuable insights into the mechanical behavior of these materials.

## Up and down in the height maps
**Up (positive) always means from the graphene to the COF.** In the graphene map, positive bonds bulge toward the COF. In the COF map, positive bonds bulge away from the graphene.

Files do not follow such a rule by themselves. One structure may be saved as COF/graphene/other and the next as other/graphene/COF, and a relaxed structure can be reversed by opening it in a viewer and saving it. `align_structures` corrects both cases, so that the same sign has the same meaning for every structure:

```python
original_structure, optimized_structure = sa.align_structures(original_structure, optimized_structure)
print(sa.flipped)  # True if the two files had their layers in opposite order
```

Call it on the complete structures, before `layer_sep`. It finds the vacuum by itself, and also undoes in-plane rotations, atoms wrapped to the other side of the cell, and shifts of the whole structure by more than 1 Å.

- Graphene is recognised as a sheet of carbon atoms with three bonds each, and the COF as any other layer that contains carbon. If the COF could be on either side, or one of the two is missing, you get an error that lists the layers. Name them yourself then, for example `sa.align_structures(original_structure, optimized_structure, graphene=0, cof=1)`. For a stack without graphene, pass the layer below the COF as `graphene`.
- Both files must list the same atoms in the same order. Grouping the atoms by element is fine if the order within each element is kept. Otherwise you get an error.
- After a flip or a shift, atoms that were held fixed during relaxation are put back to their original place. If there are none, the center of mass is, because a free relaxation does not move it.
- Leave out `sa.mirror(layer, 'xy')` from earlier scripts. It would turn the heights around again, while the label still says graphene to COF.
- A single flat layer looks the same from both sides. You then get a warning, and the structure is not turned.

`prepare_G` measures heights from the mean height of the original graphene, so you do not need to give it a reference height. You can still pass your own as the third argument.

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

## Height maps: up, down and zero
In every height map the first color means down, the last one up, and the middle color is always zero. By default blue is down, grey is zero and red is up. The scale runs from `-limit` to `limit`.

Without `limit` the scale is fitted to the structure, so the same shade means a different height in another figure. To compare structures, give all of them the same limit. `common_limit` finds one that fits:

```python
limit = StrainAnalysis.common_limit([sa_1, sa_2])   # one StrainAnalysis object per structure
sa_1.out_plane(limit=limit)
sa_2.out_plane(limit=limit)
```

An arrow at the end of a colorbar means that some values lie beyond the scale. The label says which direction is up. `vmin` and `vmax` still set an uneven scale.

## Two color modes: smooth gradient or fixed ranges
Every map can show its values in two ways:

- `mode='gradient'` (default) changes the color smoothly with the value, so gradual changes stay visible.
- `mode='ranges'` gives each range of values its own color, so you can read off which range a bond or an atom is in.

```python
sa.out_plane(mode='gradient')
sa.out_plane(mode='ranges')                                      # 7 equal ranges
sa.out_plane(ranges=[-0.3, -0.2, -0.1, -0.02, 0.02, 0.1, 0.2, 0.3])   # your own boundaries in Å
```

`ranges` is a list of boundaries from low to high, in the unit of the map, or the number of equal ranges. Giving `ranges` selects the mode by itself. Both modes work in `out_plane`, `in_plane`, `strain_map` and `compare_layers`, and in `add_COF` when it colors the COF by its values.

```python
sa.in_plane(unit='percent', ranges=[-3, -2, -1, -0.2, 0.2, 1, 2, 3])
sa.compare_layers('strain_ranges', './', values='percent', mode='ranges')
```

**Colors.** Without `color`, blues are negative, grey is around zero, and yellow to dark red is positive. The seven default colors can be told apart by color-blind readers too; with more than three ranges on one side of zero, neighbors become more similar. To choose the colors yourself, give one per range:

```python
sa.out_plane(ranges=[-0.3, -0.1, 0.1, 0.3], color=['blue', 'lightgrey', 'red'])
```

If the number of colors differs from the number of ranges, they are spread over the ranges with the middle color at zero.

**Comparing structures.** The same list of boundaries gives the same colors in every figure. With a number of ranges, the boundaries depend on the largest value, so pass a common `limit` as well. The ranges cover at least `limit`, which is rounded up to give round boundaries.

```python
limit = StrainAnalysis.common_limit([sa_1, sa_2])
sa_1.out_plane(mode='ranges', limit=limit)
sa_2.out_plane(mode='ranges', limit=limit)
```

A boundary belongs to the range above it. Values beyond the last boundary get the color of the last range, and the colorbar shows an arrow. Include a range around zero, such as -0.02 to 0.02, so that tiny changes stay grey.

In `in_plane`, a gradient of your own colors still runs from the smallest to the largest value. Pass `limit`, or leave out `color`, to put zero in the middle.

**Stretching a gradient.** Three options show more detail where most values are. They work in every map with a gradient:

```python
sa.out_plane(gradient_range=(-0.1, 0.1))                            # one solid color below -0.1 and one above 0.1
sa.out_plane(ranges=[-0.4, -0.1, 0.1, 0.4], weights=[1, 3, 1])      # the middle range gets 3/5 of the gradient
sa.out_plane(mode='gradient', ranges=[-0.4, -0.1, 0.1, 0.4])        # every range gets the same share
```

`color` can also be the name of a matplotlib colormap, such as `'RdBu_r'`.

**Boundaries from percentiles.** `percentile_ranges` finds boundaries that hold a given share of the values, such as the lowest and highest 10 %. Pass all structures that you compare. Boundaries from one structure alone differ from the next one, and the same color would then mean different values.

```python
bounds = StrainAnalysis.percentile_ranges([sa_1, sa_2], (10, 90), values='height')
sa_1.out_plane(['blue', 'lightgrey', 'red'], ranges=bounds)
sa_2.out_plane(['blue', 'lightgrey', 'red'], ranges=bounds)
```

## Distance between two graphene layers, and the published color styles
`distance_map` shows how far each atom is from another layer, for example how close the two graphene sheets of a graphene/COF/graphene stack come inside the pores. Prepare one graphene with `prepare_G`, then pass the other one from the optimized structure:

```python
original_structure, optimized_structure = sa.align_structures(original_structure, optimized_structure, graphene=0, cof=2)
layers_before = sa.layer_sep(original_structure, True)
layers_after = sa.layer_sep(optimized_structure, True)
# ... build the flakes of layers 0 and call prepare_G, as in the example below
fig, ax = sa.distance_map(layers_after[1], show_axes=True)
```

The layer numbers depend on your file. With graphene on both sides of the COF, `align_structures` needs `graphene` and `cof`; without them it gives an error that lists the layers.

By default the map uses fixed ranges with boundaries at 3, 3.48, 4, 6, 6.52 and 7 Å, from blue (close) to red (far), as in Figure 4b of [Zhao et al., *Small* 2026, e73525](https://doi.org/10.1002/smll.73525). `ranges`, `color` and `mode='gradient'` change this. `linewidth=0.3, size=1` gives the thin lines of the figure. `sa.interlayer_distance(other)` returns the numbers.

The distance only needs the optimized structure. Without an original one, prepare the same flake twice: `sa.prepare_G(flake, flake)`.

**Two definitions of the distance.** They are the same only where the two sheets are mirror images of each other:

- `method='sheet'` (default) is the vertical distance to the other sheet itself. Its height is interpolated between its atoms, at the position of each atom. Atoms with nothing opposite, such as graphene over the pores when the other layer is the COF, are grey.
- `method='midplane'` is the definition of the published figure: twice the height of the atom above or below the plane halfway between the mean heights of the two sheets. It needs two full sheets.

```python
sa.distance_map(layers_after[1], linewidth=0.3, size=1, method='midplane')   # as published
difference = sa.interlayer_distance(layers_after[1], method='midplane') - sa.interlayer_distance(layers_after[1])
```

If one sheet bends more than the other, `'midplane'` gives two different distances at the same place, too small on one sheet and too large on the other. In a model where the sheets bend by 2.1 and 1.5 Å, it is off by up to about 0.5 Å. A tilt of the whole stack has a similar effect. Check `difference` before you use `'midplane'` for numbers.

**Sideways movement.** `sliding_map(other)` shows how far each atom is from the closest atom of the other sheet in the plane, so perfect stacking gives zero. In AB stacking only every second atom has a partner, the others are grey. This works up to half a bond length (0.71 Å); beyond that the closest atom is a different one than before. `sa.sliding(other)` returns the numbers.

```python
sa.sliding_map(layers_after[1], vmax=0.05)   # the same vmax for all structures
StrainAnalysis.lattice_change(original_structure, optimized_structure)   # a, b and gamma, in percent
```

The gradient of Figure 4c is available for the bond length change:

```python
fig, ax = sa.in_plane(color='paper', linewidth=1, show_axes=True)
```

It runs from red (shortest) through cyan to blue (longest). This is the other way round than the default colors, where blue means shorter and red longer, so do not mix both in one comparison. As in the paper, the scale is fitted to each structure. To make a color mean the same change in several structures, share the scale:

```python
vmin, vmax = StrainAnalysis.common_range([sa_1, sa_2], 'angstrom')
sa_1.in_plane(color='paper', vmin=vmin, vmax=vmax)
sa_2.in_plane(color='paper', vmin=vmin, vmax=vmax)
```

`show_axes=True` labels x and y in Å. It also works in `out_plane` and `strain_map`.

## The COF on top of graphene
There are three ways to show both layers in one figure. Call `prepare_G` and `prepare_COF` first.

**Compare a quantity in both layers.** `compare_layers` uses one color scale, so the same color means the same value in the graphene and in the COF. The COF has thick bonds with a black border.

```python
sa.compare_layers('strain', './', values='percent')
sa.compare_layers('height', './', values='height', limit=0.3)
```

`values` is `'percent'` or `'angstrom'` (bond length change), `'xx'`, `'yy'` or `'xy'` (strain tensor) or `'height'` (from the mean height of each layer). For the same scale in several figures, use `limit=StrainAnalysis.common_limit([sa_1, sa_2], 'percent')`.

**Show where the COF lies on a graphene map.** `add_COF` draws it in one color with a white border. Black or grey does not clash with the colors of the map.

```python
fig, ax = sa.out_plane()
sa.add_COF(fig, ax, 'black', 'cof_on_height', './', show_hydrogens=False)
```

`linewidth`, `outline` and `atom_size` set the sizes. `linewidth=0.5, outline=0, transparancy=0.7` gives thin lines as in earlier versions.

**Color the COF by element or by its own values.** Use a map in greys below it, so that only one layer is colored:

```python
fig, ax = sa.out_plane(color=['lightgrey', '0.2'])
sa.add_COF(fig, ax, 'elements', 'cof_elements', './', show_atoms=True)
sa.add_COF(fig, ax, ['blue', 'lightgrey', 'red'], 'cof_strain', './', values='percent')
```

`'elements'` adds a legend, and a dict such as `{'N': 'orange'}` replaces single colors. A list of colors adds a second colorbar below the map.

## Corrugation over the pores
`corrugation_analysis` finds the places where graphene bends into the pores of the COF. For each relaxed structure it gives the pore centers, the size of a flat bottom, a fitted surface, and three plots: a contour map, the fit in 3D, and a cross-section through two pores.

```python
from corrugation_analysis import CorrugationAnalyzer

analyzer = CorrugationAnalyzer(input_path='./input/', output_path='./output/', file_pattern='*.in')
analyzer.process_all_files()          # prints a table; the numbers are in analyzer.results
analyzer.create_all_plots()           # or create_contour_plots_only(), create_3d_plots_only(), ...
```

`run_analysis(input_path=..., output_path=..., **settings)` does the same in one call. Name the files after the pore size, such as `25.in`, to sort them by it. For a structure that is already loaded, `analyzer.analyze(atoms)` returns the numbers.

- **Input:** graphene/COF or graphene/COF/graphene with a cell that repeats along x and y. Layers are separated by their bonds. With two graphene sheets, `configure_analysis(layer='upper')` (default) or `'lower'` selects one.
- **Heights** are measured from the mean height of the sheet. Up (positive) is from the graphene to the COF, so pores are red in every figure, whatever the layer order in the file. `configure_plots(positive='z')` uses the direction in the file instead: with the COF below the sheet, pores are then negative and blue.
- **Pores** are connected groups of atoms in the 30 % of the height range closest to the COF. All pores of the cell are used, and a pore may cross the cell boundary.
- **Fit:** a truncated cone for every pore and its periodic images. `surface_params` holds the height between the pores, and then the depth, width, `plateau_level` and `plateau_radius`. Use `configure_analysis(symmetric_pores=False)` if the cell has pores of different size. R² tells how well this shape describes the sheet.
- **Flat region:** the bottom is the mean height within `first_radius` (2 Å). From there, rings of `radius_step` (0.5 Å) are added while at least 80 % of their atoms are within `flatness_threshold` (0.02 Å) of the bottom. The search ends half way to the next pore, or at `last_radius`. The radius is accurate to about 1 Å, because atoms are only found at certain distances. If the pore center is in the middle of a hexagon, the second ring of atoms (2.84 Å) must be level too, because the first six atoms have the same height in every round bowl. If the atoms scatter by about as much as the threshold, a flat bottom is reported as not flat, so use a larger threshold then.

Every smooth pore is level at its center, so check more than one threshold before calling a bottom flat:

```python
analyzer.scan_thresholds(25.0, [0.01, 0.02, 0.05, 0.1])
```

If the radius hardly changes, the bottom is flat. In a round bowl it keeps growing with the threshold.

The plots are centered on a pore. All structures of a folder share one color scale. `configure_contour_plots`, `configure_3d_plots` and `configure_cross_plots` set limits and tick intervals, and `configure_contour_plots(ranges=[-1, -0.5, -0.1, 0.1, 0.5, 1])` gives each range of heights its own color. `configure_fonts` sets the font sizes. `print_current_config()` lists all settings.

## Export the numbers and compare structures
`export_data` saves the numbers behind the maps as CSV files, for Origin, Excel or your own scripts. `summary` puts several structures in one table. Use one `StrainAnalysis` object per structure, and call `prepare_G` and, or, `prepare_COF` first:

```python
from strain_analysis import export_data, summary

export_data(sa_1, 'structure_1', './')   # structure_1_graphene_bonds.csv, structure_1_graphene_atoms.csv, and the same for cof
rows = summary({'structure 1': sa_1, 'structure 2': sa_2}, './summary.csv')
```

The folder must already exist. Lengths and positions are in Å, strains in percent, and atoms are counted from 0.

- **Bonds file:** one row per bond, with its two atoms, the length before and after, the change and the strain. `status` is `kept`, `formed` or `broken`.
- **Atoms file:** one row per atom, with its position before and after, its height as in `out_plane`, and its strain tensor.
- **Summary:** one row per structure and layer. For the bond length change, the bond strain and each strain tensor component it has `mean`, `mean_abs` (mean of the absolute values, so that stretched and compressed bonds do not cancel), `std` (standard deviation, divided by n), `min` and `max`.

Values that do not exist are empty cells. Bonds that formed or broke have no length change, so they are left out of the statistics and counted in `bonds_formed` and `bonds_broken`. Atoms without a strain tensor are left out too; `atoms_with_strain` says how many remain.

Bonds are found by distance with a generous cutoff: about 2.1 Å for C-C and 1.7 Å for C-H. A bond that is stretched but still shorter than that counts as kept, with a large strain.

**Averages of a flake include its edge.** A flake lacks the bonds across its edge, and its edge atoms have fewer bonds. In the example below, the mean `strain_xx` of the graphene is 0.22 % for the 2 x 2 flake but 0.37 % for the infinite layer. To compare structures, prepare a second object with the periodic layers themselves, for example `sa_cell.prepare_G(layers_before[0], layers_after[0])`, and pass that to `summary`.

## Key Features
- Atomic layer separation analysis
- Interlayer distance calculation, on average or as a map
- Sideways movement between two sheets, and change of the cell
- Heights with the same sign for every structure, in whichever order the layers were saved
- Detailed strain mapping in both in-plane and out-of-plane directions
- Strain tensor of each atom (stretch along x and y, shear)
- Pore centers, flat regions and corrugation of graphene on a COF
- Graphene and COF structure manipulation
- Smooth gradient or fixed color ranges in every map
- CSV export, and a summary table to compare structures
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

# Turn both structures so that the COF is above the graphene, in whichever
# order the layers were saved. Positive heights then point toward the COF.
original_structure, optimized_structure = sa.align_structures(original_structure, optimized_structure)
print("Layers were reversed:", sa.flipped)

# Separate layers (here index 0 is the graphene and index 1 the COF)
layers_before = sa.layer_sep(original_structure, True)
layers_after = sa.layer_sep(optimized_structure, True)

# Generate 2 x 2 flakes of each layer. The reference keeps relaxed atoms that
# crossed a cell boundary next to their original position.
graphene_before = sa.flake_generator(layers_before[0], 2, 2, 1)
graphene_after = sa.flake_generator(layers_after[0], 2, 2, 1, reference=layers_before[0])
cof_before = sa.flake_generator(layers_before[1], 2, 2, 1)
cof_after = sa.flake_generator(layers_after[1], 2, 2, 1, reference=layers_before[1])

# Prepare the graphene data (needed by out_plane and in_plane).
# Heights are measured from the mean height of the original graphene layer.
sa.prepare_G(graphene_before, graphene_after)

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
