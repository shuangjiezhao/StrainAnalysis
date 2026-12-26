"""Corrugation of graphene over the pores of a COF: pores, flat regions, surface fit and plots.

    from corrugation_analysis import CorrugationAnalyzer

    analyzer = CorrugationAnalyzer(input_path='./input/', output_path='./output/')
    analyzer.process_all_files()
    analyzer.create_all_plots()

Each file holds one relaxed structure: graphene/COF or graphene/COF/graphene, with a cell that
repeats along x and y. Files named after the pore size, such as 25.in, are sorted by it.

Heights are in Å from the mean height of the graphene sheet, and positive from the graphene to
the COF, as in the maps of StrainAnalysis. A pore is where the graphene bends toward the COF.
"""
import glob
import os
import warnings
from dataclasses import dataclass, fields
from typing import Optional, Sequence, Tuple

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
from ase import io
from ase.geometry import find_mic, minkowski_reduce
from ase.neighborlist import neighbor_list
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Circle
from mpl_toolkits.axes_grid1 import make_axes_locatable
from scipy.optimize import curve_fit

from optimized_strain_analysis import DIVERGING, StrainAnalysis

PORE_FRACTION = 0.3   # a pore holds the atoms in the outer 30 % of the height range
PORE_LINK = 2.6       # Å; joins atoms of one pore, a little more than the second neighbors in graphene
FLAT_SHEET = 0.01     # Å; a sheet with a smaller height range has no pores
FLAT_SHARE = 0.8      # share of the atoms of a ring that must be at the height of the pore bottom
RING_ATOMS = 6        # graphene has empty rings, so rings are widened until they hold this many atoms
LEVEL_SPREAD = 1.0    # Å; atoms at more similar distances from the center cannot show that a bottom is level
CENTER_SHIFT = 1.5    # Å; how far the fit may move a pore center along x and y
POOR_FIT = 0.9        # R²; below it the fit does not describe the sheet, and a warning is given


@dataclass
class FontConfig:
    """Font sizes of all plots."""
    label_fontsize: float = 12
    tick_fontsize: float = 10
    title_fontsize: float = 14
    colorbar_label_fontsize: float = 12
    colorbar_tick_fontsize: float = 10
    legend_fontsize: float = 10


@dataclass
class PlotConfig:
    """Appearance of the plots. Limits and tick intervals are in Å, None chooses them."""
    # which way is positive in the plots: 'cof' (from the graphene to the COF) or 'z' (as in the file)
    positive: str = 'cof'
    # contour plot
    supercell_size: Tuple[int, int] = (3, 3)     # size of the area shown, in cells
    contour_interval: float = 0.05               # distance between the lines
    relative_contours: bool = True               # contour_interval is a share of the height range, not in Å
    contour_ranges: Optional[Sequence] = None    # boundaries, or a number, for one color per height range
    contour_xlim: Optional[Tuple[float, float]] = None
    contour_ylim: Optional[Tuple[float, float]] = None
    contour_x_tick_interval: Optional[float] = None
    contour_y_tick_interval: Optional[float] = None
    contour_colorbar_min: Optional[float] = None
    contour_colorbar_max: Optional[float] = None
    contour_colorbar_interval: Optional[float] = None
    # 3D plot
    crop_factor_x: float = 0.4                   # margin around two pores, as a share of their distance
    crop_factor_y: Optional[float] = None        # 0.7 * crop_factor_x if None
    show_atoms_3d: bool = False
    plot3d_xlim: Optional[Tuple[float, float]] = None
    plot3d_ylim: Optional[Tuple[float, float]] = None
    z_axis_min: Optional[float] = None
    z_axis_max: Optional[float] = None
    plot3d_x_tick_interval: Optional[float] = None
    plot3d_y_tick_interval: Optional[float] = None
    plot3d_z_tick_interval: Optional[float] = None
    colorbar_min_3d: Optional[float] = None
    colorbar_max_3d: Optional[float] = None
    colorbar_interval_3d: Optional[float] = None
    colorbar_distance_3d: float = 0.15
    spacing_3d_multiplier: float = 1.0
    # cross-section
    cross_width: float = 2.0                     # atoms up to this far from the line are shown
    cross_xlim: Optional[Tuple[float, float]] = None
    cross_ylim: Optional[Tuple[float, float]] = None
    cross_x_tick_interval: Optional[float] = None
    cross_y_tick_interval: Optional[float] = None
    # all plots
    dpi: int = 300
    auto_adjust_figure_size: bool = True         # larger figures for larger fonts
    spacing_multiplier: float = 1.0


@dataclass
class AnalysisConfig:
    """Settings of the calculation. Changes need a new process_all_files()."""
    layer: str = 'upper'                         # which graphene of graphene/COF/graphene: 'upper' or 'lower'
    surface_fit_type: str = 'truncated_cone'     # or 'plane' for no fit of the pores
    symmetric_pores: bool = True                 # the same shape for all pores of the cell
    first_radius: float = 2.0                    # Å; a flat region is at least this large
    last_radius: Optional[float] = None          # Å; None goes half way to the next pore
    radius_step: float = 0.5                     # Å
    flatness_threshold: float = 0.02             # Å; largest difference from the height of the pore bottom


# names used by earlier versions of this module
RENAMED = {'z_min_3d': 'colorbar_min_3d', 'z_max_3d': 'colorbar_max_3d'}


def pore_profile(r, sigma, plateau_level, plateau_radius):
    """Truncated cone: 1 at the center of a pore, 0 far away, with a flat bottom if plateau_level is 1."""
    gaussian = np.exp(-r**2 / (2 * sigma**2))
    plateau = np.exp(-np.maximum(r - plateau_radius, 0)**2 / (2 * sigma**2))
    return (1 - plateau_level) * gaussian + plateau_level * plateau


class PeriodicSheet:
    """Repeats positions in the plane along the two cell vectors."""

    def __init__(self, cell):
        cell = np.array(cell, dtype=float)[:2, :2]
        if abs(np.linalg.det(cell)) < 1e-6:
            raise ValueError('the structure has no cell that repeats along x and y. '
                             'Set it first, for example atoms.set_cell(...) and atoms.pbc = True')
        full = np.eye(3)
        full[:2, :2] = cell
        # the shortest cell vectors, so that few images are enough also for slanted cells
        self.full = np.array(minkowski_reduce(full, pbc=[True, True, False])[0])
        self.cell = self.full[:2, :2]
        self.area = abs(np.linalg.det(self.cell))

    def shortest(self, vectors):
        """The shortest periodic image of each vector."""
        vectors = np.asarray(vectors, dtype=float).reshape(-1, 2)
        padded = np.column_stack([vectors, np.zeros(len(vectors))])
        return find_mic(padded, self.full, pbc=[True, True, False])[0][:, :2]

    def shifts(self, reach):
        """All cell shifts that can bring a point to within reach of another one near it."""
        height = self.area / np.linalg.norm(self.cell, axis=1)[::-1]
        count = np.ceil(reach / height).astype(int) + 1
        grid = np.meshgrid(*(np.arange(-c, c + 1) for c in count), indexing='ij')
        return np.stack(grid, axis=-1).reshape(-1, 2) @ self.cell

    def neighbors(self, centers, index):
        """Vectors from one center to all others and their images, nearest first."""
        vectors = self.shortest(centers - centers[index])[:, None] + self.shifts(0)
        vectors = vectors.reshape(-1, 2)
        length = np.linalg.norm(vectors, axis=1)
        vectors, length = vectors[length > 1e-6], length[length > 1e-6]
        # of equally near ones, take the one along +x first
        return vectors[np.lexsort((-vectors[:, 0], np.abs(vectors[:, 1]).round(3), length.round(3)))]


class CorrugationAnalyzer:
    """Finds the pores of graphene on a COF, their flat regions and shape, and plots them.

    input_path and output_path are folders, file_pattern selects the files in input_path.
    Call process_all_files() and then one of the create_ methods. results holds one dict per
    structure, under its pore size if the file is named after it, otherwise under the file name.
    analyze(atoms) does the calculation for a single ase.Atoms object.
    """

    def __init__(self, input_path='./input/', output_path='./output/', file_pattern='*.in',
                 strain_analysis_module=None):
        self.input_path = os.path.abspath(input_path)
        self.output_path = os.path.abspath(output_path)
        self.file_pattern = file_pattern
        self.sa = StrainAnalysis() if strain_analysis_module is None else strain_analysis_module
        self.results = {}
        self.failed = {}
        self.font_config = FontConfig()
        self.plot_config = PlotConfig()
        self.analysis_config = AnalysisConfig()

    # ---------------------------------------------------------------- settings

    @staticmethod
    def _configure(config, settings):
        known = {field.name for field in fields(config)}
        for name, value in settings.items():
            name = RENAMED.get(name, name)
            if name in known:
                setattr(config, name, value)
            elif name == 'edge_exclusion':
                print('edge_exclusion is not needed any more: the sheet is treated as periodic and has no edges.')
            else:
                warnings.warn(f'unknown setting {name!r} is ignored', stacklevel=3)

    def configure_fonts(self, **settings):
        """Set font sizes, see FontConfig for the names."""
        self._configure(self.font_config, settings)

    def configure_plots(self, **settings):
        """Set the appearance of the plots, see PlotConfig for the names."""
        self._configure(self.plot_config, settings)

    def configure_analysis(self, **settings):
        """Set the calculation, see AnalysisConfig for the names."""
        self._configure(self.analysis_config, settings)

    def _configure_given(self, **settings):
        self._configure(self.plot_config, {name: value for name, value in settings.items() if value is not None})

    def configure_contour_plots(self, xlim=None, ylim=None, x_tick=None, y_tick=None,
                                colorbar_min=None, colorbar_max=None, colorbar_interval=None, ranges=None):
        """Set limits and tick intervals of the contour plots. None keeps a setting."""
        self._configure_given(contour_xlim=xlim, contour_ylim=ylim, contour_x_tick_interval=x_tick,
                              contour_y_tick_interval=y_tick, contour_colorbar_min=colorbar_min,
                              contour_colorbar_max=colorbar_max, contour_colorbar_interval=colorbar_interval,
                              contour_ranges=ranges)

    def configure_3d_plots(self, xlim=None, ylim=None, z_axis_min=None, z_axis_max=None,
                           x_tick=None, y_tick=None, z_tick=None,
                           colorbar_min=None, colorbar_max=None, colorbar_interval=None):
        """Set limits and tick intervals of the 3D plots. None keeps a setting."""
        self._configure_given(plot3d_xlim=xlim, plot3d_ylim=ylim, z_axis_min=z_axis_min, z_axis_max=z_axis_max,
                              plot3d_x_tick_interval=x_tick, plot3d_y_tick_interval=y_tick,
                              plot3d_z_tick_interval=z_tick, colorbar_min_3d=colorbar_min,
                              colorbar_max_3d=colorbar_max, colorbar_interval_3d=colorbar_interval)

    def configure_cross_plots(self, xlim=None, ylim=None, x_tick=None, y_tick=None):
        """Set limits and tick intervals of the cross-sections. None keeps a setting."""
        self._configure_given(cross_xlim=xlim, cross_ylim=ylim, cross_x_tick_interval=x_tick,
                              cross_y_tick_interval=y_tick)

    def fix_3d_spacing(self):
        """More space between the labels of the 3D plots."""
        self.configure_plots(spacing_3d_multiplier=1.5, colorbar_distance_3d=0.2)

    def print_current_config(self):
        """Print all settings."""
        print(f'Input: {self.input_path}\nOutput: {self.output_path}')
        for config in (self.analysis_config, self.plot_config, self.font_config):
            print(f'\n{type(config).__name__}')
            for field in fields(config):
                print(f'  {field.name} = {getattr(config, field.name)!r}')

    # ------------------------------------------------------------- calculation

    def select_graphene(self, atoms):
        """Return the graphene to analyse, and 1 or -1 for a COF above or below it."""
        if self.analysis_config.layer not in ('upper', 'lower'):
            raise ValueError(f"layer must be 'upper' or 'lower', got {self.analysis_config.layer!r}")
        PeriodicSheet(atoms.cell)   # without a cell, say so before anything else fails
        atoms = atoms.copy()
        atoms.pbc = True
        layers = self.sa.layer_sep(self.sa._join_stack(atoms), True)
        layers.sort(key=lambda layer: layer.positions[:, 2].mean())
        sheets = [n for n, layer in enumerate(layers) if self._is_graphene(layer)]
        if not sheets or len(layers) < 2:
            found = ', '.join(layer.get_chemical_formula() for layer in layers)
            raise ValueError(f'needs a graphene sheet and at least one other layer. Layers from bottom to top: {found}')
        chosen = sheets[-1 if self.analysis_config.layer == 'upper' else 0]
        # the COF is the nearest other layer with carbon; without a COF, use the other graphene
        others = [n for n in range(len(layers)) if n not in sheets and 'C' in layers[n].symbols]
        others = others or [n for n in sheets if n != chosen]
        if not others:
            raise ValueError('found no COF and no second graphene, so it is not known to which side the pores are')
        height = [layer.positions[:, 2].mean() for layer in layers]
        cof = min(others, key=lambda n: abs(height[n] - height[chosen]))
        return layers[chosen], 1 if height[cof] > height[chosen] else -1

    @staticmethod
    def _is_graphene(layer):
        if set(layer.symbols) != {'C'}:
            return False
        return np.mean(np.bincount(neighbor_list('i', layer, 1.8), minlength=len(layer)) == 3) > 0.9

    def find_pores(self, layer, heights):
        """Find each pore of the cell once: a list of dicts, the pore with the most atoms first.

        A pore is a connected group of atoms in the outer 30 % of the height range. Groups are
        followed across the cell boundary, so it does not matter where the cell is cut. A pore
        less than 70 % as deep as the deepest one is therefore not found.
        """
        if np.ptp(heights) < FLAT_SHEET:
            return []
        threshold = heights.max() - PORE_FRACTION * np.ptp(heights)
        inside = heights > threshold
        flat = layer.copy()
        flat.pbc = [True, True, False]
        links = [[] for _ in range(len(layer))]
        for i, j, shift in zip(*neighbor_list('ijS', flat, PORE_LINK)):
            if inside[i] and inside[j]:
                links[i].append((j, tuple(shift[:2])))

        cell = np.array(layer.cell)[:2, :2]
        pores, open_groups, place = [], 0, {}
        for start in np.flatnonzero(inside):
            if start in place:
                continue
            place[start] = np.zeros(2, dtype=int)
            group, to_visit, closed = [start], [start], True
            while to_visit:
                i = to_visit.pop()
                for j, shift in links[i]:
                    if j not in place:
                        place[j] = place[i] + shift
                        group.append(j)
                        to_visit.append(j)
                    elif np.any(place[j] != place[i] + shift):
                        closed = False   # the group is connected to its own periodic image
            if not closed:
                open_groups += 1
                continue
            points = layer.positions[group][:, :2] + np.array([place[i] for i in group]) @ cell
            # atoms at the rim count little, so that the center does not depend on which of them are included
            weights = heights[group] - threshold
            pores.append({'center': weights @ points / weights.sum(), 'n_atoms': len(group)})
        if open_groups:
            warnings.warn(f'{open_groups} region(s) near the COF run through the whole sheet and are not counted as pores',
                          stacklevel=3)
        pores.sort(key=lambda pore: -pore['n_atoms'])
        # one or two atoms are an uneven spot, not a pore
        return [pore for pore in pores if pore['n_atoms'] >= 3] or pores[:1]

    def find_flat_region(self, distances, heights, limit, threshold=None):
        """Flat region around one pore center.

        distances are the in-plane distances of the atoms to the center. The bottom of the pore is
        the mean height within first_radius. From there, rings of radius_step are added while at
        least 80 % of their atoms are within threshold of the bottom. limit is the largest radius.

        A center in the middle of a hexagon has six atoms within first_radius, all 1.42 Å away. They
        have the same height in a round bowl too, so the next ring must be level as well.
        """
        config = self.analysis_config
        threshold = config.flatness_threshold if threshold is None else threshold
        if config.first_radius <= 0 or config.radius_step <= 0:
            raise ValueError('first_radius and radius_step must be larger than 0')
        order = np.argsort(distances)
        distances, heights = distances[order], heights[order]
        end = max(np.searchsorted(distances, limit, side='right'), RING_ATOMS)
        start = max(np.searchsorted(distances, config.first_radius, side='right'), RING_ATOMS)
        bottom = heights[:start].mean()
        level = np.abs(heights - bottom) <= threshold
        region = {'bottom': bottom, 'radius': 0.0, 'n_atoms': 0, 'is_flat': False, 'reached_limit': False}
        if level[:start].mean() < FLAT_SHARE:
            return region
        first, outer = start, config.first_radius
        while start < end:
            outer += config.radius_step
            stop = min(np.searchsorted(distances, outer, side='right'), end)
            if stop - start < RING_ATOMS and stop < end:
                continue
            if level[start:stop].mean() < FLAT_SHARE:
                break
            start = stop
        if start == first and distances[first - 1] - distances[0] < LEVEL_SPREAD:
            return region
        region['is_flat'] = True
        region['reached_limit'] = bool(start >= end)
        region['radius'] = float(distances[:start][level[:start]].max())
        region['n_atoms'] = int(level[:start].sum())
        return region

    def fit_surface(self, sheet, points, heights, centers, spacing):
        """Fit a truncated cone to all pores and their periodic images.

        Returns the surface as a function of points, its parameters, R², and the pore centers,
        which the fit improves. The parameters are the height between the pores, and for each pore
        (once if symmetric_pores) depth, width sigma, plateau_level and plateau_radius.
        """
        fit_type = self.analysis_config.surface_fit_type
        if fit_type not in ('truncated_cone', 'plane'):
            raise ValueError(f"surface_fit_type must be 'truncated_cone' or 'plane', got {fit_type!r}")
        if fit_type == 'plane' or not len(centers):
            # a periodic sheet cannot be tilted, so its best plane is level
            level = heights.mean()
            return (lambda where: np.full(len(where), level)), np.array([level]), 0.0, centers

        count = len(centers)
        symmetric = self.analysis_config.symmetric_pores
        copies = 1 if symmetric else count
        images = sheet.shifts(2.5 * spacing)   # farther pores add less than 1e-7 of their depth

        def offsets(where, around):
            return [sheet.shortest(where - center)[:, None] + images for center in around]

        def cones(distances, parameters):
            total = np.full(len(distances[0]), parameters[0])
            for n, r in enumerate(distances):
                depth, *shape = parameters[1:5] if symmetric else parameters[1 + 4 * n:5 + 4 * n]
                total = total + depth * pore_profile(r, *shape).sum(axis=1)
            return total

        def fixed_centers(_, *parameters):
            return cones(known, parameters)

        def free_centers(_, *parameters):
            moves = np.reshape(parameters[-2 * count:], (count, 2))
            return cones([np.linalg.norm(vectors - move, axis=2) for vectors, move in zip(from_center, moves)],
                         parameters[:-2 * count])

        from_center = offsets(points, centers)
        known = [np.linalg.norm(vectors, axis=2) for vectors in from_center]
        span = np.ptp(heights)
        low = [heights.min() - 2 * span] + [0, 0.5, 0, 0] * copies
        high = [heights.max()] + [5 * span, spacing / 3, 1, 0.6 * spacing] * copies
        best = None
        # the result can depend on the start, so try a few pore shapes
        for sigma, level, radius in ((0.1, 0.9, 0.35), (0.1, 0.5, 0.2), (0.2, 0.5, 0.1), (0.25, 0.1, 0.05)):
            start = [heights.min()] + [0.8 * span, max(sigma * spacing, 0.6), level, radius * spacing] * copies
            try:
                found, _ = curve_fit(fixed_centers, None, heights, p0=start, bounds=(low, high), max_nfev=400)
            except RuntimeError:
                continue
            error = np.sum((heights - fixed_centers(None, *found))**2)
            if best is None or error < best[0]:
                best = error, found
        if best is None:
            raise RuntimeError('the surface fit did not converge')
        found = best[1]
        # small pores hold few atoms, so their center is only known well from the whole shape
        bounds = low + [-CENTER_SHIFT] * 2 * count, high + [CENTER_SHIFT] * 2 * count
        try:
            moved, _ = curve_fit(free_centers, None, heights, p0=[*found, *[0] * 2 * count], bounds=bounds, max_nfev=400)
            found, centers = moved[:-2 * count], centers + moved[-2 * count:].reshape(count, 2)
        except RuntimeError:
            warnings.warn('the fit could not improve the pore centers; they are the centers of the atom groups', stacklevel=3)

        def surface(where):
            return cones([np.linalg.norm(vectors, axis=2) for vectors in offsets(where, centers)], found)
        r2 = 1 - np.sum((heights - surface(points))**2) / np.sum((heights - heights.mean())**2)
        return surface, found, r2, centers

    def analyze(self, atoms):
        """Analyse one relaxed structure (ase.Atoms) and return a dict with

        positions, heights   the atoms of the graphene, and their heights toward the COF
        cof_side             1 if the COF is above the graphene in the file, -1 if below
        pore_centers         x and y of each pore of the cell
        pore_spacing         distance from each pore to the next one, periodic images included
        flat_regions         one dict per pore: radius, n_atoms, bottom, is_flat, reached_limit
        has_flat_regions     True if any pore has a flat region
        height_range, roughness   largest height difference, and standard deviation of the heights
        surface, surface_params, r2_surface, rms_2d   the fit, see fit_surface; rms_2d is its error
        """
        layer, side = self.select_graphene(atoms)
        sheet = PeriodicSheet(layer.cell)
        points = layer.positions[:, :2]
        heights = side * (layer.positions[:, 2] - layer.positions[:, 2].mean())
        pores = self.find_pores(layer, heights)
        centers = np.array([pore['center'] for pore in pores]).reshape(-1, 2)
        surface, parameters, r2, centers = self.fit_surface(sheet, points, heights, centers,
                                                            self._spacing(sheet, centers).min(initial=np.inf))
        if len(centers) and self.analysis_config.surface_fit_type == 'truncated_cone' and r2 < POOR_FIT:
            warnings.warn(f'the fitted surface describes the heights poorly (R² = {r2:.2f}), so the depth and shape of the '
                          'pores from the fit are not reliable. This happens if the sheet has bumps other than the pores, '
                          'pores of different shape (set symmetric_pores=False), or pores less than '
                          f'{100 * (1 - PORE_FRACTION):.0f} % as deep as the deepest one, which are not found',
                          stacklevel=2)
        result = {'positions': layer.positions, 'heights': heights, 'cof_side': side, 'sheet': sheet,
                  'n_atoms': len(layer), 'height_range': np.ptp(heights), 'roughness': heights.std(),
                  'pore_centers': centers, 'pore_spacing': self._spacing(sheet, centers)}
        flat_regions = [self._flat_region(result, n) for n in range(len(centers))]
        result.update(flat_regions=flat_regions, has_flat_regions=any(region['is_flat'] for region in flat_regions),
                      surface=surface, surface_params=parameters, r2_surface=r2,
                      rms_2d=np.sqrt(np.mean((heights - surface(points))**2)))
        return result

    @staticmethod
    def _spacing(sheet, centers):
        return np.array([np.linalg.norm(sheet.neighbors(centers, n)[0]) for n in range(len(centers))])

    def _flat_region(self, result, pore, threshold=None):
        """Flat region of one pore, up to last_radius or half way to the next pore."""
        limit = result['pore_spacing'][pore] / 2
        if self.analysis_config.last_radius is not None:
            limit = min(limit, self.analysis_config.last_radius)
        offsets = result['sheet'].shortest(result['positions'][:, :2] - result['pore_centers'][pore])
        return self.find_flat_region(np.linalg.norm(offsets, axis=1), result['heights'], limit, threshold)

    def scan_thresholds(self, structure, thresholds=(0.01, 0.02, 0.05, 0.1, 0.2)):
        """Size of the flat region of the first pore for several flatness thresholds.

        structure is a key of results, or the dict returned by analyze. Every smooth pore is level
        close to its center, so one threshold alone does not prove a flat bottom. In a flat bottom
        the radius hardly changes with the threshold. In a round bowl it keeps growing: four times
        the threshold doubles it. Returns a list of dicts and prints a table.
        """
        result = structure if isinstance(structure, dict) else self._result(structure)
        if not len(result['pore_centers']):
            raise ValueError('this structure has no pores')
        scan = [{'threshold': threshold, **self._flat_region(result, 0, threshold)} for threshold in thresholds]
        print(f"{'Threshold (Å)':>14} {'Flat atoms':>11} {'Radius (Å)':>11}")
        for row in scan:
            print(f"{row['threshold']:>14.3f} {row['n_atoms']:>11d} {row['radius']:>11.2f}"
                  f"{'  (stopped at the largest radius)' if row['reached_limit'] else ''}")
        return scan

    # ------------------------------------------------------------------- files

    @staticmethod
    def get_pore_size_from_filename(filename):
        """The pore size for a name such as 25.in, otherwise the name without its ending."""
        name = os.path.splitext(os.path.basename(filename))[0]
        try:
            return float(name)
        except ValueError:
            return name

    def process_single_file(self, filename):
        """Read and analyse one file."""
        result = self.analyze(io.read(filename))
        result['pore_size'] = self.get_pore_size_from_filename(filename)
        return result

    def process_all_files(self):
        """Analyse all files, print a table and return results. Files with errors are listed in failed."""
        self.results, self.failed = {}, {}
        files = glob.glob(os.path.join(self.input_path, self.file_pattern))
        if not files:
            print(f"No files match '{self.file_pattern}' in {self.input_path}")
            return self.results
        files.sort(key=lambda name: self._order(self.get_pore_size_from_filename(name)))
        print(f"{'File':20} {'Pores':>5} {'Range (Å)':>10} {'Fit R²':>7} {'Fit error (Å)':>14} "
              f"{'Flat radius (Å)':>16} {'Flat atoms':>11}")
        for filename in files:
            name = os.path.basename(filename)
            try:
                result = self.process_single_file(filename)
            except Exception as error:   # one unreadable file must not stop the others
                self.failed[name] = str(error)
                print(f'{name:20} ERROR: {error}')
                continue
            if result['pore_size'] in self.results:
                warnings.warn(f"two files have the pore size {result['pore_size']}; {name} is stored under its file name")
                result['pore_size'] = name
            self.results[result['pore_size']] = result
            flat = result['flat_regions'][0] if result['flat_regions'] else {'radius': 0, 'n_atoms': 0, 'reached_limit': False}
            print(f"{name:20} {len(result['pore_centers']):>5} {result['height_range']:>10.3f} "
                  f"{result['r2_surface']:>7.3f} {result['rms_2d']:>14.3f} "
                  f"{('≥ ' if flat['reached_limit'] else '') + format(flat['radius'], '.2f'):>16} {flat['n_atoms']:>11}")
        print(f'{len(self.results)} of {len(files)} files analysed. '
              'Flat radius and atoms are for the pore with the most atoms, one side of the sheet.')
        return self.results

    @staticmethod
    def _order(key):
        return (0, key, '') if isinstance(key, float) else (1, 0, key)

    def get_summary_statistics(self):
        """Numbers over all structures in results."""
        if not self.results:
            return {}
        results = list(self.results.values())
        with_flat = sum(result['has_flat_regions'] for result in results)
        return {'total_structures': len(results), 'with_flat_regions': with_flat,
                'without_flat_regions': len(results) - with_flat,
                'average_r2': np.mean([result['r2_surface'] for result in results]),
                'average_rms': np.mean([result['rms_2d'] for result in results]),
                'pore_sizes': sorted(self.results, key=self._order)}

    # ------------------------------------------------------------------- plots

    def _result(self, pore_size):
        if pore_size not in self.results:
            raise KeyError(f'no result for {pore_size!r}. Available: {sorted(self.results, key=self._order)}')
        return self.results[pore_size]

    def _sign(self, result):
        """Factor from heights toward the COF to the heights in the plots."""
        if self.plot_config.positive not in ('cof', 'z'):
            raise ValueError(f"positive must be 'cof' or 'z', got {self.plot_config.positive!r}")
        return 1 if self.plot_config.positive == 'cof' else result['cof_side']

    def _height_label(self):
        return 'Height (Å), + = to COF' if self.plot_config.positive == 'cof' else 'Height (Å), + = larger z'

    @staticmethod
    def _neighbor(result):
        """Vector from the first pore to the nearest one, the pair shown in the 3D plot and the cross-section."""
        return result['sheet'].neighbors(result['pore_centers'], 0)[0]

    @staticmethod
    def _origin(result):
        """The plots are centered on the first pore."""
        return result['pore_centers'][0] if len(result['pore_centers']) else result['positions'][:, :2].mean(axis=0)

    @classmethod
    def _fill(cls, result, points, xlim, ylim, direction=(1, 0)):
        """Repeat points of the cell to fill a rectangle.

        x runs along direction, and the origin is the first pore. Returns the coordinates in
        that frame, and the number of the point each one repeats.
        """
        points = np.asarray(points, dtype=float).reshape(-1, 2)
        direction = np.asarray(direction, dtype=float) / np.linalg.norm(direction)
        axes = np.column_stack([direction, [-direction[1], direction[0]]])
        reach = np.linalg.norm([np.abs(xlim).max(), np.abs(ylim).max()])
        images = result['sheet'].shortest(points - cls._origin(result))[:, None] + result['sheet'].shifts(reach)
        images = images @ axes
        shown = ((images[..., 0] >= min(xlim)) & (images[..., 0] <= max(xlim)) &
                 (images[..., 1] >= min(ylim)) & (images[..., 1] <= max(ylim)))
        return images[shown], np.nonzero(shown)[0]

    def _colors(self, values, low, high, ranges=None):
        """Colormap, norm and colorbar options. Zero is grey and a color has one meaning in all plots.

        Without limits, the scale fits the largest height of all structures in results. With
        limits, the colors are cut off there, but zero keeps its color.
        """
        largest = max([np.abs(result['heights']).max() for result in self.results.values()]
                      + [np.abs(values).max(), 1e-6])
        if ranges is not None:
            if low is not None or high is not None:
                raise ValueError('give either ranges or a minimum and maximum for the colorbar, not both')
            return self.sa._color_scale(values, None, 'ranges', ranges, largest if np.ndim(ranges) == 0 else None)
        low = -largest if low is None else low
        high = largest if high is None else high
        if not low < high:
            raise ValueError(f'the colorbar minimum {low} must be smaller than its maximum {high}')
        limit = max(abs(low), abs(high))
        diverging = LinearSegmentedColormap.from_list('height', DIVERGING, N=1024)
        cmap = LinearSegmentedColormap.from_list('cut', diverging(np.linspace(low, high, 512) / (2 * limit) + 0.5), N=512)
        return cmap, Normalize(low, high), {'extend': self.sa._extend(values, low, high)}

    def _check_limits(self, name, values, low, high):
        """Warn if fixed limits hide a good part of the heights, for example because of the sign."""
        bottom, top = np.min(values), np.max(values)
        hidden = max(0, (low if low is not None else bottom) - bottom) + max(0, top - (high if high is not None else top))
        if hidden > 0.2 * (top - bottom):
            show = lambda value: 'auto' if value is None else f'{value:g}'
            warnings.warn(f'the {name} runs from {show(low)} to {show(high)} Å, but the heights from {bottom:.2f} to '
                          f'{top:.2f} Å. If the limits come from an earlier version, where pores were negative, use '
                          "configure_plots(positive='z') or change their signs.", stacklevel=4)

    def _pads(self, spacing=1.0):
        """Space between axis, tick labels, axis labels and title, larger for large fonts."""
        fonts, spacing = self.font_config, spacing * self.plot_config.spacing_multiplier
        return (max(4, 0.5 * fonts.label_fontsize) * spacing, max(3, 0.3 * fonts.tick_fontsize) * spacing,
                max(10, 0.8 * fonts.title_fontsize) * spacing)

    def _figure(self, width, height, **options):
        scale = 1.0
        if self.plot_config.auto_adjust_figure_size:
            scale = max(1.0, (self.font_config.label_fontsize + self.font_config.tick_fontsize) / 24)
        return plt.subplots(figsize=(width * scale, height * scale), **options)

    @staticmethod
    def _ticks(axis, interval):
        if interval is not None:
            axis.set_major_locator(ticker.MultipleLocator(interval))

    def _colorbar(self, bar, interval, label_pad, tick_pad):
        bar.set_label(self._height_label(), fontsize=self.font_config.colorbar_label_fontsize, labelpad=label_pad)
        bar.ax.tick_params(labelsize=self.font_config.colorbar_tick_fontsize, pad=tick_pad)
        self._ticks(bar.ax.yaxis, interval)

    def _title(self, pore_size):
        return f'Pore size {pore_size:g} Å' if isinstance(pore_size, float) else str(pore_size)

    def _save(self, fig, pore_size, kind):
        os.makedirs(self.output_path, exist_ok=True)
        name = f'{pore_size:.1f}' if isinstance(pore_size, float) else pore_size
        flat = 'flat' if self.results[pore_size]['has_flat_regions'] else 'noflat'
        kind = kind.format(flat=flat)
        fig.savefig(os.path.join(self.output_path, f'pore_{name}_{kind}.png'), dpi=self.plot_config.dpi,
                    bbox_inches='tight', facecolor='white')
        plt.close(fig)

    def create_contour_plot(self, pore_size, save=True):
        """Atoms colored by height, with contour lines of the fit. Dashed circles are flat regions."""
        result, config, fonts = self._result(pore_size), self.plot_config, self.font_config
        sign, cell = self._sign(result), result['sheet'].cell
        width = config.supercell_size[0] * np.linalg.norm(cell[0]) / 2
        height = config.supercell_size[1] * result['sheet'].area / np.linalg.norm(cell[0]) / 2
        xlim = config.contour_xlim or (-width, width)
        ylim = config.contour_ylim or (-height, height)
        atoms, index = self._fill(result, result['positions'][:, :2], xlim, ylim)
        values = sign * result['heights'][index]
        self._check_limits('colorbar of the contour plot', values, config.contour_colorbar_min, config.contour_colorbar_max)
        cmap, norm, options = self._colors(values, config.contour_colorbar_min, config.contour_colorbar_max,
                                           config.contour_ranges)

        fig, ax = self._figure(8, 6)
        dots = ax.scatter(*atoms.T, c=values, cmap=cmap, norm=norm, linewidths=0, zorder=2)
        if len(result['pore_centers']) and self.analysis_config.surface_fit_type != 'plane':
            x, y = np.meshgrid(np.linspace(*xlim, 150), np.linspace(*ylim, 150))
            fit = sign * result['surface'](np.column_stack([x.ravel(), y.ravel()]) + self._origin(result)).reshape(x.shape)
            interval = config.contour_interval * (np.ptp(fit) if config.relative_contours else 1)
            if interval > 0 and np.ptp(fit) > 1e-6:
                levels = np.arange(np.floor(fit.min() / interval), np.ceil(fit.max() / interval) + 1) * interval
                ax.contour(x, y, fit, levels=levels, colors='0.35', linewidths=0.6, linestyles='solid', zorder=1)
            centers, which = self._fill(result, result['pore_centers'], xlim, ylim)
            ax.scatter(*centers.T, c='black', marker='x', s=40, zorder=3)
            for center, pore in zip(centers, which):
                if result['flat_regions'][pore]['is_flat']:
                    ax.add_patch(Circle(center, result['flat_regions'][pore]['radius'], fill=False,
                                        edgecolor='black', linestyle='--', linewidth=1.5, zorder=3))
        ax.set(xlim=xlim, ylim=ylim, aspect='equal')
        label_pad, tick_pad, _ = self._pads()
        ax.set_xlabel('X (Å)', fontsize=fonts.label_fontsize, labelpad=label_pad)
        ax.set_ylabel('Y (Å)', fontsize=fonts.label_fontsize, labelpad=label_pad)
        ax.tick_params(labelsize=fonts.tick_fontsize, pad=tick_pad)
        self._ticks(ax.xaxis, config.contour_x_tick_interval)
        self._ticks(ax.yaxis, config.contour_y_tick_interval)
        side = make_axes_locatable(ax).append_axes('right', size='5%', pad=0.1 + 0.01 * fonts.colorbar_label_fontsize)
        self._colorbar(fig.colorbar(dots, cax=side, **options), config.contour_colorbar_interval, label_pad, tick_pad)
        fig.tight_layout()
        # dots of 1.1 Å, so that neighboring atoms almost touch
        fig.canvas.draw()
        dots.set_sizes([(1.1 * ax.get_window_extent().width / fig.dpi * 72 / np.ptp(xlim))**2])
        if save:
            self._save(fig, pore_size, 'contour_{flat}')
        return fig

    def create_3d_plot(self, pore_size, save=True):
        """The fitted surface around two neighboring pores in 3D."""
        result, config, fonts = self._result(pore_size), self.plot_config, self.font_config
        sign = self._sign(result)
        if len(result['pore_centers']):
            pair = np.array([[0, 0], self._neighbor(result)])
        else:
            pair = np.array([[0, 0], result['sheet'].cell[0]])
        crop_y = 0.7 * config.crop_factor_x if config.crop_factor_y is None else config.crop_factor_y
        margin = np.linalg.norm(pair[1]) * np.array([config.crop_factor_x, crop_y])
        low, high = pair.min(axis=0) - margin, pair.max(axis=0) + margin
        xlim = config.plot3d_xlim or (low[0], high[0])
        ylim = config.plot3d_ylim or (low[1], high[1])
        x, y = np.meshgrid(np.linspace(*xlim, 80), np.linspace(*ylim, 80))
        z = sign * result['surface'](np.column_stack([x.ravel(), y.ravel()]) + self._origin(result)).reshape(x.shape)
        self._check_limits('z axis of the 3D plot', z, config.z_axis_min, config.z_axis_max)
        self._check_limits('colorbar of the 3D plot', z, config.colorbar_min_3d, config.colorbar_max_3d)
        cmap, norm, options = self._colors(z, config.colorbar_min_3d, config.colorbar_max_3d)

        fig, ax = self._figure(10, 8, subplot_kw={'projection': '3d'})
        surface = ax.plot_surface(x, y, z, cmap=cmap, norm=norm, alpha=0.8, rcount=80, ccount=80,
                                  linewidth=0.3, edgecolor='gray')
        if len(result['pore_centers']):
            centers, which = self._fill(result, result['pore_centers'], xlim, ylim)
            ax.scatter(*centers.T, sign * result['surface'](result['pore_centers'])[which],
                       c='black', marker='x', s=100, linewidths=2, label='Pore centers')
        if config.show_atoms_3d:
            atoms, index = self._fill(result, result['positions'][:, :2], xlim, ylim)
            ax.scatter(*atoms.T, sign * result['heights'][index], c='black', s=10, alpha=0.6, label='Atoms')
        # x and y have the same scale, whatever the limits are
        longest = max(np.ptp(xlim), np.ptp(ylim))
        ax.set(xlim=xlim, ylim=ylim, box_aspect=(np.ptp(xlim) / longest, np.ptp(ylim) / longest, 0.6))
        ax.set_zlim(*(now if fixed is None else fixed
                      for now, fixed in zip(ax.get_zlim(), (config.z_axis_min, config.z_axis_max))))
        label_pad, tick_pad, title_pad = self._pads(config.spacing_3d_multiplier)
        ax.set_xlabel('X (Å)', fontsize=fonts.label_fontsize, labelpad=2 * label_pad)
        ax.set_ylabel('Y (Å)', fontsize=fonts.label_fontsize, labelpad=2 * label_pad)
        ax.set_zlabel('Height (Å)', fontsize=fonts.label_fontsize, labelpad=1.5 * label_pad)
        ax.tick_params(labelsize=fonts.tick_fontsize, pad=tick_pad)
        ax.set_title(self._title(pore_size), fontsize=fonts.title_fontsize, pad=title_pad)
        for axis in (ax.xaxis, ax.yaxis):   # a short axis has room for fewer numbers
            axis.set_major_locator(ticker.MaxNLocator(max(2, round(6 * np.ptp(axis.get_view_interval()) / longest))))
        self._ticks(ax.xaxis, config.plot3d_x_tick_interval)
        self._ticks(ax.yaxis, config.plot3d_y_tick_interval)
        self._ticks(ax.zaxis, config.plot3d_z_tick_interval)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc='upper left', fontsize=fonts.legend_fontsize)
        bar = fig.colorbar(surface, ax=ax, shrink=0.5, aspect=15, pad=config.colorbar_distance_3d, **options)
        self._colorbar(bar, config.colorbar_interval_3d, label_pad, tick_pad)
        ax.view_init(elev=20, azim=-60)
        if save:
            self._save(fig, pore_size, '3D_surface_{flat}' + ('_with_atoms' if config.show_atoms_3d else ''))
        return fig

    def create_cross_section_plot(self, pore_size, save=True):
        """Heights along the line from one pore center to the next. Returns None without pores."""
        result, config, fonts = self._result(pore_size), self.plot_config, self.font_config
        if not len(result['pore_centers']):
            print(f'No pores in {pore_size}, so there is no cross-section')
            return None
        sign, neighbor = self._sign(result), self._neighbor(result)
        spacing, direction = np.linalg.norm(neighbor), neighbor / np.linalg.norm(neighbor)
        xlim = config.cross_xlim or (-0.5 * spacing, 1.5 * spacing)
        near = (-config.cross_width, config.cross_width)
        atoms, index = self._fill(result, result['positions'][:, :2], xlim, near, direction)
        x = np.linspace(*xlim, 500)
        fit = sign * result['surface'](x[:, None] * direction + self._origin(result))
        heights = sign * result['heights'][index]
        if config.cross_ylim is not None:
            self._check_limits('height axis of the cross-section', heights, *config.cross_ylim)

        fig, ax = self._figure(10, 6)
        ax.axhline(0, color='0.6', linewidth=1, linestyle=':')
        ax.scatter(atoms[:, 0], heights, color=DIVERGING[2], s=30, alpha=0.7, linewidths=0,
                   label=f'Atoms within ±{config.cross_width:g} Å of the line')
        if self.analysis_config.surface_fit_type != 'plane':
            ax.plot(x, fit, color='black', linewidth=1.5, label=f"Fit, R² = {result['r2_surface']:.3f}")
        # only pores with their center on the line
        centers, which = self._fill(result, result['pore_centers'], xlim, (-0.5, 0.5), direction)
        flat_label, center_label = 'Flat region', 'Pore center'
        for center, pore in zip(centers[:, 0], which):
            ax.axvline(center, color='0.4', linestyle='--', linewidth=1, label=center_label)
            center_label = None
            if result['flat_regions'][pore]['is_flat']:
                radius = result['flat_regions'][pore]['radius']
                ax.axvspan(center - radius, center + radius, color='0.88', zorder=0, linewidth=0, label=flat_label)
                flat_label = None
        ax.set_xlim(xlim)
        if config.cross_ylim is not None:
            ax.set_ylim(config.cross_ylim)
        label_pad, tick_pad, title_pad = self._pads()
        ax.set_xlabel('Distance from the pore center (Å)', fontsize=fonts.label_fontsize, labelpad=label_pad)
        ax.set_ylabel(self._height_label(), fontsize=fonts.label_fontsize, labelpad=label_pad)
        ax.tick_params(labelsize=fonts.tick_fontsize, pad=tick_pad)
        ax.set_title(self._title(pore_size), fontsize=fonts.title_fontsize, pad=title_pad)
        self._ticks(ax.xaxis, config.cross_x_tick_interval)
        self._ticks(ax.yaxis, config.cross_y_tick_interval)
        ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1), borderaxespad=0, fontsize=fonts.legend_fontsize)
        fig.tight_layout()
        if save:
            self._save(fig, pore_size, 'cross_section_{flat}')
        return fig

    def _create_all(self, create):
        if not self.results:
            print('No results to plot. Call process_all_files() first.')
            return
        for pore_size in sorted(self.results, key=self._order):
            create(pore_size, save=True)
        print(f'Plots saved to {self.output_path}')

    def create_contour_plots_only(self):
        """Save the contour plots of all structures."""
        self._create_all(self.create_contour_plot)

    def create_3d_plots_only(self):
        """Save the 3D plots of all structures."""
        self._create_all(self.create_3d_plot)

    def create_cross_section_plots_only(self):
        """Save the cross-sections of all structures."""
        self._create_all(self.create_cross_section_plot)

    def create_all_plots(self):
        """Save all three plots of all structures."""
        self.create_contour_plots_only()
        self.create_3d_plots_only()
        self.create_cross_section_plots_only()


def run_analysis(input_path='./input/', output_path='./output/', file_pattern='*.in', **settings):
    """Analyse all files, save all plots and return the CorrugationAnalyzer.

    settings can be any name from FontConfig, PlotConfig and AnalysisConfig.
    """
    analyzer = CorrugationAnalyzer(input_path, output_path, file_pattern)
    for config in (analyzer.font_config, analyzer.plot_config):
        known = {field.name for field in fields(config)}
        own = {name: settings.pop(name) for name in list(settings) if RENAMED.get(name, name) in known}
        analyzer._configure(config, own)
    analyzer.configure_analysis(**settings)
    if analyzer.process_all_files():
        analyzer.create_all_plots()
    return analyzer
