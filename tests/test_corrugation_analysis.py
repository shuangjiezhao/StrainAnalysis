"""Pores, flat regions and surface fit on surfaces whose shape is known."""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from ase import Atoms
from ase.build import graphene, make_supercell
from ase.io import write
from matplotlib.colors import to_rgb

from corrugation_analysis import CorrugationAnalyzer, run_analysis
from optimized_strain_analysis import DIVERGING


def cone(depth, flat, width):
    return lambda r: depth * np.where(r <= flat, 1, np.exp(-(r - flat)**2 / (2 * width**2)))


def sandwich(pores, size=(12, 12), square=False, moved=(0, 0), noise=0, reverse=False, layers=3):
    """Graphene/COF/graphene. pores is a list of ((a, b) in cell vectors, height as a function of r).

    Every pore has the given shape and is summed over its periodic images. Both sheets bend toward
    the COF, a porous carbon sheet in the middle. Returns the structure and the pore centers in Å.
    """
    bottom = graphene(vacuum=12)
    if square:
        bottom = make_supercell(bottom, [[1, 0, 0], [1, 2, 0], [0, 0, 1]])
    bottom = bottom * (*size, 1)
    bottom.pbc = True
    cell = np.array(bottom.cell)[:2, :2]
    bend, nearest = np.zeros(len(bottom)), np.full(len(bottom), np.inf)
    for center, shape in pores:
        for i in range(-3, 4):
            for j in range(-3, 4):
                r = np.linalg.norm(bottom.positions[:, :2] - (np.array(center) + [i, j]) @ cell, axis=1)
                bend += shape(r)
                nearest = np.minimum(nearest, r)
    frame, top = bottom.copy(), bottom.copy()
    frame.positions[:, 2] += 5
    del frame[nearest < 0.3 * np.linalg.norm(cell[0])]
    random = np.random.default_rng(1)
    bottom.positions[:, 2] += bend + noise * random.normal(size=len(bend))
    top.positions[:, 2] += 10 - bend - noise * random.normal(size=len(bend))
    stack = bottom + frame + top if layers == 3 else bottom + frame
    if reverse:
        stack.positions[:, 2] *= -1
    stack.positions[:, :2] += np.array(moved) @ cell
    stack.wrap(pbc=[True, True, False])
    return stack, np.array([np.add(center, moved) for center, _ in pores]) @ cell


def center_error(result, centers):
    """Distance from each found pore to the nearest expected one."""
    return max(np.linalg.norm(result['sheet'].shortest(centers - found), axis=1).min()
               for found in result['pore_centers'])


@pytest.mark.parametrize('moved', [(0, 0), (0.5, 0.5), (0.37, 0.81)])
def test_one_pore_wherever_the_cell_is_cut(moved):
    stack, centers = sandwich([((0.5, 0.5), cone(1.3, 6, 2.5))], moved=moved)
    result = CorrugationAnalyzer().analyze(stack)
    assert len(result['pore_centers']) == 1
    assert center_error(result, centers) < 0.01
    _, depth, width, level, radius = result['surface_params']
    assert [depth, width, level, radius] == pytest.approx([1.3, 2.5, 1, 6], abs=0.02)
    assert result['r2_surface'] > 0.999
    assert result['height_range'] == pytest.approx(1.3, abs=0.02)
    assert result['heights'].mean() == pytest.approx(0, abs=1e-9)


def test_all_pores_of_a_rectangular_cell_are_found():
    stack, centers = sandwich([((0.1, 0.2), cone(0.8, 4, 2)), ((0.6, 0.7), cone(0.8, 4, 2))], (14, 8), square=True)
    result = CorrugationAnalyzer().analyze(stack)
    assert len(result['pore_centers']) == 2
    assert center_error(result, centers) < 0.01
    assert result['r2_surface'] > 0.999


def test_pores_of_different_size():
    stack, _ = sandwich([((0.1, 0.2), cone(1.2, 6, 2)), ((0.6, 0.7), cone(0.9, 3, 2))], (14, 8), square=True)
    analyzer = CorrugationAnalyzer()
    with pytest.warns(UserWarning, match='symmetric_pores=False'):
        assert analyzer.analyze(stack)['r2_surface'] < 0.9
    analyzer.configure_analysis(symmetric_pores=False)
    result = analyzer.analyze(stack)
    assert result['r2_surface'] > 0.999
    assert result['surface_params'][[1, 4, 5, 8]] == pytest.approx([1.2, 6, 0.9, 3], abs=0.03)


def test_shape_that_is_not_a_cone():
    # three cosine waves, the exact height is known everywhere
    stack, _ = sandwich([((0, 0), lambda r: 0 * r)], size=(9, 9))
    cell = np.array(stack.cell)[:2, :2]
    waves = 2 * np.pi * np.linalg.inv(cell).T
    phase = [stack.positions[:, :2] @ wave for wave in (waves[0], waves[1], waves[0] - waves[1])]
    height = 0.2 * np.sum(np.cos(phase), axis=0)
    top = stack.positions[:, 2] > stack.positions[:, 2].max() - 1
    stack.positions[top, 2] -= height[top]
    result = CorrugationAnalyzer().analyze(stack)
    # cos(a) + cos(b) + cos(a - b) has its only maximum at the origin
    assert len(result['pore_centers']) == 1
    assert center_error(result, np.zeros((1, 2))) < 0.05
    assert result['height_range'] == pytest.approx(0.9, abs=0.02)
    assert result['r2_surface'] > 0.98


@pytest.mark.parametrize('flat', [4, 6, 9])
def test_radius_of_a_flat_bottom(flat):
    stack, _ = sandwich([((0.5, 0.5), cone(1.3, flat, 2.5))], (15, 15))
    analyzer = CorrugationAnalyzer()
    result = analyzer.analyze(stack)
    region = result['flat_regions'][0]
    assert region['is_flat'] and not region['reached_limit']
    assert region['radius'] == pytest.approx(flat, abs=0.8)   # atoms are 0.7 to 1.4 Å apart in r
    # up to here the shape is within the threshold of 0.02 Å; the last ring may be left out
    within = flat + 2.5 * np.sqrt(-2 * np.log(1 - 0.02 / 1.3))
    r = np.linalg.norm(result['sheet'].shortest(result['positions'][:, :2] - result['pore_centers'][0]), axis=1)
    assert 0.8 * np.sum(r <= within) <= region['n_atoms'] <= np.sum(r <= within)
    # a flat bottom keeps its radius when the threshold changes
    scan = analyzer.scan_thresholds(result, [0.005, 0.02, 0.08])
    assert np.ptp([row['radius'] for row in scan]) < 1.5


def test_a_round_bowl_is_not_flat():
    stack, _ = sandwich([((0.5, 0.5), cone(1.3, 0, 4))])
    analyzer = CorrugationAnalyzer()
    result = analyzer.analyze(stack)
    assert not result['has_flat_regions']
    radii = [row['radius'] for row in analyzer.scan_thresholds(result, [0.02, 0.1, 0.4])]
    assert radii[0] == 0 and radii[1] < radii[2]


@pytest.mark.parametrize('site', [(6, 6), (6 + 1 / 3, 6 + 2 / 3), (6 + 2 / 3, 6 + 1 / 3), (6.5, 6)])
@pytest.mark.parametrize('width', [2, 4])
def test_a_round_bowl_is_not_flat_wherever_its_center_is(site, width):
    """The six atoms around the middle of a hexagon have the same height in every round bowl."""
    stack, _ = sandwich([((site[0] / 12, site[1] / 12), cone(1, 0, width))])
    result = CorrugationAnalyzer().analyze(stack)
    assert not result['has_flat_regions']
    assert result['flat_regions'][0]['radius'] == 0


def test_a_flat_bottom_around_the_middle_of_a_hexagon_is_flat():
    for site in ((6, 6), (6 + 1 / 3, 6 + 2 / 3), (6 + 2 / 3, 6 + 1 / 3)):
        stack, _ = sandwich([((site[0] / 12, site[1] / 12), cone(1, 5, 2))])
        region = CorrugationAnalyzer().analyze(stack)['flat_regions'][0]
        assert region['is_flat'] and region['radius'] == pytest.approx(5, abs=1)


def test_noise_below_the_threshold_keeps_the_flat_region():
    stack, centers = sandwich([((0.5, 0.5), cone(1.3, 6, 2.5))], noise=0.005)
    result = CorrugationAnalyzer().analyze(stack)
    assert result['flat_regions'][0]['radius'] == pytest.approx(6, abs=0.8)
    assert center_error(result, centers) < 0.05


def test_last_radius_stops_the_search():
    stack, _ = sandwich([((0.5, 0.5), cone(1.3, 6, 2.5))])
    analyzer = CorrugationAnalyzer()
    analyzer.configure_analysis(last_radius=4)
    region = analyzer.analyze(stack)['flat_regions'][0]
    assert region['reached_limit'] and region['radius'] <= 4


def test_same_result_for_both_sheets_and_a_reversed_file():
    pores = [((0.4, 0.7), cone(1.3, 6, 2.5))]
    analyzer = CorrugationAnalyzer()
    results = []
    for layer in ('upper', 'lower'):
        for reverse in (False, True):
            analyzer.configure_analysis(layer=layer)
            results.append(analyzer.analyze(sandwich(pores, reverse=reverse)[0]))
    assert [result['cof_side'] for result in results] == [-1, -1, 1, 1]
    for result in results:
        assert result['surface_params'] == pytest.approx(results[0]['surface_params'], abs=0.01)
        assert result['heights'].max() > abs(result['heights'].min())   # the pore is up


@pytest.mark.parametrize('reverse', [False, True])
def test_two_layers_use_the_graphene_not_the_cof(reverse):
    stack, _ = sandwich([((0.5, 0.5), cone(1.3, 6, 2.5))], layers=2, reverse=reverse)
    result = CorrugationAnalyzer().analyze(stack)
    assert result['n_atoms'] == 288
    assert result['cof_side'] == (-1 if reverse else 1)
    assert result['surface_params'][1] == pytest.approx(1.3, abs=0.02)


def test_sheet_without_pores():
    stack, _ = sandwich([((0.5, 0.5), lambda r: 0 * r)], (6, 6))
    result = CorrugationAnalyzer().analyze(stack)
    assert len(result['pore_centers']) == 0 and not result['has_flat_regions']
    assert result['height_range'] == pytest.approx(0)


def test_a_trench_is_not_a_pore():
    analyzer = CorrugationAnalyzer()
    sheet = graphene(size=(10, 10, 1), vacuum=10)
    sheet.pbc = True
    height = np.cos(2 * np.pi * sheet.get_scaled_positions()[:, 0])
    with pytest.warns(UserWarning, match='run through the whole sheet'):
        assert analyzer.find_pores(sheet, height) == []


def test_errors_say_what_is_missing():
    sheet = graphene(size=(4, 4, 1), vacuum=10)
    sheet.pbc = True
    with pytest.raises(ValueError, match='at least one other layer'):
        CorrugationAnalyzer().analyze(sheet)
    with pytest.raises(ValueError, match='no cell'):
        CorrugationAnalyzer().analyze(Atoms('C2', [[0, 0, 0], [1.4, 0, 0]]))


@pytest.fixture(scope='module')
def folder(tmp_path_factory):
    path = tmp_path_factory.mktemp('structures')
    for name, depth in (('12', 0.5), ('25', 1.3)):
        write(path / f'{name}.xyz', sandwich([((0.5, 0.5), cone(depth, 3, 2))], (8, 8))[0], format='extxyz')
    (path / 'broken.xyz').write_text('not a structure')
    return path


@pytest.fixture
def analyzer(folder, tmp_path):
    analyzer = CorrugationAnalyzer(folder, tmp_path / 'plots', '*.xyz')
    analyzer.configure_plots(dpi=50)
    analyzer.process_all_files()
    yield analyzer
    plt.close('all')


def test_folder(analyzer):
    assert list(analyzer.results) == [12.0, 25.0]
    assert list(analyzer.failed) == ['broken.xyz']
    analyzer.create_all_plots()
    assert sorted(os.listdir(analyzer.output_path)) == [
        f'pore_{size}_{kind}_flat.png' for size in ('12.0', '25.0') for kind in ('3D_surface', 'contour', 'cross_section')]
    assert analyzer.get_summary_statistics()['pore_sizes'] == [12.0, 25.0]


def dots(fig):
    points = fig.axes[0].collections[0]
    return np.asarray(points.get_offsets()), points.to_rgba(points.get_array())[:, :3], np.asarray(points.get_array())


def test_colors_mean_the_same_height_in_every_structure(analyzer):
    norms = [analyzer.create_contour_plot(size, save=False).axes[0].collections[0].norm for size in (12.0, 25.0)]
    assert (norms[0].vmin, norms[0].vmax) == (norms[1].vmin, norms[1].vmax)
    assert norms[0].vmin == -norms[0].vmax


def test_pore_is_red_and_at_the_origin(analyzer):
    points, colors, heights = dots(analyzer.create_contour_plot(25.0, save=False))
    inside = np.linalg.norm(points, axis=1) < 2
    assert heights[inside].min() > 0.5
    assert np.all(colors[inside][:, 0] > colors[inside][:, 2] + 0.3)


def test_zero_stays_grey_with_uneven_limits(analyzer):
    cmap, norm, _ = analyzer._colors(np.array([0.0]), -0.2, 1.0)
    assert cmap(norm(0.0))[:3] == pytest.approx(to_rgb(DIVERGING[1]), abs=0.02)


def test_z_as_in_the_file_makes_pores_negative(analyzer):
    analyzer.configure_plots(positive='z')
    points, _, heights = dots(analyzer.create_contour_plot(25.0, save=False))
    assert heights[np.linalg.norm(points, axis=1) < 2].max() < -0.5


def test_limits_with_the_old_sign_give_a_warning(analyzer):
    analyzer.configure_cross_plots(ylim=(-1.5, 0.2))
    with pytest.warns(UserWarning, match="positive='z'"):
        analyzer.create_cross_section_plot(25.0, save=False)


def test_cross_section_goes_through_two_pores(analyzer):
    axes = analyzer.create_cross_section_plot(25.0, save=False).axes[0]
    fit = axes.lines[1]
    x, y = fit.get_data()
    spacing = analyzer.results[25.0]['pore_spacing'][0]
    assert spacing == pytest.approx(8 * 2.46)
    for center in (0, spacing):
        assert np.interp(center, x, y) == pytest.approx(y.max(), abs=1e-3)
    assert np.ptp(y) == pytest.approx(1.3, abs=0.02)


def test_height_ranges(analyzer):
    analyzer.configure_contour_plots(ranges=[-1, -0.2, 0.2, 1])
    _, colors, _ = dots(analyzer.create_contour_plot(25.0, save=False))
    assert len(np.unique(colors.round(4), axis=0)) == 3


def test_settings_of_the_earlier_scripts(folder, tmp_path):
    with pytest.warns(UserWarning, match="positive='z'"):
        analyzer = run_analysis(
            input_path=str(folder), output_path=str(tmp_path), file_pattern='*.xyz', first_radius=2.0, last_radius=5.0,
            radius_step=0.5, flatness_threshold=0.02, symmetric_pores=True, crop_factor_x=0.3, crop_factor_y=0.6,
            show_atoms_3d=False, z_axis_min=-2, z_axis_max=0.5, z_min_3d=-1.2, z_max_3d=0.2, label_fontsize=20,
            tick_fontsize=18, colorbar_label_fontsize=18, colorbar_tick_fontsize=18, colorbar_distance_3d=0.3,
            auto_adjust_figure_size=False, spacing_multiplier=2.0, supercell_size=(3, 3), dpi=40)
    assert analyzer.plot_config.colorbar_min_3d == -1.2
    assert analyzer.analysis_config.last_radius == 5.0


def test_unknown_setting_gives_a_warning():
    with pytest.warns(UserWarning, match='plot3d_zlim'):
        CorrugationAnalyzer().configure_plots(plot3d_zlim=(-2, 1))


def test_a_missed_shallow_pore_gives_a_warning():
    """A pore less than 70 % as deep as the deepest is not found, and the fit must not pass as good."""
    pores = [((0.25, 0.25), cone(1.6, 3, 1.5)), ((0.75, 0.75), cone(1.0, 3, 1.5))]
    stack, _ = sandwich(pores, size=(14, 14))
    with pytest.warns(UserWarning, match='describes the heights poorly'):
        result = CorrugationAnalyzer().analyze(stack)
    assert len(result['pore_centers']) == 1
    assert result['r2_surface'] < 0.9


def test_a_good_fit_gives_no_warning(recwarn):
    stack, _ = sandwich([((0.5, 0.5), cone(1.3, 6, 2.5))], noise=0.01)
    CorrugationAnalyzer().analyze(stack)
    assert not [warning for warning in recwarn if 'poorly' in str(warning.message)]
