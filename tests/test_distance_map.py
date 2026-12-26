"""Map of the distance between two layers, and the colors of the published figures."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from ase.build import graphene
from matplotlib.colors import to_rgba, to_rgba_array

from test_overlay import colored, fast_figures, prepared  # noqa: F401 (fast_figures is a fixture)

from optimized_strain_analysis import DISTANCE_COLORS, DISTANCE_RANGES, StrainAnalysis


def pore_distance(sheet):
    """In-plane distance of each atom to the middle of the cell."""
    offset = sheet.get_scaled_positions()[:, :2] - 0.5
    offset -= np.rint(offset)
    return np.linalg.norm(offset @ np.array(sheet.cell)[:2, :2], axis=1)


def sandwich(size=8, dip=1.7):
    """Graphene, a porous sheet and graphene. Both graphenes bend into the pore."""
    bottom = graphene(size=(size, size, 1), vacuum=12)
    bottom.pbc = True
    frame, top = bottom.copy(), bottom.copy()
    frame.positions[:, 2] += 3.4
    top.positions[:, 2] += 6.8
    del frame[pore_distance(frame) < 7]
    original = bottom + frame + top
    relaxed = original.copy()
    bend = dip * np.exp(-(pore_distance(bottom) / 4) ** 2)
    relaxed.positions[:len(bottom), 2] += bend
    relaxed.positions[-len(top):, 2] -= bend
    return original, relaxed, 6.8 - 2 * bend


def analysis(original, relaxed):
    """Returns the analysis of the bottom graphene, and the relaxed layers."""
    sa = StrainAnalysis()
    original, relaxed = sa.align_structures(original, relaxed, graphene=0, cof=2)
    before, after = sa.layer_sep(original, True), sa.layer_sep(relaxed, True)
    sa.prepare_G(sa.flake_generator(before[0], 2, 2, 1),
                 sa.flake_generator(after[0], 2, 2, 1, reference=before[0]))
    return sa, after


def test_distance_follows_the_sheets_into_the_pore():
    original, relaxed, expected = sandwich()
    sa, after = analysis(original, relaxed)
    distance = sa.interlayer_distance(after[1])
    np.testing.assert_allclose(np.sort(distance), np.sort(np.tile(expected, 4)))
    # make_supercell keeps the order of the atoms within each repeated cell
    np.testing.assert_allclose(distance, np.tile(expected, 4))


def test_distance_between_the_atoms_of_the_other_sheet():
    # a sheet shifted sideways and tilted: the height is interpolated between its atoms
    sa = prepared(ripple=0)
    other = graphene(a=2.46, size=(9, 9, 1), vacuum=10)
    other.set_pbc(False)
    other.positions[:, :2] += [-6.3, -4.1]
    other.positions[:, 2] += 3 + 0.05 * other.positions[:, 0]
    distance = sa.interlayer_distance(other)
    known = ~np.isnan(distance)
    assert known.sum() > 20
    np.testing.assert_allclose(distance[known], (3 + 0.05 * np.array(sa.str_opt_x))[known])


@pytest.mark.parametrize("change", ["wrapped", "reversed"])
def test_distance_does_not_depend_on_how_the_file_was_saved(change):
    original, relaxed, _ = sandwich()
    expected, after = analysis(original, relaxed)
    expected = expected.interlayer_distance(after[1])
    if change == "wrapped":
        relaxed.positions += [3.1, -1.2, 0]
        relaxed.wrap()
        relaxed.positions -= [3.1, -1.2, 0]
    else:
        relaxed.positions[:, 2] *= -1
    sa, after = analysis(original, relaxed)
    np.testing.assert_allclose(sa.interlayer_distance(after[1]), expected, atol=1e-6)


def test_atoms_over_a_pore_have_no_distance_to_the_porous_sheet():
    original, relaxed, _ = sandwich()
    sa, after = analysis(original, relaxed)
    distance = sa.interlayer_distance(after[2])
    # atoms of the flake in the order of the cell, repeated four times
    r = np.tile(pore_distance(original[:len(after[0])]), 4)
    assert np.isnan(distance[r < 5]).all()
    assert not np.isnan(distance[r > 8.5]).any()
    _, ax = sa.distance_map(after[2])
    ax.figure.canvas.draw()
    np.testing.assert_allclose(ax.collections[1].get_facecolors()[r < 5], [to_rgba("0.6")] * (r < 5).sum())


def test_default_map_has_the_published_ranges_and_colors():
    original, relaxed, _ = sandwich()
    sa, after = analysis(original, relaxed)
    fig, ax = sa.distance_map(after[1], show_axes=True)
    for collection in ax.collections:
        np.testing.assert_allclose(collection.to_rgba([3.2, 3.7, 5, 6.2, 6.8], alpha=1), to_rgba_array(DISTANCE_COLORS))
    np.testing.assert_allclose(fig.axes[1]._colorbar.get_ticks(), DISTANCE_RANGES)
    assert ax.get_xlabel().startswith("X") and len(ax.get_xticks())
    # drawn atoms have the color of their distance
    fig.canvas.draw()
    index = np.digitize(sa.interlayer_distance(after[1]), DISTANCE_RANGES) - 1
    np.testing.assert_allclose(ax.collections[1].get_facecolors(), to_rgba_array(DISTANCE_COLORS)[index])


def test_other_ranges_and_gradient():
    original, relaxed, _ = sandwich()
    sa, after = analysis(original, relaxed)
    _, ax = sa.distance_map(after[1], ranges=[3, 4, 5, 6, 7], color=["blue", "white", "red"])
    colors = ax.collections[1].to_rgba([3.5, 6.5], alpha=1)
    np.testing.assert_allclose(colors, to_rgba_array(["blue", "red"]))
    _, ax = sa.distance_map(after[1], mode="gradient")
    distance = sa.interlayer_distance(after[1])
    np.testing.assert_allclose(ax.collections[1].get_clim(), (distance.min(), distance.max()))
    _, ax = sa.distance_map(after[1], mode="gradient", vmin=3, vmax=7)
    assert ax.collections[1].get_clim() == (3, 7)


def test_wrong_arguments():
    original, relaxed, _ = sandwich()
    sa, after = analysis(original, relaxed)
    with pytest.raises(ValueError, match="list of boundaries"):
        sa.distance_map(after[1], ranges=5)
    with pytest.raises(ValueError, match="vmin and vmax"):
        sa.distance_map(after[1], vmin=3)
    far = after[1].copy()
    far.pbc = False
    far.positions[:, 0] += 1000
    with pytest.raises(ValueError, match="no atom"):
        sa.distance_map(far)
    with pytest.raises(ValueError, match="prepare_G"):
        StrainAnalysis().distance_map(after[1])


def test_paper_gradient_runs_from_red_to_blue():
    sa = prepared()
    fig, ax = sa.in_plane("paper", 1)
    drawn = colored(ax)[0]
    low, high = min(sa.bond_diff), max(sa.bond_diff)
    assert drawn.get_clim() == (low, high)
    np.testing.assert_allclose(drawn.to_rgba([low, (low + high) / 2, high]), to_rgba_array(["red", "cyan", "blue"]), atol=0.01)
    assert fig.axes[1].get_ylabel().startswith("\u0394L")


def test_common_range_covers_all_structures():
    analyses = [prepared(0.05), prepared(0.4)]
    low, high = StrainAnalysis.common_range(analyses)
    assert low == min(min(sa.bond_diff) for sa in analyses)
    assert high == max(max(sa.bond_diff) for sa in analyses)
    with pytest.raises(ValueError, match="at least one"):
        StrainAnalysis.common_range([])


def test_overlay_leaves_room_for_the_axis_labels(tmp_path):
    sa = prepared()
    for show_axes in (False, True):
        fig, ax = sa.in_plane("paper", 1, show_axes=show_axes)
        sa.add_COF(fig, ax, "elements", "x", f"{tmp_path}/", clear_after=False)
        fig.canvas.draw()
        legend = ax.get_legend().get_window_extent()
        if show_axes:
            assert legend.y1 <= ax.xaxis.label.get_window_extent().y0 + 1
    plt.close("all")
