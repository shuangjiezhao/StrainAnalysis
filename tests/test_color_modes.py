"""Smooth gradient and fixed ranges, the two color modes of the maps."""
import matplotlib

matplotlib.use("Agg")
import numpy as np
import pytest
from matplotlib.colors import to_rgba, to_rgba_array

from test_overlay import colored, fast_figures, prepared  # noqa: F401 (fast_figures is a fixture)

from optimized_strain_analysis import RANGES, StrainAnalysis

BOUNDS = [-0.3, -0.1, -0.02, 0.02, 0.1, 0.3]
FIVE = ["navy", "skyblue", "lightgrey", "orange", "darkred"]


def bars(fig):
    """Colorbar axes, on the right of the map or below it."""
    return [ax for ax in fig.axes + fig.axes[0].child_axes if hasattr(ax, "_colorbar")]


def draw(sa, name, tmp_path, **options):
    """Draw one of the maps; returns the figure and the colored collections."""
    if name == "add_COF":
        fig, ax = sa.out_plane(["lightgrey", "0.2"])
        sa.add_COF(fig, ax, options.pop("color", None), "x", f"{tmp_path}/", clear_after=False, **options)
        return fig, colored(ax)[-1:]
    if name == "compare_layers":
        fig, ax = sa.compare_layers("x", f"{tmp_path}/", **options)
        return fig, colored(ax)
    fig, ax = getattr(sa, name)(**options)
    return fig, colored(ax) or ax.collections[-1:]


MAPS = ["out_plane", "in_plane", "strain_map", "add_COF", "compare_layers"]


@pytest.mark.parametrize("name", MAPS)
def test_each_range_has_its_own_color(tmp_path, name):
    fig, drawn = draw(prepared(), name, tmp_path, ranges=BOUNDS, color=FIVE)
    middles = [-0.2, -0.05, 0, 0.05, 0.2]
    for collection in drawn:
        np.testing.assert_allclose(collection.to_rgba(middles, alpha=1), to_rgba_array(FIVE))
        # no shades within a range
        np.testing.assert_array_equal(collection.to_rgba([0.021, 0.099]), collection.to_rgba([0.05, 0.05]))
    colorbar = bars(fig)[-1]._colorbar
    np.testing.assert_allclose(colorbar.get_ticks(), BOUNDS)


@pytest.mark.parametrize("name", MAPS)
def test_gradient_is_the_default_and_smooth(tmp_path, name):
    for options in ({}, {"mode": "gradient"}):
        _, drawn = draw(prepared(), name, tmp_path, **options)
        for collection in drawn:
            low, high = collection.get_clim()
            assert low == -high
            np.testing.assert_allclose(collection.to_rgba(0.0, alpha=1), to_rgba("0.8"), atol=0.01)
            shades = collection.to_rgba(np.linspace(low, high, 50))
            assert len(np.unique(shades, axis=0)) == 50


def test_drawn_bonds_have_the_color_of_their_range():
    sa = prepared()
    _, ax = sa.in_plane(unit="percent", ranges=[-2, -0.5, 0.5, 2], color=["blue", "lightgrey", "red"])
    ax.figure.canvas.draw()
    strain = np.array(sa.bond_strain)
    expected = np.where(strain < -0.5, "blue", np.where(strain < 0.5, "lightgrey", "red"))
    assert len(set(expected)) > 1
    np.testing.assert_allclose(colored(ax)[0].get_edgecolors(), to_rgba_array(list(expected)))
    # out_plane colors its bonds and atoms in different ways, but from one scale
    _, ax = sa.out_plane(ranges=[-0.5, -0.05, 0.05, 0.5], color=["blue", "lightgrey", "red"], transparency=1)
    ax.figure.canvas.draw()
    for heights, colors in ((sa.bond_z_change, ax.collections[0].get_edgecolors()),
                            (sa.z_change, ax.collections[1].get_facecolors())):
        heights = np.array(heights)
        expected = np.where(heights < -0.05, "blue", np.where(heights < 0.05, "lightgrey", "red"))
        np.testing.assert_allclose(colors, to_rgba_array(list(expected)))


def test_missing_values_stay_grey_in_ranges():
    sa = prepared()
    sa.bond_diff[0] = np.nan
    _, ax = sa.in_plane(mode="ranges")
    ax.figure.canvas.draw()
    np.testing.assert_allclose(colored(ax)[0].get_edgecolors()[0], to_rgba("0.6"))
    sa.strain_xx[3] = np.nan
    _, ax = sa.strain_map(mode="ranges")
    ax.figure.canvas.draw()
    np.testing.assert_allclose(ax.collections[1].get_facecolors()[3], to_rgba("0.6"))


@pytest.mark.parametrize("bounds", [
    [-3, -2, -1, -0.5, 0.5, 1, 2, 3], [0, 1, 2, 3, 4, 5, 6, 7], [-2, -1, 0, 1, 2], [-0.1, 0.1, 0.2, 0.3, 5, 6, 7, 8], [-3, -2, -1]])
def test_default_colors_never_mix_up_the_two_directions(bounds):
    bounds = np.array(bounds, dtype=float)
    colors = to_rgba_array(StrainAnalysis._range_colors(bounds, None))
    assert len(np.unique(colors, axis=0)) == len(bounds) - 1
    for low, high, (red, _, blue, _) in zip(bounds, bounds[1:], colors):
        if high <= 0:
            assert blue > red
        elif low >= 0:
            assert red > blue
        else:
            assert red == pytest.approx(0.8) and blue == pytest.approx(0.8)


def test_seven_default_colors():
    bounds = StrainAnalysis._round_ranges(7, 1)
    np.testing.assert_allclose(StrainAnalysis._range_colors(bounds, None), to_rgba_array(RANGES), atol=0.02)


@pytest.mark.parametrize("count", [2, 3, 6, 7, 10])
@pytest.mark.parametrize("limit", [0.0123, 0.2873, 0.3, 1, 7.7, 250])
def test_number_of_ranges_gives_round_boundaries(count, limit):
    bounds = StrainAnalysis._round_ranges(count, limit)
    assert len(bounds) == count + 1
    np.testing.assert_allclose(bounds, -bounds[::-1])
    assert limit * (1 - 1e-9) <= bounds[-1] <= 1.51 * limit
    width = bounds[1] - bounds[0]
    assert float(f"{width:.2g}") == pytest.approx(width)


def test_common_limit_gives_structures_the_same_ranges():
    small, large = prepared(0.05), prepared(0.4)
    limit = StrainAnalysis.common_limit([small, large])
    ticks = [bars(sa.out_plane(mode="ranges", limit=limit)[0])[0]._colorbar.get_ticks() for sa in (small, large)]
    np.testing.assert_array_equal(*ticks)
    assert ticks[0][-1] >= limit


def test_values_beyond_the_ranges_keep_the_last_color():
    sa = prepared(0.2)
    fig, ax = sa.out_plane(ranges=[-0.1, -0.05, 0.05, 0.1])
    scatter = ax.collections[1]
    np.testing.assert_array_equal(scatter.to_rgba([-5, 5]), scatter.to_rgba([-0.07, 0.07]))
    assert bars(fig)[0]._colorbar.extend == "both"


def test_own_colors_of_in_plane_keep_their_scale():
    sa = prepared()
    _, ax = sa.in_plane(["green", "yellow"], 1.5)
    assert colored(ax)[0].get_clim() == (min(sa.bond_diff), max(sa.bond_diff))
    _, ax = sa.in_plane(["green", "yellow"], 1.5, limit=0.2)
    assert colored(ax)[0].get_clim() == (-0.2, 0.2)


@pytest.mark.parametrize("options, message", [
    ({"mode": "steps"}, "mode must be"),
    ({"mode": "gradient", "ranges": BOUNDS}, "mode='ranges'"),
    ({"ranges": [0.1, 0, 0.2]}, "low to high"),
    ({"ranges": [0]}, "low to high"),
    ({"ranges": 1}, "at least 2"),
    ({"ranges": 2.5}, "at least 2"),
    ({"ranges": BOUNDS, "limit": 1}, "limit"),
    ({"mode": "ranges", "vmax": 1}, "vmin and vmax"),
    ({"limit": 0}, "positive"),
    ({"limit": 1, "vmin": 0}, "not both"),
])
@pytest.mark.parametrize("name", ["out_plane", "in_plane", "strain_map"])
def test_wrong_arguments(name, options, message):
    with pytest.raises(ValueError, match=message):
        getattr(prepared(), name)(**options)


def test_ranges_need_colors_by_value(tmp_path):
    sa = prepared()
    fig, ax = sa.out_plane()
    with pytest.raises(ValueError, match="list of colors"):
        sa.add_COF(fig, ax, "black", "x", f"{tmp_path}/", ranges=BOUNDS)
