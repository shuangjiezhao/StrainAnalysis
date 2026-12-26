"""The COF drawn over graphene maps, and the meaning of the colors."""
import os
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from ase.build import graphene, molecule
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from optimized_strain_analysis import StrainAnalysis

COLORS = ["blue", "lightgrey", "red"]


@pytest.fixture(autouse=True)
def fast_figures(monkeypatch):
    """Save at a low resolution, and close all figures afterwards."""
    savefig = matplotlib.figure.Figure.savefig
    monkeypatch.setattr(matplotlib.figure.Figure, "savefig",
                        lambda self, *args, **kwargs: savefig(self, *args, **{**kwargs, "dpi": 40}))
    yield
    plt.close("all")


def prepared(ripple=0.2, stretch=1.02):
    """Rippled graphene with a stretched and tilted pyridine as the second layer."""
    sheet = graphene(a=2.46, size=(5, 5, 1), vacuum=10)
    sheet.set_pbc(False)
    sheet.set_cell(None)
    relaxed = sheet.copy()
    relaxed.positions[:, 0] *= 1.01
    x = relaxed.positions[:, 0]
    relaxed.positions[:, 2] += ripple * np.sin(2 * np.pi * x / np.ptp(x))
    ring = molecule("C5H5N")
    ring.rotate(90, "y")
    ring.positions += sheet.positions.mean(axis=0) + [0, 0, 3.4] - ring.positions.mean(axis=0)
    relaxed_ring = ring.copy()
    relaxed_ring.positions[:, 1] *= stretch
    relaxed_ring.positions[:, 2] += 0.05 * (ring.positions[:, 1] - ring.positions[:, 1].mean())
    sa = StrainAnalysis()
    sa.prepare_G(sheet, relaxed, sheet.positions[:, 2].mean())
    sa.prepare_COF(ring, relaxed_ring)
    return sa


def state(fig, ax):
    return (len(fig.axes), len(ax.get_children()), len(ax.child_axes), ax.get_xlim(), ax.get_ylim(),
            fig.axes[1].get_ylabel(), len(ax.get_xticks()), ax.get_legend())


def colored(ax):
    """Line collections of ax that show values."""
    return [c for c in ax.collections if isinstance(c, LineCollection) and c.get_array() is not None]


@pytest.mark.parametrize("color", ["black", (0, 0, 0), "elements", {"N": "orange"}, COLORS])
def test_overlay_is_saved_and_removed_again(tmp_path, color):
    sa = prepared()
    fig, ax = sa.out_plane(COLORS)
    before = state(fig, ax)
    for name in ("first", "second"):
        sa.add_COF(fig, ax, color, name, f"{tmp_path}/", show_atoms=True)
        assert (tmp_path / f"{name}.png").stat().st_size > 0
        assert state(fig, ax) == before
    # the second picture has no trace of the first one
    np.testing.assert_array_equal(*(plt.imread(tmp_path / f"{n}.png") for n in ("first", "second")))


def test_arguments_of_existing_scripts(tmp_path):
    sa = prepared()
    fig, ax = sa.in_plane(["green", "yellow"], 1.5)
    sa.add_COF(fig, ax, "black", "frame", f"{tmp_path}/", "True", "False", 0.7, 10, 0.5)
    outline, bonds = ax.patches
    assert bonds.get_edgecolor() == to_rgba("black", 0.7)
    assert (bonds.get_linewidth(), bonds.get_zorder()) == (0.5, 10)
    assert outline.get_edgecolor() == to_rgba("white", 0.7)
    assert outline.get_linewidth() > 0.5 and outline.get_zorder() < 10


@pytest.mark.parametrize("flag, drawn", [("True", 1), (True, 1), ("False", 0), (False, 0)])
def test_atoms_can_be_switched_with_text_or_bool(tmp_path, flag, drawn):
    sa = prepared()
    fig, ax = sa.in_plane(COLORS, 1)
    before = len(ax.collections)
    sa.add_COF(fig, ax, "black", "x", f"{tmp_path}/", show_atoms=flag, clear_after=False, outline=0)
    assert len(ax.collections) - before == drawn


def test_hydrogens_can_be_hidden(tmp_path):
    sa = prepared()
    fig, ax = sa.in_plane(COLORS, 1)
    sa.add_COF(fig, ax, "elements", "x", f"{tmp_path}/", show_atoms=True, clear_after=False,
               outline=0, show_hydrogens=False)
    assert [text.get_text() for text in ax.get_legend().get_texts()] == ["C", "N"]
    assert len(ax.collections[-1].get_offsets()) == 6


def test_element_colors_can_be_replaced(tmp_path):
    sa = prepared()
    fig, ax = sa.in_plane(COLORS, 1)
    sa.add_COF(fig, ax, {"N": "orange", "O": "red"}, "x", f"{tmp_path}/", show_atoms=True, clear_after=False)
    colors = ax.collections[-1].get_facecolors()
    orange = (colors == to_rgba("orange")).all(axis=1)
    np.testing.assert_array_equal(orange, np.array(sa.symbols_cof) == "N")


def test_view_grows_to_the_whole_cof_unless_zoomed(tmp_path):
    sa = prepared()
    sa.str_opt_x_cof = [x + 20 for x in sa.str_opt_x_cof]
    fig, ax = sa.in_plane(COLORS, 1)
    sa.add_COF(fig, ax, "black", "x", f"{tmp_path}/", clear_after=False)
    assert ax.get_xlim()[1] > max(sa.str_opt_x_cof)
    fig, ax = sa.in_plane(COLORS, 1)
    ax.set_xlim(2, 5)
    sa.add_COF(fig, ax, "black", "x", f"{tmp_path}/", clear_after=False)
    assert ax.get_xlim() == (2, 5)


@pytest.mark.parametrize("values", ["height", "angstrom", "percent", "xx", "yy", "xy"])
def test_same_color_means_same_value_in_both_layers(tmp_path, values):
    sa = prepared()
    fig, ax = sa.compare_layers("x", f"{tmp_path}/", values=values)
    sheet, cof = colored(ax)
    low, high = sheet.get_clim()
    assert low == -high and cof.get_clim() == (low, high)
    sample = np.linspace(low, high, 7)
    np.testing.assert_array_equal(sheet.to_rgba(sample), cof.to_rgba(sample))
    largest = max(np.abs(sheet.get_array()).max(), np.abs(cof.get_array()).max())
    assert high == pytest.approx(largest)
    # bonds without a value are drawn, but not in a color of the scale
    texts = [text.get_text() for text in ax.get_legend().get_texts()]
    missing = len(sa.bond_diff) + len(sa.bond_diff_cof) - len(sheet.get_array()) - len(cof.get_array())
    assert (missing > 0) == (values in ("xx", "yy", "xy")) == ("No value" in texts)


def test_percent_values_reach_the_right_layer(tmp_path):
    sa = prepared()
    _, ax = sa.compare_layers("x", f"{tmp_path}/")
    sheet, cof = colored(ax)
    np.testing.assert_allclose(sheet.get_array(), sa.bond_strain)
    np.testing.assert_allclose(cof.get_array(), sa.bond_strain_cof)


def test_zero_height_has_the_middle_color():
    for ripple in (0.05, 0.4):
        _, ax = prepared(ripple).out_plane()
        low, high = ax.collections[1].get_clim()
        assert low == -high
        np.testing.assert_allclose(ax.collections[1].cmap(ax.collections[1].norm(0.0)), to_rgba("0.8"), atol=0.01)


def test_common_limit_gives_structures_the_same_colors(tmp_path):
    small, large = prepared(0.05), prepared(0.4)
    limit = StrainAnalysis.common_limit([small, large])
    assert limit >= np.abs(large.z_change).max()
    maps = [sa.out_plane(limit=limit)[1].collections[1] for sa in (small, large)]
    maps += [colored(sa.compare_layers("x", f"{tmp_path}/", "height", limit=limit)[1])[1] for sa in (small, large)]
    np.testing.assert_array_equal([m.get_clim() for m in maps], [(-limit, limit)] * 4)
    for other in maps[1:]:
        np.testing.assert_array_equal(maps[0].cmap(maps[0].norm(0.03)), other.cmap(other.norm(0.03)))
    with pytest.raises(ValueError, match="prepare_G"):
        StrainAnalysis.common_limit([StrainAnalysis()])


def test_colorbar_shows_values_beyond_the_scale():
    sa = prepared(0.2)
    assert sa._extend(sa.z_change, -0.1, 0.1) == "both"
    assert sa._extend(sa.z_change, -1, 0.1) == "max"
    assert sa._extend([0.1, np.nan, -0.1], -0.1, 0.1) == "neither"


def test_label_names_the_direction_only_when_it_is_known():
    sa = prepared()
    sa.mean_height = sa.mean_height_cof = None
    assert sa.out_plane()[0].axes[1].get_ylabel().endswith("larger z")
    sa.mean_height, sa.mean_height_cof = 10, 13.4
    assert sa.out_plane()[0].axes[1].get_ylabel().endswith("graphene to COF")
    sa.mean_height_cof = 6.6 # COF below the graphene
    assert sa.out_plane()[0].axes[1].get_ylabel().endswith("larger z")


def test_wrong_reference_height_gives_a_warning():
    sa = prepared()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sa.out_plane()
    sa._prepare(*[graphene(size=(3, 3, 1), vacuum=10)] * 2, 0, "")
    with pytest.warns(UserWarning, match="reference height"):
        sa.out_plane()


def test_wrong_arguments(tmp_path):
    sa = prepared()
    with pytest.raises(ValueError, match="values must be"):
        sa.compare_layers("x", f"{tmp_path}/", values="zz")
    with pytest.raises(ValueError, match="limit"):
        sa.out_plane(limit=1, vmin=0)
    with pytest.raises(ValueError, match="prepare_COF"):
        sa = StrainAnalysis()
        sa.add_COF(*plt.subplots(), "black", "x", f"{tmp_path}/")
