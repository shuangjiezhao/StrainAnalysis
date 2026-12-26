"""Percent strain and colorbar units, checked against known strain values."""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from ase import Atoms
from ase.build import graphene

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from optimized_strain_analysis import StrainAnalysis

CC = 2.46 / np.sqrt(3)  # C-C bond length of the unstrained sheet, in Angstrom


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def flake(scale_x=1.0, scale_y=1.0):
    atoms = graphene(a=2.46, size=(4, 4, 1), vacuum=10)
    atoms.set_pbc(False)
    atoms.set_cell(None)
    atoms.positions *= [scale_x, scale_y, 1.0]
    return atoms


def prepared(before, after):
    sa = StrainAnalysis()
    sa.prepare_G(before, after, after.positions[:, 2].mean())
    return sa


def colorbar_label(fig):
    return fig.axes[1].get_ylabel()


def test_formula():
    result = StrainAnalysis.percent_strain([2.0, 2.0, 1.6], [2.1, 1.9, 1.6])
    np.testing.assert_allclose(result, [5.0, -5.0, 0.0], atol=1e-12)


@pytest.mark.parametrize("percent", [2.0, -2.0])
def test_uniform_strain(percent):
    scale = 1 + percent / 100
    sa = prepared(flake(), flake(scale, scale))
    assert len(sa.bond_strain) == len(sa.bond_diff) > 0
    np.testing.assert_allclose(sa.bond_strain, percent, atol=1e-9)
    np.testing.assert_allclose(sa.bond_diff, CC * percent / 100, atol=1e-9)


def test_uniaxial_strain_depends_on_bond_direction():
    sa = prepared(flake(), flake(scale_y=1.03))
    dx = np.subtract(sa.bondlist_right_coor_x, sa.bondlist_left_coor_x)
    along_y = np.isclose(dx, 0, atol=1e-6)
    assert along_y.any() and (~along_y).any()
    strain = np.asarray(sa.bond_strain)
    np.testing.assert_allclose(strain[along_y], 3.0, atol=1e-9)
    # The other bonds lie 30 degrees from x: length^2 = cos^2 + (1.03 sin)^2.
    tilted = (np.sqrt(0.75 + 0.25 * 1.03**2) - 1) * 100
    np.testing.assert_allclose(strain[~along_y], tilted, atol=1e-9)


def test_cof_strain():
    sa = StrainAnalysis()
    sa.prepare_COF(flake(), flake(1.02, 1.02))
    np.testing.assert_allclose(sa.bond_strain_cof, 2.0, atol=1e-9)


def test_in_plane_defaults_to_angstrom():
    sa = prepared(flake(), flake(scale_y=1.03))
    fig, ax = sa.in_plane(["blue", "red"], 1)
    np.testing.assert_allclose(ax.collections[0].get_array(), sa.bond_diff)
    assert colorbar_label(fig) == "\u0394d / $\\AA$"
    fig.canvas.draw()


def test_in_plane_percent():
    sa = prepared(flake(), flake(scale_y=1.03))
    fig, ax = sa.in_plane(["blue", "red"], 1, unit="percent")
    bonds = ax.collections[0]
    np.testing.assert_allclose(bonds.get_array(), sa.bond_strain)
    np.testing.assert_allclose(
        bonds.get_clim(), [min(sa.bond_strain), max(sa.bond_strain)]
    )
    assert colorbar_label(fig) == "Strain / %"
    fig.canvas.draw()


def test_in_plane_percent_respects_limits():
    sa = prepared(flake(), flake(scale_y=1.03))
    _, ax = sa.in_plane(["blue", "red"], 1, vmin=-5, vmax=5, unit="percent")
    assert ax.collections[0].get_clim() == (-5, 5)


def test_in_plane_rejects_unknown_unit():
    sa = prepared(flake(), flake())
    with pytest.raises(ValueError, match="unit"):
        sa.in_plane(["blue", "red"], 1, unit="nm")


def test_out_plane_label_stays_in_angstrom():
    sa = prepared(flake(), flake())
    fig, _ = sa.out_plane(["blue", "red"], vmin=-1, vmax=1)
    assert colorbar_label(fig).startswith("Graphene height / $\\AA$\n")
    fig.canvas.draw()


def test_formed_bond_has_no_strain_but_can_be_drawn():
    before = Atoms("C4", positions=[[x, 0, 0] for x in (-1, 1.4, 2.9, 4.4)])
    after = Atoms("C4", positions=[[x, 0, 0] for x in (0, 1.4, 3.05, 4.4)])
    with pytest.warns(UserWarning) as caught:
        sa = prepared(before, after)
    assert caught[0].filename == __file__  # points at the caller, not the library
    nan = float("nan")
    np.testing.assert_allclose(sa.bond_strain, [nan, nan, 10, 10, -10, -10])
    fig, ax = sa.in_plane(["blue", "red"], 1, unit="percent")
    fig.canvas.draw()
    np.testing.assert_allclose(ax.collections[0].get_clim(), [-10, 10])
