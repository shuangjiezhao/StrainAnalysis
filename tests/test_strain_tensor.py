"""Strain tensor per atom and maps of the COF, checked against known deformations."""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from ase import Atoms
from ase.build import graphene, molecule

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from optimized_strain_analysis import StrainAnalysis

COMPONENTS = ("xx", "yy", "xy")
COLORS = ["blue", "lightgrey", "red"]


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def flake():
    atoms = graphene(a=2.46, size=(4, 4, 1), vacuum=10)
    atoms.set_pbc(False)
    atoms.set_cell(None)
    return atoms


def deformed(atoms, matrix):
    atoms = atoms.copy()
    atoms.positions = atoms.positions @ np.transpose(matrix)
    return atoms


def rotation(axis, degrees):
    atoms = Atoms("H3", positions=np.eye(3))
    atoms.rotate(degrees, axis)
    return atoms.positions.T


def tensor(before, after):
    sa = StrainAnalysis()
    sa.prepare_G(before, after, 0)
    return np.array([sa.strain_xx, sa.strain_yy, sa.strain_xy])


def bond_counts(atoms):
    sa = StrainAnalysis()
    sa.prepare_G(atoms, atoms, 0)
    return np.bincount([i for i, _ in sa.bond_atoms], minlength=len(atoms))


def assert_uniform(result, expected, counts):
    inside = counts > 1
    assert inside.any() and not inside.all()
    expected = np.broadcast_to(np.reshape(expected, (3, 1)), result[:, inside].shape)
    np.testing.assert_allclose(result[:, inside], expected, atol=1e-8)
    assert np.isnan(result[:, ~inside]).all()


@pytest.mark.parametrize("xx, yy, xy", [
    (3, 0, 0), (0, -2, 0), (1.5, 1.5, 0), (0, 0, 1), (2, -1, 0.5), (0, 0, 0),
])
def test_uniform_strain(xx, yy, xy):
    before = flake()
    matrix = np.eye(3) + np.array([[xx, xy, 0], [xy, yy, 0], [0, 0, 0]]) / 100
    result = tensor(before, deformed(before, matrix))
    assert_uniform(result, [xx, yy, xy], bond_counts(before))


@pytest.mark.parametrize("axis, degrees", [("z", 20), ("x", 15), ("y", 40)])
def test_rotated_or_tilted_layer_has_only_the_real_strain(axis, degrees):
    before = flake()
    matrix = rotation(axis, degrees) @ np.diag([1.02, 0.99, 1])
    result = tensor(before, deformed(before, matrix))
    assert_uniform(result, [2, -1, 0], bond_counts(before))


def test_layer_that_starts_tilted():
    tilt = rotation("x", 30)
    before = flake()
    after = deformed(before, np.diag([1, 1.03, 1]))
    result = tensor(deformed(before, tilt), deformed(after, tilt))
    assert_uniform(result, [0, 3, 0], bond_counts(before))


def test_buckled_layer_that_only_rotates():
    before = flake()
    before.positions[::2, 2] += 0.3
    result = tensor(before, deformed(before, rotation("y", 25)))
    assert_uniform(result, [0, 0, 0], bond_counts(before))


def test_periodic_layer_with_a_smooth_strain_field():
    before = graphene(a=2.46, size=(24, 4, 1), vacuum=10)
    before.pbc = True
    before.wrap()
    # shift along x that depends on x and y through the first cell coordinate
    phase = 2 * np.pi * before.get_scaled_positions()[:, 0]
    after = before.copy()
    after.positions[:, 0] += 0.2 * np.sin(phase)
    slope = 0.2 * 2 * np.pi / before.cell[0, 0] * np.cos(phase) * 100
    expected = [slope, 0 * slope, slope / np.sqrt(3) / 2]
    # the fit averages over one bond length, so it follows a gradient only to a few percent
    np.testing.assert_allclose(tensor(before, after), expected, atol=0.05 * slope.max())


@pytest.mark.parametrize("wrapped", [False, True])
def test_edge_atoms_that_cross_the_cell_boundary(wrapped):
    """Atoms of a flake get the strain of the periodic layer, also at its edge."""
    before = graphene(a=2.46, size=(6, 6, 1), vacuum=10)
    before.pbc = True
    after = before.copy()
    after.positions += np.random.default_rng(0).normal(0, 0.01, after.positions.shape)
    assert (after.get_scaled_positions(wrap=False) < 0).any()
    if wrapped:
        after.wrap()
    sa = StrainAnalysis()
    flake_before = sa.flake_generator(before, 2, 2, 1)
    result = tensor(flake_before, sa.flake_generator(after, 2, 2, 1, reference=before))

    counts = bond_counts(flake_before)
    np.testing.assert_array_equal(np.isnan(result[0]), counts < 2)
    # a flake is four copies of the cell; compare the atoms that keep all their bonds
    periodic = np.tile(tensor(before, after), 4)
    np.testing.assert_allclose(result[:, counts == 3], periodic[:, counts == 3], atol=1e-8)


def test_atoms_without_enough_bonds_have_no_strain():
    benzene = molecule("C6H6")
    result = tensor(benzene, deformed(benzene, np.diag([1.01, 1, 1])))
    carbon = benzene.symbols == "C"
    np.testing.assert_allclose(result[:, carbon].T, np.tile([1, 0, 0], (6, 1)), atol=1e-8)
    assert np.isnan(result[:, ~carbon]).all()

    line = Atoms("C3", positions=[[0, 0, 0], [1.3, 0.05, 0], [2.6, 0, 0]])
    assert np.isnan(tensor(line, line)).all()
    lone = Atoms("He")
    assert np.isnan(tensor(lone, lone)).all()


def test_formed_and_broken_bonds_are_left_out_of_the_fit():
    # the central atom keeps two bonds, loses the third and gains a new one
    before = Atoms("C5", positions=[[0, 0, 0], [1.4, 0, 0], [0, 1.4, 0], [-1.4, 0, 0], [0, -2.4, 0]])
    after = before.copy()
    after.positions[1, 0] = 1.4 * 1.02
    after.positions[3, 0] = -2.4
    after.positions[4, 1] = -1.4
    with pytest.warns(UserWarning):
        result = tensor(before, after)
    np.testing.assert_allclose(result[:, 0], [2, 0, 0], atol=1e-8)


def prepared_layers():
    """Graphene stretched along x, and a smaller, rippled COF stretched along y."""
    sa = StrainAnalysis()
    sheet = flake()
    sa.prepare_G(sheet, deformed(sheet, np.diag([1.02, 1, 1])), 0)
    cof = molecule("C6H6")
    after = deformed(cof, np.diag([1, 1.03, 1]))
    after.positions[:, 2] = 3.4 + 0.1 * after.positions[:, 0]
    sa.prepare_COF(cof, after)
    return sa


def test_layers_are_stored_separately():
    sa = prepared_layers()
    assert np.nanmax(sa.strain_xx) == pytest.approx(2)
    assert np.nanmax(sa.strain_yy_cof) == pytest.approx(3)
    assert len(sa.strain_xx) == 32
    assert len(sa.strain_xx_cof) == 12


@pytest.mark.parametrize("layer, suffix", [("graphene", ""), ("cof", "_cof"), ("COF", "_cof")])
def test_maps_draw_the_chosen_layer(layer, suffix):
    sa = prepared_layers()

    fig, ax = sa.in_plane(COLORS, 1, unit="percent", layer=layer)
    np.testing.assert_allclose(ax.collections[0].get_array(), getattr(sa, "bond_strain" + suffix))
    fig.canvas.draw()

    fig, ax = sa.out_plane(COLORS, vmin=-1, vmax=1, layer=layer)
    np.testing.assert_allclose(ax.collections[1].get_array(), getattr(sa, "z_change" + suffix))
    assert len(ax.collections[0].get_segments()) == len(getattr(sa, "bond_diff" + suffix))
    fig.canvas.draw()

    for component in COMPONENTS:
        fig, ax = sa.strain_map(COLORS, component, layer=layer)
        values = np.ma.filled(ax.collections[1].get_array(), np.nan)
        np.testing.assert_allclose(values, getattr(sa, f"strain_{component}{suffix}"))
        fig.canvas.draw()


def test_default_layer_is_graphene():
    sa = prepared_layers()
    _, ax = sa.in_plane(COLORS, 1)
    np.testing.assert_allclose(ax.collections[0].get_array(), sa.bond_diff)
    _, ax = sa.out_plane(COLORS, vmin=-1, vmax=1)
    np.testing.assert_allclose(ax.collections[1].get_array(), sa.z_change)


def test_height_map_label_names_the_cof():
    sa = prepared_layers()
    fig, _ = sa.out_plane(COLORS, vmin=-1, vmax=1, layer="cof")
    assert fig.axes[1].get_ylabel().startswith("Height from COF mean / $\\AA$\n")


def test_strain_map_color_scale():
    sa = prepared_layers()
    _, ax = sa.strain_map(COLORS, "yy", layer="cof")
    np.testing.assert_allclose(ax.collections[1].get_clim(), [-3, 3])
    _, ax = sa.strain_map(COLORS, "yy", layer="cof", vmin=0, vmax=5)
    assert ax.collections[1].get_clim() == (0, 5)
    _, ax = sa.strain_map(COLORS, "yy")  # no strain along y in the graphene
    assert ax.collections[1].get_clim() == (-1, 1)


def test_atoms_without_strain_are_grey():
    sa = prepared_layers()
    fig, ax = sa.strain_map(COLORS, "yy", layer="cof")
    fig.canvas.draw()
    colors = ax.collections[1].get_facecolors()
    grey = np.isclose(colors[:, :3], 0.6).all(axis=1)
    np.testing.assert_array_equal(grey, np.isnan(sa.strain_yy_cof))
    assert grey.sum() == 6


def test_wrong_arguments():
    sa = prepared_layers()
    with pytest.raises(ValueError, match="layer"):
        sa.in_plane(COLORS, 1, layer="top")
    with pytest.raises(ValueError, match="component"):
        sa.strain_map(COLORS, "zz")
    with pytest.raises(ValueError, match="prepare_COF"):
        StrainAnalysis().out_plane(COLORS, layer="cof")
