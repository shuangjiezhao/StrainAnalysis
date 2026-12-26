"""A relaxed structure that was saved upside down must give the same results."""
import os
import sys
import warnings

import numpy as np
import pytest
from ase import Atoms
from ase.build import graphene

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from optimized_strain_analysis import StrainAnalysis

RESULTS = ("z_change", "bond_z_change", "bond_diff", "strain_xx", "strain_yy", "strain_xy",
           "z_change_cof", "bond_diff_cof", "str_opt_x", "str_opt_y")


def stack(z=6.0):
    """Graphene with a porous sheet above and boron nitride below, before and after relaxation."""
    sheet = graphene(size=(6, 6, 1), vacuum=10)
    sheet.pbc = True
    sheet.positions[:, 2] = z
    cof = sheet.copy()
    cof.positions[:, 2] += 3.4
    pore = cof.cell.cartesian_positions([10 / 18, 11 / 18, 0])
    del cof[np.linalg.norm((cof.positions - pore)[:, :2], axis=1) < 3]
    nitride = sheet.copy()
    nitride.symbols = ["B", "N"] * 36
    nitride.positions[:, 2] -= 3.3
    before = sheet + cof + nitride
    after = before.copy()
    s = before.get_scaled_positions()
    # a bump that points up and has no symmetry
    after.positions[:, 2] += 0.3 * np.exp(-20 * ((s[:, 0] - 0.3) ** 2 + (s[:, 1] - 0.6) ** 2))
    after.positions[:, 0] += 0.03 * np.sin(2 * np.pi * s[:, 0])
    after.positions += np.random.default_rng(0).normal(0, 0.01, after.positions.shape)
    # like a real relaxation, keep the center of mass
    after.positions -= after.get_center_of_mass() - before.get_center_of_mass()
    return before, after


def mirror_z(atoms):
    atoms.positions[:, 2] = atoms.cell[2, 2] - atoms.positions[:, 2]


def mirror_z_negative(atoms):
    atoms.positions[:, 2] *= -1


def turn(axis):
    """Rotate the atoms by 180 degrees. The lattice is the same afterwards."""
    def flip(atoms):
        atoms.positions *= [1, -1, -1] if axis == "x" else [-1, 1, -1]
        atoms.wrap()
    return flip


def turn_with_cell(atoms):
    atoms.rotate(180, "x", rotate_cell=True)


def turn_by_any_angle(atoms):
    atoms.rotate(180, "x", rotate_cell=True)
    atoms.rotate(37, "z", rotate_cell=True)


FLIPS = [mirror_z, mirror_z_negative, turn("x"), turn("y"), turn_with_cell, turn_by_any_angle]


def analyse(before, after, align=True):
    sa = StrainAnalysis()
    if align:
        before, after = sa.align_structures(before, after)
    layers_before = sa.layer_sep(before, True)
    layers_after = sa.layer_sep(after, True)
    flakes = [(sa.flake_generator(b, 2, 2, 1), sa.flake_generator(a, 2, 2, 1, reference=b))
              for b, a in zip(layers_before, layers_after)]
    sa.prepare_G(*flakes[0])
    sa.prepare_COF(*flakes[2])
    return sa, [sa.d_vacuum(layer) for layer in layers_after]


def periodic_bonds(before, after):
    """Atoms, height, and length change of each graphene bond.

    The outline of a flake depends on how the original file was wrapped, the
    bonds of the periodic layer do not.
    """
    sa = StrainAnalysis()
    before, after = sa.align_structures(before, after)
    sa.prepare_G(sa.layer_sep(before, True)[0], sa.layer_sep(after, True)[0])
    return np.array(sorted((*atoms, height, change) for atoms, height, change
                           in zip(sa.bond_atoms, sa.bond_z_change, sa.bond_diff)))


def assert_same_results(result, expected):
    for name in RESULTS:
        np.testing.assert_allclose(getattr(result[0], name), getattr(expected[0], name),
                                   atol=1e-6, err_msg=name)
    np.testing.assert_allclose(result[1], expected[1], atol=1e-6)


@pytest.mark.parametrize("flip", FLIPS)
@pytest.mark.parametrize("shift", [(0, 0, 0), (0.7, -1.9, 4.0), (0, 0, -9.0)])
@pytest.mark.parametrize("wrap", [False, True])
def test_flipped_stack_gives_the_same_results(flip, shift, wrap):
    before, after = stack()
    expected = analyse(before, after, align=False)
    saved = after.copy()
    flip(saved)
    saved.positions += shift
    if wrap:
        saved.wrap()
    unchanged = saved.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = analyse(before, saved)
    assert result[0].flipped
    assert_same_results(result, expected)
    assert saved == unchanged


def test_without_alignment_the_heights_are_reversed():
    before, after = stack()
    saved = after.copy()
    mirror_z(saved)
    right = np.array(analyse(before, after)[0].z_change)
    wrong = np.array(analyse(before, saved, align=False)[0].z_change)
    assert np.corrcoef(right, wrong)[0, 1] == pytest.approx(-1)


@pytest.mark.parametrize("flip_before", [None] + FLIPS)
@pytest.mark.parametrize("flip_after", [None] + FLIPS)
def test_up_means_toward_the_cof_for_every_layer_order(flip_before, flip_after):
    before, after = stack()
    expected, _ = analyse(before, after)
    bonds = periodic_bonds(before, after)
    for atoms, flip in ((before, flip_before), (after, flip_after)):
        if flip:
            flip(atoms)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result, _ = analyse(before, after)
    assert result.flipped == ((flip_before is None) != (flip_after is None))
    assert result.mean_height_cof - result.mean_height == pytest.approx(3.4)
    # the bump points toward the COF, whatever the files look like
    assert np.max(result.z_change) > 0.2 and np.min(result.z_change) > -0.1
    for name in ("z_change", "z_change_cof"):
        np.testing.assert_allclose(getattr(result, name), getattr(expected, name), atol=1e-6, err_msg=name)
    np.testing.assert_allclose(periodic_bonds(before, after), bonds, atol=1e-6)


def test_original_cut_by_the_cell_boundary():
    """The graphene is at the top of the cell and the COF at the bottom, but really above it."""
    before, after = stack()
    expected, _ = analyse(before, after)
    for atoms in (before, after):
        atoms.positions[:, 2] += 11.5
        atoms.wrap()
    sa = StrainAnalysis()
    layers = sa.layer_sep(before, True)
    assert sa.d_vacuum(layers[2]) < sa.d_vacuum(layers[0])
    result, _ = analyse(before, after)
    np.testing.assert_allclose(result.z_change, expected.z_change, atol=1e-6)


def test_unclear_direction_needs_the_layers_to_be_named():
    before, after = stack()
    second = before[72:-72]
    second.positions[:, 2] -= 6.7
    before += second
    second = after[72:-72]
    second.positions[:, 2] -= 6.7
    after += second
    sa = StrainAnalysis()
    with pytest.raises(ValueError, match="Name the two layers.*0: C72 at z"):
        sa.align_structures(before, after)
    heights = [sa.d_vacuum(layer) for layer in sa.layer_sep(before, True)]
    top, bottom = int(np.argmax(heights)), int(np.argmin(heights))
    a, _ = sa.align_structures(before, after, graphene=0, cof=top)
    np.testing.assert_allclose(a.positions, before.positions)
    a, _ = sa.align_structures(before, after, graphene=0, cof=bottom)
    layers = sa.layer_sep(a, True)
    assert sa.d_vacuum(layers[bottom]) > sa.d_vacuum(layers[0]) > sa.d_vacuum(layers[top])


def test_cof_below_graphene_gives_a_warning_if_the_step_is_skipped():
    before, after = stack()
    mirror_z(before)
    mirror_z(after)
    with pytest.warns(UserWarning, match="align_structures"):
        analyse(before, after, align=False)


def test_stack_without_vacuum_gives_a_warning():
    before, after = stack()
    for atoms in (before, after):
        atoms.cell[2, 2] = 10.2
    with pytest.warns(UserWarning, match="no vacuum"):
        StrainAnalysis().align_structures(before, after)


def test_structure_that_was_not_flipped_is_unchanged():
    before, after = stack()
    after.positions += [0.05, 0.02, 0.1]  # a real drift
    sa = StrainAnalysis()
    _, aligned = sa.align_structures(before, after)
    assert sa.flipped is False
    np.testing.assert_allclose(aligned.positions, after.positions, atol=1e-10)
    np.testing.assert_allclose(aligned.cell, after.cell)


def test_shifted_and_wrapped_structure_is_moved_back():
    before, after = stack()
    saved = after.copy()
    saved.positions[:, 2] += 15  # the stack now crosses the top of the cell
    saved.wrap()
    sa = StrainAnalysis()
    _, aligned = sa.align_structures(before, saved)
    assert sa.flipped is False
    np.testing.assert_allclose(aligned.positions, after.positions, atol=1e-6)


def test_original_layer_split_by_the_bottom_of_the_cell():
    before, after = stack(z=0.0)
    expected = analyse(before, after, align=False)
    before.wrap()
    mirror_z(after)
    after.wrap()
    result = analyse(before, after)
    assert result[0].flipped
    np.testing.assert_allclose(result[0].z_change, expected[0].z_change, atol=1e-6)


def test_other_vacuum_and_relaxed_cell():
    before, after = stack()
    after.set_cell(after.cell * np.array([[1.02], [0.99], [1]]), scale_atoms=True)
    expected = analyse(before, after)
    assert expected[0].flipped is False
    mirror_z(after)
    after.cell[2, 2] += 7
    result = analyse(before, after)
    assert result[0].flipped
    assert_same_results(result, expected)


def test_layers_that_slide_and_approach_each_other():
    before, after = stack()
    after.positions[72:-72] += [1.2, 0.4, -0.4]
    expected = StrainAnalysis().layer_sep(after, True)
    gap = StrainAnalysis().d_interlayer(expected[0], expected[2])
    turn("x")(after)
    sa = StrainAnalysis()
    layers = sa.layer_sep(sa.align_structures(before, after)[1], True)
    assert sa.flipped
    assert sa.d_interlayer(layers[0], layers[2]) == pytest.approx(gap)
    assert sa.d_vacuum(layers[1]) < sa.d_vacuum(layers[0]) < sa.d_vacuum(layers[2])


@pytest.mark.parametrize("flip", FLIPS)
def test_layer_held_fixed_during_relaxation(flip):
    before, after = stack()
    after.positions[-72:] = before.positions[-72:]
    after.positions[:-72, 2] -= 0.3  # the other layers move closer
    expected = analyse(before, after)
    saved = after.copy()
    flip(saved)
    saved.positions[:, 2] += 1.7
    result = analyse(before, saved)
    assert result[0].flipped
    np.testing.assert_allclose(result[1], [layer.positions[:, 2].mean() for layer in
                                           StrainAnalysis().layer_sep(after, True)], atol=1e-6)
    assert_same_results(result, expected)


def test_symmetric_stack_is_recognised_by_its_atoms():
    sheet = graphene(size=(4, 4, 1), vacuum=10)
    sheet.pbc = True
    before = sheet.copy()
    for z in (3.4, 6.8):
        layer = sheet.copy()
        layer.positions[:, 2] += z
        before += layer
    after = before.copy()
    mirror_z(after)
    sa = StrainAnalysis()
    _, aligned = sa.align_structures(before, after, graphene=0, cof=1)
    assert sa.flipped
    np.testing.assert_allclose(aligned.positions, before.positions, atol=1e-6)


def test_file_grouped_by_element():
    before, after = stack()
    # mix the elements, so that grouping them really changes the order
    order = np.random.default_rng(1).permutation(len(before))
    before, after = before[order], after[order]
    saved = after[np.argsort(after.symbols, kind="stable")]
    mirror_z(saved)
    assert list(saved.symbols) != list(before.symbols)
    sa = StrainAnalysis()
    _, aligned = sa.align_structures(before, saved)
    assert sa.flipped
    assert list(aligned.symbols) == list(before.symbols)
    np.testing.assert_allclose(aligned.positions, after.positions, atol=1e-6)


def test_single_flat_layer_gives_a_warning():
    layer = graphene(size=(4, 4, 1), vacuum=10)
    layer.pbc = True
    after = layer.copy()
    after.positions += np.random.default_rng(0).normal(0, 0.05, after.positions.shape)
    sa = StrainAnalysis()
    with pytest.warns(UserWarning, match="upside down"):
        _, aligned = sa.align_structures(layer, after)
    assert sa.flipped is False
    np.testing.assert_allclose(aligned.positions, after.positions, atol=1e-10)


def test_files_that_do_not_belong_together_are_rejected():
    before, after = stack()
    sa = StrainAnalysis()
    with pytest.raises(ValueError, match="same atoms"):
        sa.align_structures(before, after[:-1])
    with pytest.raises(ValueError, match="same order"):
        shuffled = after.copy()
        shuffled.positions = after.positions[np.random.default_rng(0).permutation(len(after))]
        sa.align_structures(before, shuffled)
    with pytest.raises(ValueError, match="cells"):
        larger = after.copy()
        larger.set_cell(after.cell * 1.3)
        sa.align_structures(before, larger)
    with pytest.raises(ValueError, match="periodic cell"):
        sa.align_structures(before, Atoms(after.symbols, positions=after.positions))


@pytest.mark.parametrize("height", [-4.0, 0.0, 5.0])
def test_reference_height_keeps_its_sign(height):
    sa = StrainAnalysis()
    before = graphene(size=(3, 3, 1), vacuum=10)
    before.positions[:, 2] = height
    after = before.copy()
    after.positions[:, 2] += 0.2
    assert sa.d_vacuum(before) == pytest.approx(height)
    sa.prepare_G(before, after)
    np.testing.assert_allclose(sa.z_change, 0.2)
    np.testing.assert_allclose(sa.bond_z_change, 0.2)
