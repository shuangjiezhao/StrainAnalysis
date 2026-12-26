"""Flakes of the original and the relaxed layer must keep the same shape."""
import os
import sys
import warnings

import numpy as np
import pytest
from ase.build import graphene, make_supercell

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from optimized_strain_analysis import StrainAnalysis


def relaxed_pair(z=10.0):
    """A sheet whose edge atoms relax across the cell boundary."""
    before = graphene(size=(6, 6, 1), vacuum=10)
    before.pbc = True
    before.positions[:, 2] = z
    after = before.copy()
    after.positions += np.random.default_rng(0).normal(0, 0.01, after.positions.shape)
    assert (after.get_scaled_positions(wrap=False) < 0).any()
    return before, after


def assert_same_shape(before, after, **options):
    sa = StrainAnalysis()
    flake_before = sa.flake_generator(before, 2, 2, 1)
    flake_after = sa.flake_generator(after, 2, 2, 1, **options)
    moved = np.linalg.norm(flake_after.positions - flake_before.positions, axis=1)
    assert moved.max() < 0.1
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no formed or broken bonds
        sa.prepare_G(flake_before, flake_after, 0)
    assert sa.bonds_formed == sa.bonds_broken == []


@pytest.mark.parametrize("z", [10.0, 0.0])
def test_atoms_relaxing_across_the_cell_boundary(z):
    assert_same_shape(*relaxed_pair(z))


@pytest.mark.parametrize("z", [10.0, 0.0])
@pytest.mark.parametrize("cells", [(0, 0, 0), (1, 0, 0), (-1, 2, 0)])
def test_reference_undoes_wrapping(z, cells):
    before, after = relaxed_pair(z)
    after.wrap()
    after.positions += np.array(cells) @ after.cell
    unchanged = after.positions.copy()
    assert_same_shape(before, after, reference=before)
    np.testing.assert_array_equal(after.positions, unchanged)


def test_reference_keeps_a_real_drift():
    before, _ = relaxed_pair()
    after = before.copy()
    after.positions += [0.5, 0.3, 0.2]
    flake = StrainAnalysis().flake_generator(after, 2, 2, 1, reference=before)
    expected = StrainAnalysis().flake_generator(before, 2, 2, 1).positions + [0.5, 0.3, 0.2]
    np.testing.assert_allclose(flake.positions, expected, atol=1e-10)


def test_layer_inside_the_cell_gives_the_same_flake_as_before():
    layer = graphene(size=(3, 3, 1), vacuum=10)
    layer.pbc = True
    layer.positions += [0.1, 0.1, 0]
    flake = StrainAnalysis().flake_generator(layer, 2, 3, 1)
    np.testing.assert_allclose(flake.positions, make_supercell(layer, np.diag([2, 3, 1])).positions)


def test_reference_with_other_atoms_is_rejected():
    before, after = relaxed_pair()
    with pytest.raises(ValueError, match="same atoms"):
        StrainAnalysis().flake_generator(after, 2, 2, 1, reference=before[:-1])


@pytest.mark.parametrize("wrap_before", [False, True])
@pytest.mark.parametrize("wrap_after", [False, True])
def test_sheet_split_by_the_bottom_of_the_cell(wrap_before, wrap_after):
    """The documented workflow for a rippled sheet at z = 0 under a second layer."""
    before, _ = relaxed_pair(0.0)
    before.positions[:, 2] += np.random.default_rng(1).normal(0, 0.02, len(before))
    top = before.copy()
    top.positions[:, 2] += 3.4
    before += top
    after = before.copy()
    after.positions += np.random.default_rng(2).normal(0, 0.01, after.positions.shape)
    expected = after.positions[:72, 2].copy()
    if wrap_before:
        before.wrap()
    if wrap_after:
        after.wrap()

    sa = StrainAnalysis()
    layers_before = sa.layer_sep(before, True)
    layers_after = sa.layer_sep(after, True)
    assert sa.d_interlayer(*layers_before) == pytest.approx(3.4, abs=0.02)
    assert_same_shape(layers_before[0], layers_after[0], reference=layers_before[0])
    flake = sa.flake_generator(layers_after[0], 1, 1, 1, reference=layers_before[0])
    np.testing.assert_allclose(flake.positions[:, 2], expected, atol=1e-10)


def test_layer_sep_keeps_thick_and_unsplit_layers():
    from ase.build import bulk
    diamond = bulk("C", cubic=True)
    raised = graphene(size=(2, 2, 1), vacuum=10)
    raised.pbc = True
    raised.positions[:, 2] += 25  # outside the cell, but in one piece
    for atoms in (diamond, raised):
        layer, = StrainAnalysis().layer_sep(atoms, True)
        np.testing.assert_allclose(layer.positions, atoms.positions)


def test_warning_points_to_reference():
    before, after = relaxed_pair()
    after.wrap()
    sa = StrainAnalysis()
    flakes = [sa.flake_generator(layer, 2, 2, 1) for layer in (before, after)]
    with pytest.warns(UserWarning, match="reference to flake_generator"):
        sa.prepare_G(*flakes, 0)
