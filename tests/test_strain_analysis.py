import multiprocessing
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pytest
from ase import Atoms
from ase.build import graphene, make_supercell, molecule
from ase.neighborlist import neighbor_list

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from optimized_strain_analysis import StrainAnalysis

TIMEOUT = 30


def _layer_sep_worker(geometry, periodicity, queue):
    queue.put(StrainAnalysis().layer_sep(geometry, periodicity))


def layer_sep(geometry, periodicity=False):
    """Run layer_sep in a separate process, so an endless loop fails the test."""
    context = multiprocessing.get_context('spawn')
    queue = context.Queue()
    process = context.Process(target=_layer_sep_worker, args=(geometry, periodicity, queue))
    process.start()
    try:
        return queue.get(timeout=TIMEOUT)
    except Exception:
        pytest.fail(f'layer_sep did not return a result within {TIMEOUT} s')
    finally:
        process.terminate()
        process.join()


def shifted_water(z):
    water = molecule('H2O')
    water.translate([0, 0, z])
    return water


def helium(z):
    return Atoms('He', positions=[[0, 0, z]])


@pytest.mark.parametrize('plane, axis', [('xy', 2), ('xz', 1), ('yz', 0)])
def test_mirror(plane, axis):
    ethanol = molecule('CH3CH2OH')
    ethanol.translate([1.0, 2.0, 3.0])
    before = ethanol.copy()

    StrainAnalysis().mirror(ethanol, plane)

    np.testing.assert_allclose(ethanol.get_all_distances(), before.get_all_distances(), atol=1e-10)
    # only the axis normal to the plane is reflected, about the mean position
    expected = before.get_positions()
    expected[:, axis] = 2 * expected[:, axis].mean() - expected[:, axis]
    np.testing.assert_allclose(ethanol.get_positions(), expected, atol=1e-10)


def sheets():
    """Graphene in cells that are, and are not, their own mirror image, with bonds of different length."""
    sheet = graphene(vacuum=10)
    sheet.pbc = True
    hexagonal = sheet * (4, 4, 1)
    rotated = hexagonal.copy()
    rotated.rotate(13, 'z', rotate_cell=True)
    for name, atoms in (('hexagonal', hexagonal), ('rotated', rotated),
                        ('oblique', make_supercell(sheet, [[5, 2, 0], [-2, 3, 0], [0, 0, 1]]))):
        atoms.positions += np.random.default_rng(0).normal(0, 0.02, atoms.positions.shape)
        yield pytest.param(atoms, id=name)


@pytest.mark.parametrize('plane', ['xy', 'xz', 'yz'])
@pytest.mark.parametrize('sheet', list(sheets()))
def test_mirror_keeps_all_periodic_bonds(sheet, plane):
    expected = np.sort(neighbor_list('d', sheet, 1.8))
    StrainAnalysis().mirror(sheet, plane)
    np.testing.assert_allclose(np.sort(neighbor_list('d', sheet, 1.8)), expected, atol=1e-9)


@pytest.mark.parametrize('plane', ['xy', 'xz', 'yz'])
@pytest.mark.parametrize('sheet', list(sheets()))
def test_mirrored_flakes_have_the_same_bond_changes(sheet, plane):
    """The relaxed cell is not exactly hexagonal, but both flakes must keep the same shape."""
    relaxed = sheet.copy()
    relaxed.set_cell(sheet.cell.array @ [[1.004, 0.002, 0], [0.001, 0.997, 0], [0, 0, 1]], scale_atoms=True)
    changes = []
    for mirrored in (False, True):
        sa = StrainAnalysis()
        layers = [sheet.copy(), relaxed.copy()]
        if mirrored:
            for layer in layers:
                sa.mirror(layer, plane)
        sa.prepare_G(*(sa.flake_generator(layer, 2, 2, 1) for layer in layers))
        assert not sa.bonds_formed and not sa.bonds_broken
        changes.append(sorted((*atoms, change) for atoms, change in zip(sa.bond_atoms, sa.bond_diff)))
    if plane == 'xy' or sheet.cell[0, 1] != 0:   # otherwise other bonds lie on the edge of the flake
        np.testing.assert_allclose(changes[1], changes[0], atol=1e-9)


def test_mirror_keeps_the_vectors_of_a_symmetric_cell():
    sheet = graphene(size=(3, 3, 1), vacuum=10)
    for plane in ('xy', 'xz', 'yz'):
        mirrored = sheet.copy()
        StrainAnalysis().mirror(mirrored, plane)
        np.testing.assert_allclose(mirrored.cell.array, sheet.cell.array, atol=1e-12)


def test_mirror_rejects_an_unknown_plane():
    with pytest.raises(ValueError, match='plane must be'):
        StrainAnalysis().mirror(molecule('H2O'), 'zx')


@pytest.mark.parametrize('parts, expected', [
    pytest.param([shifted_water(0), helium(20)], [[0, 1, 2], [3]], id='last'),
    pytest.param([helium(20), shifted_water(0)], [[0], [1, 2, 3]], id='first'),
    pytest.param([shifted_water(0), helium(20), shifted_water(8)],
                 [[0, 1, 2], [4, 5, 6], [3]], id='middle'),
    pytest.param([helium(0), helium(10), helium(20)], [[0], [2], [1]], id='only isolated atoms'),
])
def test_layer_sep_with_isolated_atoms(parts, expected):
    geometry = Atoms()
    for part in parts:
        geometry += part

    layers = layer_sep(geometry)

    assert len(layers) == len(expected)
    for layer, indices in zip(layers, expected):
        assert layer.get_chemical_symbols() == geometry[indices].get_chemical_symbols()
        np.testing.assert_allclose(layer.get_positions(), geometry[indices].get_positions())


def test_layer_sep_periodic_bilayer():
    bilayer = graphene(size=(3, 3, 1), vacuum=0)
    bilayer.positions[:, 2] = 0
    top = bilayer.copy()
    top.translate([0, 0, 3.35])
    bilayer += top
    bilayer.cell[2] = [0, 0, 20]
    bilayer.pbc = True

    layers = layer_sep(bilayer, periodicity=True)

    assert [len(layer) for layer in layers] == [18, 18]
    for layer, z in zip(layers, [0, 3.35]):
        np.testing.assert_allclose(layer.get_positions()[:, 2], z)
        np.testing.assert_allclose(layer.get_cell(), bilayer.get_cell())
        assert layer.pbc.all()
