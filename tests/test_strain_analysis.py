import multiprocessing
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pytest
from ase import Atoms
from ase.build import graphene, molecule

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
