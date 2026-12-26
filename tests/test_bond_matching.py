import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pytest
from ase import Atoms
from ase.build import graphene

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from optimized_strain_analysis import StrainAnalysis

ZERO = (0, 0, 0)


def rippled_flake():
    """128-atom graphene flake whose bond lengths are not all equal."""
    flake = graphene(size=(8, 8, 1), vacuum=10)
    flake.set_pbc(False)
    flake.set_cell(None)
    flake.positions[:, 0] += 0.05 * np.sin(flake.positions[:, 0])
    flake.positions[:, 1] += 0.05 * np.sin(1.3 * flake.positions[:, 1])
    return flake


def chain(*x, **kwargs):
    return Atoms('C' * len(x), positions=[[v, 0, 0] for v in x], **kwargs)


def prepare(method, orig, opt):
    """Run prepare_G or prepare_COF and return its results without the suffix."""
    sa = StrainAnalysis()
    if method == 'prepare_G':
        sa.prepare_G(orig, opt, 0.0)
        suffix = ''
    else:
        sa.prepare_COF(orig, opt)
        suffix = '_cof'
    names = ['bond_diff', 'bond_length_orig', 'bonds_formed', 'bonds_broken',
             'bond_z_change', 'bondlist_left_coor_x', 'bondlist_right_coor_x']
    return {name: getattr(sa, name + suffix) for name in names}


both = pytest.mark.parametrize('method', ['prepare_G', 'prepare_COF'])


@both
def test_unchanged_bonds(method):
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        r = prepare(method, chain(0, 1.4, 2.9), chain(0, 1.5, 2.9))
    # one entry per bond and direction: 0-1, 1-0, 1-2, 2-1
    assert r['bond_diff'] == pytest.approx([0.1, 0.1, -0.1, -0.1])
    assert r['bond_length_orig'] == pytest.approx([1.4, 1.4, 1.5, 1.5])
    assert r['bondlist_left_coor_x'] == pytest.approx([0, 1.5, 1.5, 2.9])
    assert r['bondlist_right_coor_x'] == pytest.approx([1.5, 0, 2.9, 1.5])
    assert r['bonds_formed'] == r['bonds_broken'] == []


@both
def test_broken_bond_does_not_shift_later_bonds(method):
    with pytest.warns(UserWarning, match=r'0 bond\(s\) formed and 1 bond\(s\) broke'):
        r = prepare(method, chain(0, 1.4, 2.9, 4.5), chain(-1, 1.4, 3.0, 4.5))
    assert r['bonds_broken'] == [(0, 1, ZERO)]
    assert r['bonds_formed'] == []
    assert r['bond_diff'] == pytest.approx([0.1, 0.1, -0.1, -0.1])


@both
def test_formed_bond_is_reported_without_length_change(method):
    with pytest.warns(UserWarning, match=r'1 bond\(s\) formed and 0 bond\(s\) broke'):
        r = prepare(method, chain(-1, 1.4, 2.9), chain(0, 1.4, 3.0))
    assert r['bonds_formed'] == [(0, 1, ZERO)]
    assert r['bonds_broken'] == []
    nan = float('nan')
    assert r['bond_diff'] == pytest.approx([nan, nan, 0.1, 0.1], nan_ok=True)
    assert r['bond_length_orig'] == pytest.approx([nan, nan, 1.5, 1.5], nan_ok=True)
    assert len(r['bond_z_change']) == len(r['bond_diff'])


@both
def test_graphene_atom_moved_out_of_plane(method):
    """Pairing by list position gave 254 wrong values out of 336 here."""
    orig = rippled_flake()
    opt = orig.copy()
    opt.positions[27, 2] += 1.6
    with pytest.warns(UserWarning):
        r = prepare(method, orig, opt)
    assert len(r['bond_diff']) == 336
    assert len(r['bonds_broken']) == 1
    assert 27 in r['bonds_broken'][0][:2]
    # only the two surviving bonds of atom 27 change, in both directions
    diff = np.array(r['bond_diff'])
    assert (np.abs(diff) > 1e-9).sum() == 4


@both
def test_periodic_bond_uses_nearest_image(method):
    cell = dict(cell=[4.5, 10, 10], pbc=[True, False, False])
    r = prepare(method, chain(0, 1.5, 3.0, **cell), chain(0, 1.5, 3.1, **cell))
    # 0-1, 0-2 across the boundary, 1-0, 1-2, 2-0, 2-1
    assert r['bond_diff'] == pytest.approx([0, -0.1, 0, 0.1, -0.1, 0.1])
    assert r['bonds_formed'] == r['bonds_broken'] == []
    lengths = np.subtract(r['bondlist_right_coor_x'], r['bondlist_left_coor_x'])
    assert np.abs(lengths).max() == pytest.approx(1.6)


@both
def test_atom_wrapped_across_the_boundary_keeps_its_bonds(method):
    cell = dict(cell=[4.5, 10, 10], pbc=[True, False, False])
    orig = chain(0.05, 1.5, 3.0, **cell)
    opt = chain(-0.05, 1.5, 3.0, **cell)
    unwrapped = prepare(method, orig, opt)
    opt.wrap()
    assert opt.positions[0, 0] == pytest.approx(4.45)
    wrapped = prepare(method, orig, opt)
    assert wrapped['bonds_formed'] == wrapped['bonds_broken'] == []
    assert sorted(wrapped['bond_diff']) == pytest.approx(sorted(unwrapped['bond_diff']))
    assert max(wrapped['bond_diff']) == pytest.approx(0.1)


@both
def test_same_atom_pair_bonded_through_two_images(method):
    cell = dict(cell=[3.0, 10, 10], pbc=[True, False, False])
    r = prepare(method, chain(0, 1.5, **cell), chain(0, 1.4, **cell))
    # atom 1 bonds to atom 0 on both sides; one bond shrinks, the other grows
    assert sorted(r['bond_diff']) == pytest.approx([-0.1, -0.1, 0.1, 0.1])


def test_different_atom_count_is_rejected():
    with pytest.raises(ValueError, match='same atoms'):
        StrainAnalysis().prepare_G(chain(0, 1.4), chain(0, 1.4, 2.8), 0.0)


def test_maps_can_be_drawn_with_a_formed_bond():
    sa = StrainAnalysis()
    with pytest.warns(UserWarning):
        sa.prepare_G(chain(-1, 1.4, 2.9, 4.4), chain(0, 1.4, 3.0, 4.4), 0.0)
    fig, ax = sa.in_plane(['blue', 'red'], 1)
    fig.canvas.draw()
    lines = ax.collections[0]
    assert lines.get_clim() == pytest.approx((-0.1, 0.1))
    assert lines.get_edgecolor()[0] == pytest.approx([0.6, 0.6, 0.6, 1])
    sa.out_plane(['blue', 'red'])
    plt.close('all')
