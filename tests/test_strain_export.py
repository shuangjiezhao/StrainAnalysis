"""CSV export and summary table, checked against values known in advance."""
import csv
import os
import sys
import warnings

import numpy as np
import pytest
from ase import Atoms
from ase.build import graphene

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from strain_analysis import StrainAnalysis, export_data, summary


def read(file):
    with open(file, newline='', encoding='utf-8-sig') as source:
        return list(csv.DictReader(source))


def chain(*x, **options):
    return Atoms('C' * len(x), [[value, 0, 0] for value in x], **options)


def prepared(before, after, method='prepare_G'):
    sa = StrainAnalysis()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        getattr(sa, method)(before, after)
    return sa


def sheet(size=4, periodic=True):
    atoms = graphene(size=(size, size, 1), vacuum=10)
    atoms.pbc = periodic
    return atoms


@pytest.mark.parametrize('method, layer', [('prepare_G', 'graphene'), ('prepare_COF', 'cof')])
def test_statistics_by_hand(method, layer):
    # lengths 1.25, 1.6, 1.5 become 1.5, 1.6, 1.2: changes 0.25, 0, -0.3 and 20, 0, -20 %
    sa = prepared(chain(0, 1.25, 2.85, 4.35), chain(0, 1.5, 3.1, 4.3), method)
    row, = summary({'a': sa})
    assert (row['layer'], row['atoms'], row['bonds_compared']) == (layer, 4, 3)
    expected = {'bond_strain_percent': (0, 40 / 3, np.sqrt(800 / 3), -20, 20),
                'bond_change_angstrom': (-0.05 / 3, 0.55 / 3, np.sqrt(0.1525 / 3 - (0.05 / 3) ** 2), -0.3, 0.25)}
    for name, values in expected.items():
        found = [row[f'{name}_{s}'] for s in ('mean', 'mean_abs', 'std', 'min', 'max')]
        np.testing.assert_allclose(found, values, atol=1e-10)
    # bonds along one line do not define a tensor
    assert row['atoms_with_strain'] == 0
    assert np.isnan(row['strain_xx_percent_mean'])


def test_formed_and_broken_bonds(tmp_path):
    # bond 0-1 is stretched by 10 %, bond 1-2 breaks and bond 2-3 forms
    sa = prepared(chain(0, 1.4, 2.8, 5.8), chain(0, 1.54, 4.3, 5.8))
    row, = summary({'a': sa}, tmp_path / 'summary.csv')
    assert (row['bonds_compared'], row['bonds_formed'], row['bonds_broken']) == (1, 1, 1)
    assert row['bond_strain_percent_mean'] == pytest.approx(10)
    assert row['bond_strain_percent_std'] == pytest.approx(0)

    bonds = read(export_data(sa, 'a', tmp_path)[0])
    found = {(b['atom_1'], b['atom_2']): (b['status'], b['length_before_angstrom'], b['length_after_angstrom'],
                                          b['bond_strain_percent']) for b in bonds}
    assert found == {('0', '1'): ('kept', '1.4', '1.54', '10.0'),
                     ('1', '2'): ('broken', '1.4', '', ''),
                     ('2', '3'): ('formed', '', '1.5', '')}
    # a missing value is an empty cell, never the text nan
    for file in tmp_path.iterdir():
        assert 'nan' not in file.read_text().lower()


def test_no_bond_left_to_compare():
    row, = summary({'a': prepared(chain(0, 1.4), chain(0, 4))})
    assert (row['bonds_compared'], row['bonds_formed'], row['bonds_broken']) == (0, 0, 1)
    assert np.isnan(row['bond_strain_percent_mean'])


def test_broken_bond_across_the_cell_boundary(tmp_path):
    cell = dict(cell=[10, 10, 10], pbc=True)
    sa = prepared(chain(0.5, 9.2, **cell), chain(0.5, 8.0, **cell))
    bond, = read(export_data(sa, 'a', tmp_path)[0])
    assert (bond['status'], bond['length_before_angstrom']) == ('broken', '1.3')


def test_uniform_strain_of_a_periodic_sheet():
    before = sheet()
    after = before.copy()
    after.set_cell(before.cell.array @ np.diag([1.03, 0.99, 1]), scale_atoms=True)
    row, = summary({'a': prepared(before, after)})
    # three bonds for every two atoms
    assert (row['atoms'], row['bonds_compared'], row['atoms_with_strain']) == (32, 48, 32)
    for component, value in (('xx', 3), ('yy', -1), ('xy', 0)):
        assert row[f'strain_{component}_percent_mean'] == pytest.approx(value, abs=1e-8)
        assert row[f'strain_{component}_percent_std'] == pytest.approx(0, abs=1e-8)
    # one bond direction lies along y, the other two are 30 degrees from x
    tilted = 100 * (np.sqrt(0.75 * 1.03 ** 2 + 0.25 * 0.99 ** 2) - 1)
    assert row['bond_strain_percent_min'] == pytest.approx(-1)
    assert row['bond_strain_percent_max'] == pytest.approx(tilted)
    assert row['bond_strain_percent_mean'] == pytest.approx((2 * tilted - 1) / 3)


def test_repeating_the_cell_keeps_the_statistics():
    before = sheet(3)
    after = before.copy()
    after.positions += np.random.default_rng(1).normal(0, 0.03, (len(after), 3))
    small, large = summary({'one': prepared(before, after), 'four': prepared(before * (2, 2, 1), after * (2, 2, 1))})
    assert large['bonds_compared'] == 4 * small['bonds_compared']
    for column in small:
        if column.endswith(('mean', 'mean_abs', 'std', 'min', 'max')):
            assert large[column] == pytest.approx(small[column], abs=1e-9)


def test_bonds_between_images_of_one_atom_count_once():
    # one atom per cell has two bonds per cell, one of them stretched; the diagonals (2.2 A) are no bonds
    before = Atoms('C', cell=[1.4, 1.7, 10], pbc=[True, True, False])
    after = Atoms('C', cell=[1.47, 1.7, 10], pbc=[True, True, False])
    row, = summary({'a': prepared(before, after)})
    assert row['bonds_compared'] == 2
    assert row['bond_strain_percent_mean'] == pytest.approx(2.5)


def test_files_agree_with_the_structure_and_the_table(tmp_path):
    before = sheet(periodic=False)
    after = before.copy()
    after.positions += np.random.default_rng(2).normal(0, 0.03, (len(after), 3))
    sa = prepared(before, after)
    prepared_cof = prepared(before, after, 'prepare_COF')
    row, = summary({'a': sa})
    files = export_data(sa, 'a', tmp_path)
    assert [os.path.basename(f) for f in files] == ['a_graphene_bonds.csv', 'a_graphene_atoms.csv']
    assert [os.path.basename(f) for f in export_data(prepared_cof, 'a', tmp_path)] == ['a_cof_bonds.csv', 'a_cof_atoms.csv']

    bonds, atoms = map(read, files)
    assert len(bonds) == len({(b['atom_1'], b['atom_2']) for b in bonds}) == row['bonds_compared']
    for b in bonds:
        i, j = int(b['atom_1']), int(b['atom_2'])
        assert float(b['length_before_angstrom']) == pytest.approx(before.get_distance(i, j), abs=1e-7)
        assert float(b['length_after_angstrom']) == pytest.approx(after.get_distance(i, j), abs=1e-7)
        center = after.positions[[i, j]].mean(axis=0) - [0, 0, before.positions[:, 2].mean()]
        np.testing.assert_allclose([float(b[f'center_{c}_angstrom']) for c in ('x', 'y', 'height')], center, atol=1e-7)
    strain = np.array([float(b['bond_strain_percent']) for b in bonds])
    assert strain.std() == pytest.approx(row['bond_strain_percent_std'], abs=1e-6)
    for when, structure in (('before', before), ('after', after)):
        found = [[float(a[f'{c}_{when}_angstrom']) for c in 'xyz'] for a in atoms]
        np.testing.assert_allclose(found, structure.positions, atol=1e-7)


def test_table_of_several_structures(tmp_path):
    sa = prepared(sheet(), sheet())
    sa.prepare_COF(sheet(3), sheet(3))
    file = tmp_path / 'summary.csv'
    rows = summary({'first': sa, '石墨烯, 2': prepared(sheet(), sheet())}, file)
    assert [(r['structure'], r['layer']) for r in rows] == [('first', 'graphene'), ('first', 'cof'), ('石墨烯, 2', 'graphene')]
    saved = read(file)
    assert [r['structure'] for r in saved] == ['first', 'first', '石墨烯, 2']
    assert list(saved[0]) == list(rows[0])


def test_wrong_arguments(tmp_path):
    with pytest.raises(ValueError, match='prepare_G or prepare_COF'):
        export_data(StrainAnalysis(), 'a', tmp_path)
    with pytest.raises(ValueError, match='prepare_G or prepare_COF'):
        summary({'a': StrainAnalysis()})
    with pytest.raises(ValueError, match='at least one'):
        summary({})
