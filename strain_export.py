"""Save the numbers behind the maps as CSV files, and compare structures in one table."""
import csv
import os

import numpy as np

LAYERS = (('graphene', ''), ('cof', '_cof'))
#quantities of the summary: column name, attribute of StrainAnalysis, one value per bond or atom
QUANTITIES = (('bond_change_angstrom', 'bond_diff', 'bond'),
              ('bond_strain_percent', 'bond_strain', 'bond'),
              ('strain_xx_percent', 'strain_xx', 'atom'),
              ('strain_yy_percent', 'strain_yy', 'atom'),
              ('strain_xy_percent', 'strain_xy', 'atom'))


def _prepared(analysis):
    """The (layer, suffix) pairs that prepare_G or prepare_COF was called for."""
    layers = [(layer, suffix) for layer, suffix in LAYERS
              if getattr(analysis, 'bond_diff' + suffix, None) is not None]
    if not layers:
        raise ValueError('call prepare_G or prepare_COF first')
    return layers


def _bond_vectors(analysis, suffix):
    """Bond vectors in the optimized structure, one row per stored bond."""
    def data(name):
        return np.array(getattr(analysis, name + suffix), dtype=float)
    first = np.array(getattr(analysis, 'bond_atoms' + suffix), dtype=int).reshape(-1, 2)[:, 0]
    return np.column_stack([data('bondlist_right_coor_x') - data('bondlist_left_coor_x'),
                            data('bondlist_right_coor_y') - data('bondlist_left_coor_y'),
                            #bond_z_change is the height of the bond center
                            2 * (data('bond_z_change') - data('z_change')[first])])


def _single_bonds(analysis, suffix):
    """Positions of the bonds to keep, because every bond is stored in both directions."""
    pairs = np.array(getattr(analysis, 'bond_atoms' + suffix), dtype=int).reshape(-1, 2)
    #an atom bonded to its own periodic image: keep the direction with a positive first component
    vectors = np.round(_bond_vectors(analysis, suffix), 6)
    positive = np.array([tuple(vector) > (0, 0, 0) for vector in vectors], dtype=bool)
    return np.flatnonzero((pairs[:, 0] < pairs[:, 1]) | ((pairs[:, 0] == pairs[:, 1]) & positive))


def _bond_rows(analysis, suffix):
    def data(name):
        return getattr(analysis, name + suffix)
    symbols = data('symbols')
    vectors = _bond_vectors(analysis, suffix)
    rows = []
    for b in _single_bonds(analysis, suffix):
        i, j = data('bond_atoms')[b]
        before = data('bond_length_orig')[b]
        rows.append({'atom_1': i, 'atom_2': j, 'element_1': symbols[i], 'element_2': symbols[j],
                     'status': 'formed' if np.isnan(before) else 'kept',
                     'length_before_angstrom': before,
                     'length_after_angstrom': np.linalg.norm(vectors[b]),
                     'bond_change_angstrom': data('bond_diff')[b],
                     'bond_strain_percent': data('bond_strain')[b],
                     'center_x_angstrom': data('bondlist_left_coor_x')[b] + vectors[b][0] / 2,
                     'center_y_angstrom': data('bondlist_left_coor_y')[b] + vectors[b][1] / 2,
                     'center_height_angstrom': data('bond_z_change')[b]})
    original = data('original')
    for i, j, image in data('bonds_broken'):
        vector = original.positions[j] + image @ original.cell.array - original.positions[i]
        rows.append({'atom_1': i, 'atom_2': j, 'element_1': symbols[i], 'element_2': symbols[j],
                     'status': 'broken', 'length_before_angstrom': np.linalg.norm(vector)})
    return rows


def _atom_rows(analysis, suffix):
    def data(name):
        return getattr(analysis, name + suffix)
    before = data('original').positions
    return [{'atom': i, 'element': symbol,
             'x_before_angstrom': before[i][0], 'y_before_angstrom': before[i][1], 'z_before_angstrom': before[i][2],
             'x_after_angstrom': data('str_opt_x')[i], 'y_after_angstrom': data('str_opt_y')[i],
             'z_after_angstrom': data('str_opt_z')[i], 'height_angstrom': data('z_change')[i],
             'strain_xx_percent': data('strain_xx')[i], 'strain_yy_percent': data('strain_yy')[i],
             'strain_xy_percent': data('strain_xy')[i]}
            for i, symbol in enumerate(data('symbols'))]


BOND_COLUMNS = ('atom_1', 'atom_2', 'element_1', 'element_2', 'status', 'length_before_angstrom',
                'length_after_angstrom', 'bond_change_angstrom', 'bond_strain_percent',
                'center_x_angstrom', 'center_y_angstrom', 'center_height_angstrom')
ATOM_COLUMNS = ('atom', 'element', 'x_before_angstrom', 'y_before_angstrom', 'z_before_angstrom',
                'x_after_angstrom', 'y_after_angstrom', 'z_after_angstrom', 'height_angstrom',
                'strain_xx_percent', 'strain_yy_percent', 'strain_xy_percent')
STATISTICS = ('mean', 'mean_abs', 'std', 'min', 'max')
SUMMARY_COLUMNS = ('structure', 'layer', 'atoms', 'bonds_compared', 'bonds_formed', 'bonds_broken',
                   'atoms_with_strain') + tuple(f'{name}_{statistic}' for name, _, _ in QUANTITIES
                                                for statistic in STATISTICS)


def _write(file, columns, rows):
    def cell(value):
        if isinstance(value, (float, np.floating)):
            #an empty cell is a missing value for Excel and Origin, the text nan is not
            return '' if np.isnan(value) else round(float(value), 8)
        return value
    lines = [columns] + [[cell(row.get(column, '')) for column in columns] for row in rows]
    #Excel only recognises names in other scripts, such as Chinese, with a byte order mark
    plain = all(str(value).isascii() for line in lines for value in line)
    with open(file, 'w', newline='', encoding='utf-8' if plain else 'utf-8-sig') as output:
        csv.writer(output).writerows(lines)


def export_data(analysis, name, path='./'):
    """Save the bonds and atoms of every prepared layer as CSV files.

    analysis is a StrainAnalysis object after prepare_G and, or, prepare_COF.
    Writes name_graphene_bonds.csv and name_graphene_atoms.csv, and the same
    for cof, into the existing folder path. Returns the list of files.

    Each bond has one row. Atoms are counted from 0, as in ASE. Values that do
    not exist, such as the strain of a formed bond, are empty cells.
    """
    files = []
    for layer, suffix in _prepared(analysis):
        for kind, columns, rows in (('bonds', BOND_COLUMNS, _bond_rows), ('atoms', ATOM_COLUMNS, _atom_rows)):
            files.append(os.path.join(path, f'{name}_{layer}_{kind}.csv'))
            _write(files[-1], columns, rows(analysis, suffix))
    return files


def summary(analyses, file=None):
    """Compare structures in one table, with one row per structure and layer.

    analyses is a dict {name: StrainAnalysis object}, each after prepare_G and,
    or, prepare_COF. Returns the rows as a list of dicts, and saves them as a
    CSV file if file is given.

    For each quantity the table has the mean, the mean of the absolute values
    (stretched and compressed bonds do not cancel), the standard deviation over
    all bonds or atoms (divided by n), the minimum and the maximum. Each bond
    counts once. Bonds that formed or broke have no length change, so they are
    counted in their own columns and left out of the statistics, and so are
    atoms without a strain tensor.
    """
    if not analyses:
        raise ValueError('analyses must contain at least one structure')
    rows = []
    for name, analysis in analyses.items():
        for layer, suffix in _prepared(analysis):
            single = _single_bonds(analysis, suffix)
            row = {'structure': name, 'layer': layer, 'atoms': len(getattr(analysis, 'symbols' + suffix)),
                   'bonds_formed': len(getattr(analysis, 'bonds_formed' + suffix)),
                   'bonds_broken': len(getattr(analysis, 'bonds_broken' + suffix))}
            for column, attribute, per in QUANTITIES:
                values = np.array(getattr(analysis, attribute + suffix), dtype=float)
                if per == 'bond':
                    values = values[single]
                values = values[~np.isnan(values)]
                row['bonds_compared' if per == 'bond' else 'atoms_with_strain'] = len(values)
                results = ([values.mean(), np.abs(values).mean(), values.std(), values.min(), values.max()]
                           if len(values) else [np.nan] * len(STATISTICS))
                row.update({f'{column}_{statistic}': float(result)
                            for statistic, result in zip(STATISTICS, results)})
            rows.append({column: row[column] for column in SUMMARY_COLUMNS})
    if file is not None:
        _write(file, SUMMARY_COLUMNS, rows)
    return rows
