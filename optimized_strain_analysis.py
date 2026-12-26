from ase import Atoms
import ase
from ase.data import atomic_numbers
from ase.data.colors import jmol_colors
from ase.geometry.analysis import Analysis
from ase.neighborlist import build_neighbor_list
import matplotlib.pyplot as plt
import numpy as np
from  matplotlib.colors import LinearSegmentedColormap
from  matplotlib.colors import Normalize
from matplotlib.colors import BoundaryNorm
from matplotlib.colors import ListedColormap
from matplotlib.colors import is_color_like
from mpl_toolkits.axes_grid1 import make_axes_locatable
from matplotlib.cm import ScalarMappable
from ase import build
from scipy.spatial import cKDTree
from scipy.spatial import Delaunay
import matplotlib.ticker as ticker
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from matplotlib.patheffects import withStroke
import warnings

#blue for negative, grey for zero, red for positive; also distinct for color-blind readers
DIVERGING = ('#1757ac','0.8','#c8102e')
#the same order for fixed ranges, with more hues: steps of DIVERGING look too similar to
#read off a range. All seven can be told apart, also by color-blind readers
RANGES = ('#1b2f7d','#2370cd','#35b4e8','0.8','#f2a600','#e8590c','#8f0f24')

#colors and ranges of the published figures (Small 2026, e73525, Figure 4)
PAPER_GRADIENT = ('red','cyan','blue')
DISTANCE_COLORS = ('#2166ac','#d1e5f0','orange','#d6604d','#b2182b')
DISTANCE_RANGES = (3,3.48,4,6,6.52,7)

class StrainAnalysis:
    def __init__(self):
        self.bond_z_change = None
        self.bondlist_left_coor_x = None
        self.bondlist_right_coor_x = None
        self.bondlist_left_coor_y = None
        self.bondlist_right_coor_y = None
        self.str_opt_x = None
        self.str_opt_y = None
        self.bond_diff = None
        #percent change of each entry in bond_diff (nan for formed bonds)
        self.bond_strain = None
        self.bond_strain_cof = None
        self.z_change = None
        #bonds present on only one side, as (i, j, (a, b, c)) with i <= j
        self.bonds_formed = None
        self.bonds_broken = None
        self.bonds_formed_cof = None
        self.bonds_broken_cof = None
        #original length of each entry in bond_diff (nan for formed bonds)
        self.bond_length_orig = None
        self.bond_length_orig_cof = None
        #strain of each atom in percent (nan where the bonds do not define it)
        self.strain_xx = None
        self.strain_yy = None
        self.strain_xy = None
        self.strain_xx_cof = None
        self.strain_yy_cof = None
        self.strain_xy_cof = None
        #True if align_structures found the layers in reversed order
        self.flipped = None
        #mean original z of the prepared layers
        self.mean_height = None
        self.mean_height_cof = None

    @staticmethod
    def percent_strain(before, after):
        """Percent change of each bond length: (after - before) / before * 100."""
        before = np.asarray(before, dtype=float)
        after = np.asarray(after, dtype=float)
        return (after - before) / before * 100

    @staticmethod
    def strain_tensor(atoms, before, after, n_atoms):
        """In-plane strain of each atom, fitted to the bonds around it.

        atoms holds the index of the atom each bond starts from, before and
        after the bond vectors in the two structures (nan if the bond is
        missing on one side). Returns (xx, yy, xy) in percent. xy is the tensor
        shear, half of the engineering shear angle.

        Rotating or tilting the layer gives no strain. Atoms whose bonds do not
        span the xy plane (one bond, or bonds along one line) get nan.
        """
        atoms = np.asarray(atoms, dtype=int)
        before = np.asarray(before, dtype=float).reshape(-1, 3)
        after = np.asarray(after, dtype=float).reshape(-1, 3)
        matched = ~np.isnan(before + after).any(axis=1)
        atoms, before, after = atoms[matched], before[matched], after[matched]
        flat = before[:, :2]

        #sums over the bonds of each atom
        moment = np.zeros((n_atoms, 2, 2))
        sum_before = np.zeros((n_atoms, 3, 2))
        sum_after = np.zeros((n_atoms, 3, 2))
        np.add.at(moment, atoms, flat[:, :, None] * flat[:, None, :])
        np.add.at(sum_before, atoms, before[:, :, None] * flat[:, None, :])
        np.add.at(sum_after, atoms, after[:, :, None] * flat[:, None, :])

        #bonds within about 10 degrees of one line are too close to fit
        spread = np.linalg.eigvalsh(moment)
        fitted = spread[:, 0] > 0.01 * spread[:, 1]
        inverse = np.linalg.inv(moment[fitted])

        #least-squares maps from the xy plane onto the two surfaces
        map_before = sum_before[fitted] @ inverse
        map_after = sum_after[fitted] @ inverse

        def sqrt(matrices):
            values, axes = np.linalg.eigh(matrices)
            values = np.sqrt(np.clip(values, 0, None))
            return (axes * values[:, None, :]) @ axes.transpose(0, 2, 1)

        #right stretch relative to the original surface, which may be tilted
        unstretch = np.linalg.inv(sqrt(map_before.transpose(0, 2, 1) @ map_before))
        deformation = map_after @ unstretch
        stretch = sqrt(deformation.transpose(0, 2, 1) @ deformation)

        strain = np.full((n_atoms, 2, 2), np.nan)
        strain[fitted] = (stretch - np.eye(2)) * 100
        return strain[:, 0, 0], strain[:, 1, 1], strain[:, 0, 1]

    def d_interlayer(self,layer1,layer2):
        coor_1 = [i[2] for i in layer1.get_positions()]
        coor_2 = [i[2] for i in layer2.get_positions()]
        interlayer_d = abs(np.mean(coor_1)-np.mean(coor_2))
        return interlayer_d
    @staticmethod
    def _repeated(other,flat,margin=5):
        """Positions of the layer other, repeated until it reaches margin Å beyond the points flat."""
        points = other.get_positions()
        if not other.get_pbc()[:2].all():
            return points
        cell = np.array(other.get_cell())[:2]
        to_cells = np.linalg.inv(cell[:,:2])
        margin = margin*np.linalg.norm(to_cells,axis=0)
        low = np.floor((flat@to_cells).min(axis=0)-(points[:,:2]@to_cells).max(axis=0)-margin).astype(int)
        high = np.ceil((flat@to_cells).max(axis=0)-(points[:,:2]@to_cells).min(axis=0)+margin).astype(int)
        shifts = np.stack(np.meshgrid(*(np.arange(l,h+1) for l,h in zip(low,high))),axis=-1).reshape(-1,2)
        return (points[None]+(shifts@cell)[:,None]).reshape(-1,3)

    def interlayer_distance(self,other,layer='graphene',method='sheet'):
        """Distance in Å between a prepared layer and the layer other, for each atom of the flake.

        other is the second layer of the same optimized structure, from
        layer_sep, for example the other graphene of a graphene/COF/graphene
        stack.

        method='sheet' (default) gives the vertical distance to the other layer
        itself, interpolated between its atoms at the x and y of the atom. On a
        slope the shortest distance is a little smaller. Atoms with nothing
        opposite, such as graphene below the pores of a COF, get nan. If other is
        not periodic, this also holds for atoms beyond its edge.

        method='midplane' is the definition used in the published figures: twice
        the height of the atom above or below the plane halfway between the mean
        heights of the two layers. It gives the same result where the two layers
        are mirror images of each other. Elsewhere it is off by
        abs(z_top + z_bottom - 2 * midplane), for example if one layer bends more
        than the other or if the whole stack is tilted.
        """
        if method not in ('midplane','sheet'):
            raise ValueError(f"method must be 'sheet' or 'midplane', got {method!r}")
        data = self._layer(layer)
        flat = np.column_stack([data('str_opt_x'),data('str_opt_y')])
        z = np.array(data('str_opt_z'))
        points = self._repeated(other,flat)

        distance = np.full(len(flat),np.nan)
        if len(points) >= 3:
            mesh = Delaunay(points[:,:2])
            found = mesh.find_simplex(flat)
            corners = points[mesh.simplices[found]]
            #a ring of the sheet has short triangles, a pore has long ones
            longest = np.linalg.norm(corners[:,:,:2]-np.roll(corners[:,:,:2],1,axis=1),axis=2).max(axis=1)
            covered = (found >= 0) & (longest < 3.5)
            first = np.einsum('nij,nj->ni',mesh.transform[found,:2],flat-mesh.transform[found,2])
            weights = np.column_stack([first,1-first.sum(axis=1)])
            height = (weights*corners[:,:,2]).sum(axis=1)
            distance[covered] = np.abs(height-z)[covered]
        if method == 'sheet':
            return distance

        if np.isnan(distance).mean() > 0.2:
            raise ValueError('the other layer has pores or does not cover the flake, so there is no midplane '
                             "between two full sheets. Use method='sheet' for the distance to such a layer.")
        midplane = (z.mean()+other.get_positions()[:,2].mean())/2
        return 2*np.abs(z-midplane)

    def sliding(self,other,layer='graphene',cutoff=0.71):
        """In-plane distance in Å from each atom of a prepared layer to the closest atom of other.

        It shows how far two graphene sheets have moved sideways from perfect
        stacking. Heights are ignored and periodic images are included. Atoms
        without a partner within cutoff get nan, such as every second atom in
        AB stacking. cutoff is half a bond length by default. If the sheets have
        moved further, the closest atom is another one than before, so larger
        movements cannot be measured in this way.
        """
        data = self._layer(layer)
        flat = np.column_stack([data('str_opt_x'),data('str_opt_y')])
        distance = cKDTree(self._repeated(other,flat)[:,:2]).query(flat)[0]
        return np.where(distance <= cutoff,distance,np.nan)

    @staticmethod
    def lattice_change(original,optimized):
        """Change of the in-plane cell, as {'a': ..., 'b': ..., 'gamma': ...} in percent of original."""
        before,after = (structure.cell.cellpar()[[0,1,5]] for structure in (original,optimized))
        return dict(zip(('a','b','gamma'),((after-before)/before*100).tolist()))

    def d_vacuum(self,layer):
        """Mean height of the layer above z = 0, negative for a layer below it."""
        return np.mean(layer.get_positions()[:,2])

    @staticmethod
    def _same_atom_order(original,optimized):
        """Return a copy of optimized whose elements are in the order of original.

        Programs that group atoms by element usually keep the order within each
        element, so the n-th carbon atom is taken to be the same in both files.
        """
        before,after = original.get_atomic_numbers(),optimized.get_atomic_numbers()
        if not np.array_equal(np.sort(before),np.sort(after)):
            raise ValueError('original and optimized must contain the same atoms, got '
                             f'{original.get_chemical_formula()} and {optimized.get_chemical_formula()}')
        if np.array_equal(before,after):
            return optimized.copy()
        order = np.empty(len(before),dtype=int)
        order[np.argsort(before,kind='stable')] = np.argsort(after,kind='stable')
        return optimized[order]

    @staticmethod
    def _orientations(cell_orig,cell_opt):
        """Yield every way to turn cell_opt so that it fits onto cell_orig.

        Each one is (turned upside down, new cell, rotation), where the rotation
        may contain a mirror and is applied as positions @ rotation. The file as
        it is comes first, then the simplest changes.
        """
        if np.abs(np.concatenate([cell_orig[:2,2],cell_opt[:2,2]])).max() > 1e-3:
            raise ValueError('the a and b axes of both structures must lie in the xy plane')
        flat_orig,flat_opt = cell_orig[:2,:2],cell_opt[:2,:2]
        if min(abs(np.linalg.det(flat_orig)),abs(np.linalg.det(flat_opt))) < 1e-6:
            raise ValueError('both structures need a periodic cell')

        in_plane = []
        #other choices of a and b that describe the same lattice
        for entries in np.ndindex(5,5,5,5):
            choice = np.reshape(entries,(2,2))-2
            if abs(choice[0,0]*choice[1,1]-choice[0,1]*choice[1,0]) != 1:
                continue
            axes = choice@flat_opt
            u,_,vt = np.linalg.svd(axes.T@flat_orig)
            turn = u@vt
            #a slightly sheared cell is not a rotated one
            if np.abs(turn-np.rint(turn)).max() < 0.05:
                turn = np.rint(turn)
            #allow the cell to relax by 10 percent
            if np.linalg.norm(axes@turn-flat_orig) < 0.1*np.linalg.norm(flat_orig):
                in_plane.append((np.linalg.norm(turn-np.eye(2)),np.abs(choice).sum(),len(in_plane),choice,turn))
        in_plane.sort(key=lambda option: option[:3])

        for z_sign in (1,-1):
            for _,_,_,choice,turn in in_plane:
                rotation = np.zeros((3,3))
                rotation[:2,:2] = turn
                rotation[2,2] = z_sign
                cell = cell_opt@rotation
                cell[:2] = choice@cell[:2]
                #let c point to the same side as before
                if cell[2,2]*cell_orig[2,2] < 0:
                    cell[2] *= -1
                yield z_sign < 0,cell,rotation

    @staticmethod
    def _join_stack(structure):
        """Return a copy in which the vacuum is not in the middle of the stack.

        The vacuum is the widest gap between atoms along z. If the cell boundary
        cuts through the stack instead, the part above the vacuum is moved down
        by one cell.
        """
        structure = structure.copy()
        cell_height = abs(structure.get_cell()[2,2])
        if not structure.get_pbc()[2] or cell_height < 1e-6 or len(structure) == 0:
            return structure
        height = structure.positions[:,2]/structure.get_cell()[2,2]
        wrapped = height % 1
        levels = np.sort(wrapped)
        gaps = np.append(np.diff(levels),levels[0]+1-levels[-1])
        widest = np.argmax(gaps)
        if gaps[widest]*cell_height < 6:
            warnings.warn(f'no vacuum found along z (the widest gap is {gaps[widest]*cell_height:.1f} Å). '
                          'The order of the layers is taken as it is in the original file.',stacklevel=3)
            return structure
        joined = np.where(wrapped > levels[widest],wrapped-1,wrapped)
        cells = np.rint(joined-height)
        #leave a stack in place that is already in one piece
        structure.positions += (cells-cells[0])[:,None]*structure.get_cell()[2]
        return structure

    def _points_up(self,original,graphene,cof):
        """Return True if the COF is above the graphene, False if it is below.

        graphene and cof are positions in the list returned by layer_sep, or
        None to find the layers by their atoms and bonds.
        """
        layers = self.layer_sep(original,True)
        if len(layers) == 1 and graphene is None and cof is None:
            return True #nothing to compare with, align_structures keeps the file as it is
        heights = [self.d_vacuum(layer) for layer in layers]

        def is_graphene(layer):
            neighbors = [len(bonded) for bonded in Analysis(layer).all_bonds[0]]
            return set(layer.symbols) == {'C'} and np.mean(np.array(neighbors) == 3) > 0.9
        sheets = [is_graphene(layer) for layer in layers]
        graphenes = [n for n,sheet in enumerate(sheets) if sheet] if graphene is None else [graphene]
        cofs = ([n for n,sheet in enumerate(sheets) if not sheet and 'C' in layers[n].symbols and n != graphene]
                if cof is None else [cof])

        steps = [heights[c]-heights[g] for g in graphenes for c in cofs if c != g]
        if steps and min(steps) > 0:
            return True
        if steps and max(steps) < 0:
            return False
        found = ', '.join(f'{n}: {layer.get_chemical_formula()} at z = {height:.1f} Å'
                          for n,(layer,height) in enumerate(zip(layers,heights)))
        raise ValueError('cannot tell which side of the graphene the COF is on, so up and down are not '
                         'defined. Name the two layers, for example align_structures(original, optimized, '
                         f'graphene=0, cof=1). Layers in the original structure: {found}')

    def align_structures(self,original,optimized,graphene=None,cof=None):
        """Return copies of both structures in which up means from the graphene to the COF.

        Use it on the complete structures, before layer_sep. The order in which
        the layers were saved then does not matter: the COF is always above the
        graphene, so a positive height has the same meaning for every structure.

        First, optimized is turned like original if it was saved upside down.
        This works for a mirrored z axis and for a structure rotated by 180
        degrees, and also undoes in-plane rotations, shifts of the whole
        structure by more than 1 Å, atoms wrapped to the other side of the cell,
        and atoms grouped by element. Apart from that, the atom order must be
        the same. The attribute flipped tells whether the two files had their
        layers in opposite order. After a flip or a shift, atoms that were held
        fixed during relaxation are put back to their original place, or the
        center of mass if there are none.

        Then both are mirrored along z if the COF is below the graphene.
        Graphene is recognised as a sheet of carbon atoms with three bonds each,
        the COF as any other layer that contains carbon. If that does not fit,
        pass graphene and cof, the numbers of the two layers in
        layer_sep(original, True). Other layers can be named in the same way.
        """
        original = self._join_stack(original)
        up = self._points_up(original,graphene,cof)
        optimized = self._align_to(original,optimized)
        if not up:
            middle = (original.positions[:,2].min()+original.positions[:,2].max())/2
            for structure in (original,optimized):
                cell = np.array(structure.get_cell())*[1,1,-1]
                cell[2] *= -1
                structure.set_cell(cell)
                structure.positions[:,2] = 2*middle-structure.positions[:,2]
        return original,optimized

    def _align_to(self,original,optimized):
        """Return a copy of optimized in the orientation and place of original."""
        aligned = self._same_atom_order(original,optimized)
        cell_orig = np.array(original.get_cell())
        positions = original.get_positions()
        periodic = original.get_pbc() & optimized.get_pbc()
        periodic[:2] = True #layers repeat in plane, even if the file does not say so
        fractions = positions[:,:2]@np.linalg.inv(cell_orig[:2,:2])

        options = []
        for flipped,cell,rotation in self._orientations(cell_orig,np.array(aligned.get_cell())):
            #where the atoms would be if only the size of the cell had changed
            expected = np.column_stack([fractions@cell[:2,:2],positions[:,2]])
            moved = aligned.get_positions()@rotation-expected
            lattice = cell if abs(cell[2,2]) > 1e-6 else np.vstack([cell[:2],[0,0,1]])
            repeat = periodic & (np.abs(cell).sum(axis=1) > 1e-6)
            def nearest_image(vectors):
                return vectors-(np.rint(vectors@np.linalg.inv(lattice))*repeat)@lattice
            moved = nearest_image(moved-moved[0])+nearest_image(moved[0])
            middle = np.median(moved,axis=0)
            moved = nearest_image(moved-middle)+nearest_image(middle)
            misfit = np.sqrt(((moved-moved.mean(axis=0))**2).sum(axis=1).mean())
            options.append((misfit,flipped,cell,rotation,expected,moved))
        if not options:
            raise ValueError('the in-plane cells of the two structures do not match')

        best = min(option[0] for option in options)
        if best > 1.5:
            raise ValueError('the atoms of the two structures could not be paired in any orientation '
                             f'(they differ by {best:.1f} Å on average). Both files must list the same '
                             'atoms in the same order.')
        #keep the simplest orientation unless another one is clearly better
        possible = [option for option in options if option[0] <= 1.5*best+0.1]
        if len({option[1] for option in possible}) > 1:
            warnings.warn('cannot tell whether the structure was turned upside down, because it is '
                          'too flat or too symmetric. It is assumed that it was not.',stacklevel=3)
        _,self.flipped,cell,rotation,expected,moved = possible[0]

        #atoms held fixed during relaxation have all moved by the same vector
        same = cKDTree(moved).query_ball_point(moved,1e-3,return_length=True)
        if same.max() >= max(3,0.05*len(moved)):
            shift = moved[np.argmax(same)]
        else:
            shift = np.average(moved,axis=0,weights=original.get_masses())
        turned = not np.array_equal(rotation,np.eye(3))
        if turned or np.linalg.norm(shift) > 1:
            moved = moved-shift
        aligned.set_cell(cell)
        aligned.positions = expected+moved
        return aligned

    def layer_sep(self,geometry,peoridicity): #geometry is Atoms object from ase
        bond_list = Analysis(geometry).all_bonds[0]
        collection = []
        unassigned = set(range(len(geometry)))
        start = 0
        while unassigned:
            #collect every atom connected to start through bonds;
            #an atom without bonds forms a layer of its own
            unassigned.remove(start)
            single_layer = [start]
            to_visit = [start]
            while to_visit:
                for atom in bond_list[to_visit.pop()]:
                    if atom in unassigned:
                        unassigned.remove(atom)
                        single_layer.append(atom)
                        to_visit.append(atom)

            output = [geometry[ind] for ind in sorted(single_layer)]
            if peoridicity == True:
                output_atoms = Atoms(output,pbc = True)
                output_atoms.set_cell(geometry.get_cell())
                self._join_across_z(output_atoms)
            else:
                output_atoms = Atoms(output)
            collection.append(output_atoms)

            #the first layer contains atom 0, each following layer
            #contains the last atom which is not assigned yet
            if unassigned:
                start = max(unassigned)
        return collection
    
    @staticmethod
    def _join_across_z(layer):
        """Join a layer that the cell boundary splits into a bottom and a top part.

        A sheet at z = 0 has some atoms at the top of the cell once a program
        has wrapped them. Those atoms are moved down by one cell. Only layers
        thinner than half the cell are changed, others may really be that thick.
        """
        height = layer.get_scaled_positions(wrap=False)[:,2]
        if np.ptp(height) <= 0.5:
            return
        wrapped = height % 1
        levels = np.sort(wrapped)
        gaps = np.diff(levels)
        widest = np.argmax(gaps)
        if gaps[widest] <= 0.5:
            return
        joined = np.where(wrapped > levels[widest],wrapped-1,wrapped)
        layer.positions += np.rint(joined-height)[:,None]*layer.get_cell()[2]

    @staticmethod
    def _cells_crossed(str_orig,str_opt):
        """Number of cells (a, b, c) each atom of str_opt was wrapped by.

        Counted relative to the first atom, so that a rigid translation does
        not matter. Zero along axes that are not periodic in both structures.
        """
        periodic = str_orig.get_pbc() & str_opt.get_pbc()
        if not periodic.any() or len(str_opt) == 0:
            return np.zeros((len(str_opt),3),dtype=int)
        shift = (str_opt.get_scaled_positions(wrap=False)
                 -str_orig.get_scaled_positions(wrap=False))
        return np.rint((shift-shift[0])*periodic).astype(int)

    def flake_generator(self,geometry,x,y,z,reference=None):
        """Repeat a periodic layer x, y and z times and return it as a finite flake.

        For a relaxed layer, pass the original layer as reference. Atoms that
        were moved to the opposite side of the cell are then put back next to
        their original position, so that both flakes have the same shape.
        """
        if reference is not None:
            if len(reference) != len(geometry):
                raise ValueError('geometry and reference must contain the same atoms in the same order, '
                                 f'got {len(geometry)} and {len(reference)} atoms')
            geometry = geometry.copy()
            geometry.positions -= self._cells_crossed(reference,geometry)@geometry.get_cell()
            #then move the whole layer to the periodic image closest to reference
            if len(geometry) > 0:
                periodic = geometry.get_pbc() & reference.get_pbc()
                drift = (geometry.get_scaled_positions(wrap=False)
                         -reference.get_scaled_positions(wrap=False)).mean(axis=0)
                geometry.positions -= np.rint(drift*periodic)@geometry.get_cell()
        #Atoms.center(geometry)
        P = np.zeros([3,3])
        P[0][0] = x
        P[1][1] = y
        P[2][2] = z
        supercell = ase.build.make_supercell(geometry,P,wrap=False)
        supercell.set_pbc(False)
        supercell.set_cell(None)
        return supercell
    
    def mirror(self,geometry,plane):
        """Mirror geometry in place through its center, at the plane 'xy', 'xz' or 'yz'.

        The cell is mirrored as well, because the mirrored atoms repeat with the
        mirrored cell. Where that describes the lattice in nearly the same way
        as before, such as for graphene with a along x, the cell vectors keep
        their directions.
        """
        axes = {'xy': 2, 'xz': 1, 'yz': 0}
        if plane not in axes:
            raise ValueError(f"plane must be 'xy', 'xz' or 'yz', got {plane!r}")
        axis = axes[plane]
        geometry.positions[:,axis] = 2*geometry.positions[:,axis].mean()-geometry.positions[:,axis]

        cell = np.array(geometry.get_cell().complete())
        mirrored = cell.copy()
        mirrored[:,axis] *= -1
        #the mirrored cell vectors, counted in the old ones
        steps = mirrored@np.linalg.inv(cell)
        whole = np.rint(steps)
        if np.abs(steps-whole).max() < 0.1 and abs(round(np.linalg.det(whole))) == 1:
            mirrored = np.linalg.inv(whole)@mirrored
        #directions without a cell vector stay without one
        mirrored[~np.array(geometry.get_cell()).any(axis=1)] = 0
        geometry.set_cell(mirrored)

    def _bonds(self,geometry,wraps):
        """Return {(i, j, image): bond vector} for all bonds, in both directions.

        image is the periodic cell offset (a, b, c) of atom j. wraps holds the
        number of cells each atom was wrapped by, so that a bond keeps its key
        when one of its atoms crosses a cell boundary during relaxation.
        """
        neighbors = build_neighbor_list(geometry,self_interaction=False,bothways=True)
        positions = geometry.get_positions()
        cell = geometry.get_cell()
        bonds = {}
        for i in range(len(geometry)):
            indices,offsets = neighbors.get_neighbors(i)
            vectors = positions[indices]+offsets@cell-positions[i]
            images = offsets+wraps[indices]-wraps[i]
            for j,image,vector in zip(indices,images,vectors):
                bonds[(i,int(j),tuple(int(n) for n in image))] = vector
        return dict(sorted(bonds.items()))

    def _match_bonds(self,str_orig,str_opt):
        """Pair the bonds of two structures by atom pair and periodic image.

        Atom i must be the same atom in both structures. Returns
        (bonds, vectors, vectors_orig, length_orig, bond_diff, formed, broken).
        The first five have one entry per bond of str_opt and direction;
        vectors_orig, length_orig and bond_diff are nan for bonds that do not
        exist in str_orig. formed and broken list each one-sided bond once.
        """
        if len(str_orig) != len(str_opt):
            raise ValueError('str_orig and str_opt must contain the same atoms in the same order, '
                             f'got {len(str_orig)} and {len(str_opt)} atoms')
        wraps = self._cells_crossed(str_orig,str_opt)

        orig = self._bonds(str_orig,np.zeros_like(wraps))
        opt = self._bonds(str_opt,wraps)
        vectors_orig = [orig.get(b,np.full(3,np.nan)) for b in opt]
        length_orig = [float(np.linalg.norm(v)) for v in vectors_orig]
        bond_diff = [float(np.linalg.norm(v))-l for v,l in zip(opt.values(),length_orig)]

        def one_sided(bonds,others):
            #each bond is stored as (i, j, image) and (j, i, -image); keep one
            return [(i,j,image) for i,j,image in bonds
                    if (i,j,image) not in others
                    and (i,image) <= (j,tuple(-n for n in image))]
        formed = one_sided(opt,orig)
        broken = one_sided(orig,opt)
        if formed or broken:
            warnings.warn(f'{len(formed)} bond(s) formed and {len(broken)} bond(s) broke between the '
                          'two structures; they have no length change. See the bonds_formed and '
                          'bonds_broken attributes (bonds_formed_cof and bonds_broken_cof for a COF). '
                          'If atoms only crossed a cell boundary, pass the original layer as reference '
                          'to flake_generator.',
                          stacklevel=4)
        return list(opt),list(opt.values()),vectors_orig,length_orig,bond_diff,formed,broken

    def _prepare(self,str_orig,str_opt,reference_d,suffix):
        """Compare two flakes and store the results as attributes ending in suffix.

        str_orig and str_opt are Atoms objects. Heights are measured from reference_d.
        """
        bonds,vectors,vectors_orig,length_orig,bond_diff,formed,broken = self._match_bonds(str_orig,str_opt)
        x,y,z = (list(column) for column in str_opt.get_positions().T)
        #the right end of a bond is the bonded periodic image of atom j
        ends = [(i,x[i]+v[0],y[i]+v[1],z[i]+v[2]) for (i,j,image),v in zip(bonds,vectors)]
        length_opt = [np.linalg.norm(v) for v in vectors]
        strain_xx,strain_yy,strain_xy = self.strain_tensor([i for i,_,_ in bonds],vectors_orig,vectors,len(str_opt))

        results = {
            'original': str_orig.copy(),
            'str_opt_x': x,
            'str_opt_y': y,
            'str_opt_z': z,
            'z_change': [height-reference_d for height in z],
            'bondlist_left_coor_x': [x[i] for i,_,_,_ in ends],
            'bondlist_left_coor_y': [y[i] for i,_,_,_ in ends],
            'bondlist_right_coor_x': [right_x for _,right_x,_,_ in ends],
            'bondlist_right_coor_y': [right_y for _,_,right_y,_ in ends],
            #height of the bond center
            'bond_z_change': [(z[i]+right_z)/2-reference_d for i,_,_,right_z in ends],
            'bond_length_orig': length_orig,
            'bond_diff': bond_diff,
            'bond_strain': list(self.percent_strain(length_orig,length_opt)),
            'bond_atoms': [(i,j) for i,j,_ in bonds],
            'symbols': str_opt.get_chemical_symbols(),
            'strain_xx': list(strain_xx),
            'strain_yy': list(strain_yy),
            'strain_xy': list(strain_xy),
            'bonds_formed': formed,
            'bonds_broken': broken,
            'mean_height': self.d_vacuum(str_orig),
        }
        for name,value in results.items():
            setattr(self,name+suffix,value)

    def prepare_G(self,str_orig,str_opt,refernece_d=None):
        """Prepare graphene flakes for plotting, with heights measured from refernece_d.

        By default, heights are measured from the mean height of str_orig.
        """
        if refernece_d is None:
            refernece_d = self.d_vacuum(str_orig)
        self._prepare(str_orig,str_opt,refernece_d,'')

    def prepare_COF(self,str_orig,str_opt):
        """Prepare COF flakes for plotting, with heights measured from the mean height of str_opt."""
        self._prepare(str_orig,str_opt,np.average(str_opt.get_positions()[:,2]),'_cof')
        if self.mean_height is not None and self.mean_height_cof < self.mean_height:
            warnings.warn('the COF is below the graphene, so positive heights point away from the COF. '
                          'Call align_structures on the complete structures first to give up and down '
                          'the same meaning for every structure.',stacklevel=2)

    def _layer(self,layer):
        """Return a function that reads the stored results of 'graphene' or 'cof'."""
        layers = {'graphene': ('','prepare_G'), 'cof': ('_cof','prepare_COF')}
        if str(layer).lower() not in layers:
            raise ValueError(f"layer must be 'graphene' or 'cof', got {layer!r}")
        suffix,prepare = layers[str(layer).lower()]
        if getattr(self,'bond_diff'+suffix,None) is None:
            raise ValueError(f'call {prepare} before drawing the {layer} layer')
        return lambda name: getattr(self,name+suffix)

    @staticmethod
    def _largest(values):
        """Largest absolute value, for a color scale centered on zero; 1 if there is none."""
        values = np.abs(np.asarray(values, dtype=float))
        values = values[~np.isnan(values)]
        largest = values.max() if len(values) else 0
        return float(largest) if largest > 1e-6 else 1.0 # no change beyond rounding errors

    @staticmethod
    def _extend(values, vmin, vmax):
        """Which ends of the colorbar get an arrow, because values lie beyond them."""
        values = np.asarray(values, dtype=float)
        margin = 1e-9 * max(abs(vmin), abs(vmax))
        below, above = np.any(values < vmin - margin), np.any(values > vmax + margin)
        return {(True, True): 'both', (True, False): 'min', (False, True): 'max'}.get((bool(below), bool(above)), 'neither')

    @staticmethod
    def _round_ranges(count, limit):
        """Boundaries of count equal ranges around zero that reach limit, with a round width."""
        width = 2 * limit / count
        power = 10.0 ** np.floor(np.log10(width))
        steps = np.array([1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10])
        width = steps[steps >= width / power * (1 - 1e-9)][0] * power
        return (np.arange(count + 1) - count / 2) * width

    @staticmethod
    def _range_colors(bounds, color):
        """One color for each range between bounds.

        If color lists as many colors as there are ranges, they are used as they
        are. Otherwise the colors (RANGES for None) are spread over the ranges,
        with the middle color at zero and equal steps up and down, so that the
        two directions never share a color.
        """
        if color is not None and len(color) == len(bounds) - 1:
            return list(color)
        below, above = np.sum(bounds[1:] <= 0), np.sum(bounds[:-1] >= 0)
        #0 for the range around zero, then 1, 2, ... upwards and -1, -2, ... downwards
        around = len(bounds) - 1 - below - above
        step = np.arange(len(bounds) - 1) - below
        if not around:
            step = np.where(step >= 0, step + 1, step)
        return LinearSegmentedColormap.from_list('rgba', list(RANGES if color is None else color), N=257)(0.5 + step / (2 * max(below, above, 1)))

    @staticmethod
    def _color_list(color):
        """Colors as a list, also for the name of a matplotlib colormap such as 'RdBu_r'."""
        if isinstance(color, str):
            return list(plt.get_cmap(color)(np.linspace(0, 1, 257)))
        return list(color)

    @staticmethod
    def _boundaries(ranges):
        """Boundaries of the ranges as an array, checked."""
        bounds = np.array(ranges, dtype=float)
        if bounds.ndim != 1 or len(bounds) < 2 or not np.isfinite(bounds).all() or np.any(np.diff(bounds) <= 0):
            raise ValueError(f'ranges must be a number, or a list of boundaries from low to high, got {ranges!r}')
        return bounds

    @staticmethod
    def _color_scale(values, color, mode, ranges, limit, vmin=None, vmax=None, weights=None, gradient_range=None):
        """Colors of a map: (cmap, norm, options of its colorbar).

        mode is 'gradient' or 'ranges'; None means 'ranges' if ranges is given
        without weights. A gradient runs from vmin to vmax, or from -limit to
        limit without them.

        Two options stretch a gradient. gradient_range=(low, high) changes the
        color only between low and high. ranges with weights gives each range
        its share of the gradient, by default the same share.
        """
        if mode is None:
            mode = 'gradient' if ranges is None or weights is not None else 'ranges'
        if mode not in ('gradient', 'ranges'):
            raise ValueError(f"mode must be 'gradient' or 'ranges', got {mode!r}")
        if limit is not None and not (np.isfinite(limit) and limit > 0):
            raise ValueError(f'limit must be a positive number, got {limit!r}')
        if limit is not None and (vmin is not None or vmax is not None):
            raise ValueError('give either limit or vmin and vmax, not both')
        if limit is not None and np.ndim(ranges) > 0:
            raise ValueError('limit has no effect when ranges lists the boundaries; leave one of them out')
        if color is not None:
            color = StrainAnalysis._color_list(color)
        boundary_ticks = ticker.FuncFormatter(lambda value, _: f'{value:.4g}'.replace('-', '\u2212'))

        if mode == 'gradient':
            color = list(DIVERGING) if color is None else color
            if gradient_range is not None and (ranges is not None or weights is not None):
                raise ValueError('give either gradient_range or ranges with weights, not both')
            if weights is not None and ranges is None:
                raise ValueError('weights needs ranges, the boundaries between which each weight holds')
            colorbar = {}
            #values and the position of their color in the gradient, from 0 to 1
            stretch = None
            if ranges is not None:
                if np.ndim(ranges) == 0:
                    raise ValueError("a gradient needs the boundaries as a list in ranges, not their number")
                if vmin is not None or vmax is not None:
                    raise ValueError('ranges already sets both ends of the scale; leave out vmin and vmax')
                bounds = StrainAnalysis._boundaries(ranges)
                weights = np.ones(len(bounds) - 1) if weights is None else np.array(weights, dtype=float)
                if weights.shape != (len(bounds) - 1,) or not np.all(weights > 0) or not np.isfinite(weights).all():
                    raise ValueError(f'weights must be {len(bounds) - 1} positive numbers, one for each range')
                vmin, vmax = bounds[0], bounds[-1]
                stretch = bounds, np.concatenate([[0], np.cumsum(weights) / weights.sum()])
                colorbar = {'ticks': bounds, 'format': boundary_ticks}
            elif vmin is None and vmax is None:
                limit = StrainAnalysis._largest(values) if limit is None else limit
                vmin, vmax = -limit, limit
            if gradient_range is not None:
                low, high = StrainAnalysis._boundaries(gradient_range)[[0, -1]]
                if len(gradient_range) != 2:
                    raise ValueError(f'gradient_range must be (low, high), got {gradient_range!r}')
                vmin, vmax = min(vmin, low), max(vmax, high)
                stretch = [vmin, low, high, vmax], [0, 0, 1, 1]
            if stretch is None:
                cmap = LinearSegmentedColormap.from_list('rgba', color, N=256)
            else:
                steps = 1024
                middles = vmin + (np.arange(steps) + 0.5) / steps * (vmax - vmin)
                gradient = LinearSegmentedColormap.from_list('rgba', color, N=steps)
                cmap = ListedColormap(gradient(np.interp(middles, *stretch)))
            norm = Normalize(vmin=vmin, vmax=vmax)
        else:
            if weights is not None or gradient_range is not None:
                raise ValueError("weights and gradient_range belong to mode='gradient'")
            if vmin is not None or vmax is not None:
                raise ValueError("vmin and vmax belong to mode='gradient'; set the boundaries with ranges instead")
            if ranges is None:
                ranges = len(RANGES)
            if np.ndim(ranges) == 0:
                if ranges != int(ranges) or ranges < 2:
                    raise ValueError(f'the number of ranges must be a whole number of at least 2, got {ranges!r}')
                bounds = StrainAnalysis._round_ranges(int(ranges), StrainAnalysis._largest(values) if limit is None else limit)
            else:
                bounds = StrainAnalysis._boundaries(ranges)
            colors = StrainAnalysis._range_colors(bounds, color)
            cmap = ListedColormap(colors)
            norm = BoundaryNorm(bounds, len(colors))
            vmin, vmax = bounds[0], bounds[-1]
            #blocks of equal height, so that narrow ranges can be read as well
            colorbar = {'spacing': 'uniform', 'drawedges': True, 'ticks': bounds, 'format': boundary_ticks}
        colorbar['extend'] = StrainAnalysis._extend(values, vmin, vmax)
        #values that are missing are grey
        return cmap.with_extremes(bad='0.6'), norm, colorbar

    def _up(self):
        """Direction of positive heights, for the label of a height map."""
        graphene, cof = getattr(self, 'mean_height', None), getattr(self, 'mean_height_cof', None)
        if graphene is not None and cof is not None and cof > graphene:
            return 'up (+) = graphene to COF'
        return 'up (+) = larger z'

    @staticmethod
    def common_limit(analyses, values='height'):
        """Largest value in several structures, to give all their maps one color scale.

        analyses is a list of StrainAnalysis objects after prepare_G and, or,
        prepare_COF. values is the quantity, as in compare_layers. Pass the
        result as limit to out_plane, compare_layers or add_COF.
        """
        found = []
        for analysis in analyses:
            for layer, suffix in (('graphene', ''), ('cof', '_cof')):
                if getattr(analysis, 'bond_diff' + suffix, None) is not None:
                    atom_values, bond_values, _ = analysis._layer_values(layer, values)
                    found += [atom_values, bond_values]
                    if values == 'height': # compare_layers measures from the mean of the layer
                        found += [atom_values - atom_values.mean(), bond_values - atom_values.mean()]
        if not found:
            raise ValueError('call prepare_G or prepare_COF for the structures first')
        return StrainAnalysis._largest(np.concatenate(found))

    @staticmethod
    def common_range(analyses, values='angstrom', layer='graphene'):
        """Smallest and largest value of one layer in several structures.

        Pass them as vmin and vmax to in_plane or out_plane, so that a gradient
        that is not centered on zero is the same in all their maps. values is
        the quantity, as in compare_layers.
        """
        found = [np.concatenate(analysis._layer_values(layer, values)[:2]) for analysis in analyses]
        if not found:
            raise ValueError('analyses must contain at least one structure')
        return float(np.nanmin(np.concatenate(found))), float(np.nanmax(np.concatenate(found)))

    @staticmethod
    def percentile_ranges(analyses, percentiles=(10, 90), values='height', layer='graphene'):
        """Boundaries for ranges, taken from the percentiles of the values.

        (10, 90) gives [smallest value, 10th percentile, 90th percentile,
        largest value]. All structures in analyses are pooled into one list of
        boundaries, so that a color means the same in all their maps. Boundaries
        from a single structure only fit that structure.

        values is the quantity, as in compare_layers. Heights and strain tensors
        are counted per atom, bond length changes per bond. analyses can also
        hold arrays of numbers, such as from interlayer_distance.
        """
        found = []
        for analysis in analyses:
            if isinstance(analysis, StrainAnalysis):
                atom_values, bond_values, _ = analysis._layer_values(layer, values)
                analysis = bond_values if values in ('angstrom', 'percent') else atom_values
            found.append(np.asarray(analysis, dtype=float))
        if not found:
            raise ValueError('analyses must contain at least one structure')
        found = np.concatenate(found)
        found = found[~np.isnan(found)]
        bounds = [found.min(), *np.percentile(found, percentiles), found.max()]
        if np.any(np.diff(bounds) <= 0):
            raise ValueError(f'these percentiles give no separate ranges: {[round(float(b), 4) for b in bounds]}')
        return [float(b) for b in bounds]

    @staticmethod
    def _show_axes(ax, show_axes, labelsize, fontsize):
        """Label x and y in Å, or remove their ticks."""
        if show_axes:
            ax.set_xlabel('X / $\\AA$', fontsize=fontsize)
            ax.set_ylabel('Y / $\\AA$', fontsize=fontsize)
            ax.tick_params(labelsize=labelsize)
        else:
            ax.set_xticks([])
            ax.set_yticks([])

    def _atom_map(self, layer, atom_values, scale, label, linewidth, size, labelsize, fontsize, show_axes):
        """Draw one value per atom. Bonds show the mean of their two atoms."""
        data = self._layer(layer)
        cmap, norm, colorbar = scale
        fig, ax = plt.subplots()
        ax.set_aspect('equal', adjustable='box')
        x, y = np.array(data('str_opt_x')), np.array(data('str_opt_y'))
        segments = np.stack([np.column_stack([data(f'bondlist_{end}_coor_x'), data(f'bondlist_{end}_coor_y')])
                             for end in ('left', 'right')], axis=1)
        lc = LineCollection(segments, linewidths=linewidth, cmap=cmap, norm=norm)
        lc.set_array(np.ma.masked_invalid(atom_values[np.array(data('bond_atoms'), dtype=int).reshape(-1, 2)].mean(axis=1)))
        ax.add_collection(lc)
        scatter = ax.scatter(x, y, s=size, c=atom_values, cmap=cmap, norm=norm, linewidths=0, plotnonfinite=True, zorder=5)
        ax.set_xlim(x.min() - 1, x.max() + 1)
        ax.set_ylim(y.min() - 1, y.max() + 1)

        cax = make_axes_locatable(ax).append_axes("right", size="5%", pad="3%")
        cb = fig.colorbar(scatter, cax=cax, **colorbar)
        cb.ax.tick_params(labelsize=labelsize)
        cb.set_label(label, fontsize=fontsize)
        self._show_axes(ax, show_axes, labelsize, fontsize)
        return fig, ax

    def distance_map(self, other, color=None, layer='graphene', linewidth=1, size=5, vmin=None, vmax=None, labelsize=12, fontsize=13, mode=None, ranges=None, show_axes=False, method='sheet', weights=None, gradient_range=None):
        """Map the distance of each atom to another layer, in Å.

        other is that layer in the optimized structure. method is 'sheet' or
        'midplane', see interlayer_distance; 'midplane' is the definition of the
        published figures and needs two full sheets. Bonds show the mean of their
        two atoms. Atoms and bonds without a value are grey.

        By default each range between 3, 3.48, 4, 6, 6.52 and 7 Å has its own
        color, from blue (close) to red (far), so that a color means the same
        distance for every structure. ranges lists other boundaries, with one
        color each in color, or any other number of colors to spread over them.
        mode='gradient' changes the color smoothly from vmin to vmax, by default
        the smallest and largest distance. gradient_range and weights stretch
        the gradient, see out_plane.
        """
        distance = self.interlayer_distance(other, layer, method)
        if np.isnan(distance).all():
            raise ValueError(f'no atom of the {layer} flake has an atom of the other layer above or below it')
        color = self._color_list(DISTANCE_COLORS if color is None else color)
        if mode is None:
            mode = 'ranges' if weights is None and gradient_range is None else 'gradient'
        if mode == 'gradient' and ranges is None:
            vmin = np.nanmin(distance) if vmin is None else vmin
            vmax = np.nanmax(distance) if vmax is None else vmax
        elif mode == 'ranges':
            ranges = DISTANCE_RANGES if ranges is None else ranges
            if np.ndim(ranges) != 1:
                raise ValueError(f'ranges must be a list of boundaries from low to high, got {ranges!r}')
            count = len(ranges)-1
            if len(color) != count:
                color = list(LinearSegmentedColormap.from_list('rgba', color)(np.linspace(0, 1, max(count, 1))))
        cmap, norm, colorbar = self._color_scale(distance, color, mode, ranges, None, vmin, vmax, weights, gradient_range)
        if 'spacing' in colorbar:
            colorbar['spacing'] = 'proportional'
        return self._atom_map(layer, distance, (cmap, norm, colorbar), '$d$ / $\\AA$', linewidth, size, labelsize, fontsize, show_axes)

    def sliding_map(self, other, color='viridis', layer='graphene', linewidth=1, size=8, vmin=0, vmax=None, labelsize=12, fontsize=13, cutoff=0.71, show_axes=False):
        """Map how far each atom has moved sideways from the closest atom of another layer, in Å.

        See sliding. Atoms without a partner within cutoff are grey. The scale
        runs from vmin to vmax, by default from zero to the largest value. Give
        the same vmax to the maps of different structures to compare them.
        """
        distance = self.sliding(other, layer, cutoff)
        if np.isnan(distance).all():
            raise ValueError(f'no atom of the {layer} flake has an atom of the other layer within {cutoff} Å in the plane')
        vmax = max(np.nanmax(distance), vmin + 1e-6) if vmax is None else vmax
        scale = self._color_scale(distance, color, 'gradient', None, None, vmin, vmax)
        return self._atom_map(layer, distance, scale, 'Sliding / $\\AA$', linewidth, size, labelsize, fontsize, show_axes)

    def out_plane(self, color=None, transparency=0.7, linewidth=0.5, vmin=None, vmax=None, labelsize=14, fontsize=16, colorbar_tick_locator=0.1, layer='graphene', limit=None, mode=None, ranges=None, show_axes=False, weights=None, gradient_range=None):
        """Map the height of the atoms and bonds in Å.

        layer='graphene' (default) measures heights from the reference given to
        prepare_G, layer='cof' from the mean height of the COF.

        The first color means down and the last one up. The scale runs from
        -limit to limit, so the middle color is always height zero. limit is the
        largest height of the layer by default. Give the same limit to the maps
        of different structures, so that a color means the same height in all of
        them (see common_limit). vmin and vmax set an uneven scale instead.

        mode='gradient' (default) changes the color smoothly with the height.
        mode='ranges' gives each range of heights one color. ranges is the list
        of boundaries in Å, or the number of equal ranges up to limit (7 by
        default). color is then one color per range, or any other number of
        colors to spread over the ranges.

        gradient_range=(low, high) keeps the gradient between low and high, with
        one solid color below and one above. weights, together with ranges,
        gives each range its share of a smooth gradient: a larger weight shows
        more detail in that range. mode='gradient' with ranges alone gives every
        range the same share. color can also be the name of a matplotlib
        colormap, such as 'RdBu_r'.

        show_axes=True labels x and y in Å.
        """
        data = self._layer(layer)
        # Convert bond coordinates to segments format for LineCollection
        segments = np.array([
            [[x1, y1], [x2, y2]] for x1, y1, x2, y2 in zip(
                data('bondlist_left_coor_x'),
                data('bondlist_left_coor_y'),
                data('bondlist_right_coor_x'),
                data('bondlist_right_coor_y')
            )
        ])
        
        # Set up color mapping
        heights = np.concatenate([data('z_change'), data('bond_z_change')])
        if vmin is None and vmax is None and limit is None:
            if abs(np.mean(heights)) > 0.5 and np.ptp(heights) < 0.2 * self._largest(heights):
                warnings.warn(f'all heights of the {layer} layer are about {np.mean(heights):.2f} Å, so its '
                              'corrugation is hard to see; check the reference height given to prepare_G',
                              stacklevel=2)
        elif limit is None and mode != 'ranges' and ranges is None:
            vmin = min(data('bond_z_change')) if vmin is None else vmin
            vmax = max(data('bond_z_change')) if vmax is None else vmax
        cmap, norm, colorbar = self._color_scale(heights, color, mode, ranges, limit, vmin, vmax, weights, gradient_range)
        
        # Create figure and axis
        fig, ax = plt.subplots()
        ax.set_aspect('equal', adjustable='box')
        
        # Create LineCollection for bonds
        lc = LineCollection(segments, linewidths=linewidth, colors=cmap(norm(data('bond_z_change'))))
        ax.add_collection(lc)
        
        # Plot atoms using scatter (more efficient than multiple plot calls)
        ax.scatter(data('str_opt_x'), data('str_opt_y'), s=1,
                           c=data('z_change'), cmap=cmap, alpha=transparency,
                           norm=norm, zorder=5)
        
        # Set plot limits based on data
        ax.set_xlim(np.min(data('str_opt_x')) - 1, np.max(data('str_opt_x')) + 1)
        ax.set_ylim(np.min(data('str_opt_y')) - 1, np.max(data('str_opt_y')) + 1)
        
        # Add colorbar
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("right", size="5%", pad="3%")
        # The bar shows the full colors of the bonds, without the transparency of the atoms
        cb = plt.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, **colorbar)
        if 'ticks' not in colorbar:
            cb.locator = ticker.MultipleLocator(base=colorbar_tick_locator)
            cb.update_ticks()
        cb.ax.tick_params(labelsize=labelsize)
        if str(layer).lower() == 'cof':
            cb.set_label('Height from COF mean / $\\AA$\n' + self._up(), fontsize=fontsize)
        else:
            cb.set_label('Graphene height / $\\AA$\n' + self._up(), fontsize=fontsize)
        cb.ax.yaxis.set_ticks_position('right')
        
        self._show_axes(ax, show_axes, labelsize, fontsize)
        
        return fig, ax
    
    def in_plane(self, color=None, linewidth=1.5, vmin=None, vmax=None, unit='angstrom', layer='graphene', limit=None, mode=None, ranges=None, show_axes=False, weights=None, gradient_range=None):
        """Map the bond length change onto the bonds.

        unit='angstrom' (default) colors bonds by the change in length in Å.
        unit='percent' colors them by (after - before) / before * 100.
        vmin, vmax, limit and ranges are in the chosen unit.
        layer='graphene' (default) or 'cof' selects the layer to draw.

        mode='gradient' (default) changes the color smoothly with the value. Your
        own colors run from the smallest to the largest value, or from vmin to
        vmax. With limit they run from -limit to limit, so that the middle color
        is zero; this is also the scale if you give no colors.
        mode='ranges' gives each range of values one color, see out_plane.

        color='paper' uses red, cyan and blue, from the shortest to the longest
        bonds. In all other default colors blue means shorter and red longer.
        show_axes=True labels x and y in Å.
        """
        data = self._layer(layer)
        paper = isinstance(color, str) and color == 'paper'
        if paper:
            color = PAPER_GRADIENT
        if unit == 'angstrom':
            bond_values = data('bond_diff')
            colorbar_label = '\u0394L / $\\AA$' if paper else '\u0394d / $\\AA$'
        elif unit == 'percent':
            bond_values = data('bond_strain')
            colorbar_label = 'Strain / %'
        else:
            raise ValueError(f"unit must be 'angstrom' or 'percent', got {unit!r}")

        # Convert bond coordinates to segments format
        segments = np.array([
            [[x1, y1], [x2, y2]] for x1, y1, x2, y2 in zip(
                data('bondlist_left_coor_x'),
                data('bondlist_left_coor_y'),
                data('bondlist_right_coor_x'),
                data('bondlist_right_coor_y')
            )
        ])
        
        # Set up color mapping
        centered = limit is not None or (color is None and vmin is None and vmax is None)
        if not centered and mode != 'ranges' and ranges is None:
            vmin = np.nanmin(bond_values) if vmin is None else vmin
            vmax = np.nanmax(bond_values) if vmax is None else vmax
        # bonds without an original length are grey
        cmap_bond, norm, colorbar = self._color_scale(bond_values, color, mode, ranges, limit, vmin, vmax, weights, gradient_range)
        
        # Create figure and axis
        fig, ax = plt.subplots()
        ax.set_aspect('equal', adjustable='box')
        
        # Create and add LineCollection
        lc = LineCollection(segments, linewidths=linewidth, cmap=cmap_bond, norm=norm)
        lc.set_array(np.ma.masked_invalid(bond_values))
        ax.add_collection(lc)
        
        # Set plot limits
        ax.set_xlim(np.min(data('bondlist_left_coor_x')) - 1, np.max(data('bondlist_right_coor_x')) + 1)
        ax.set_ylim(np.min(data('bondlist_left_coor_y')) - 1, np.max(data('bondlist_right_coor_y')) + 1)
        
        # Add colorbar
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("right", size="5%", pad="3%")
        cb = plt.colorbar(lc, cax=cax, **colorbar)
        cb.ax.tick_params(labelsize=12)
        cb.set_label(colorbar_label, fontsize=13)
        
        self._show_axes(ax, show_axes, 12, 13)
        
        return fig, ax

    def strain_map(self, color=None, component='xx', layer='graphene', linewidth=1.5, size=8, vmin=None, vmax=None, labelsize=12, fontsize=13, limit=None, mode=None, ranges=None, show_axes=False, weights=None, gradient_range=None):
        """Map one component of the strain tensor, in percent, onto the atoms.

        component is 'xx' (stretch along x), 'yy' (stretch along y) or 'xy'
        (shear). Bonds show the mean of their two atoms. Atoms and bonds
        without a value are grey. The color scale is centered on zero unless
        vmin or vmax is given. layer is 'graphene' (default) or 'cof'.

        The scale runs from -limit to limit, by default the largest strain.
        mode='gradient' (default) changes the color smoothly with the strain,
        mode='ranges' gives each range of strains one color, see out_plane.
        """
        if component not in ('xx', 'yy', 'xy'):
            raise ValueError(f"component must be 'xx', 'yy' or 'xy', got {component!r}")
        data = self._layer(layer)
        strain = np.array(data('strain_' + component))
        x, y = np.array(data('str_opt_x')), np.array(data('str_opt_y'))

        # Center the color scale on zero
        if (vmin is None) != (vmax is None) and mode != 'ranges' and ranges is None:
            vmin = -self._largest(strain) if vmin is None else vmin
            vmax = self._largest(strain) if vmax is None else vmax
        cmap, norm, colorbar = self._color_scale(strain, color, mode, ranges, limit, vmin, vmax, weights, gradient_range)

        fig, ax = plt.subplots()
        ax.set_aspect('equal', adjustable='box')

        # Masked values are drawn in the 'bad' color
        segments = np.array([
            [[x1, y1], [x2, y2]] for x1, y1, x2, y2 in zip(
                data('bondlist_left_coor_x'),
                data('bondlist_left_coor_y'),
                data('bondlist_right_coor_x'),
                data('bondlist_right_coor_y')
            )
        ])
        lc = LineCollection(segments, linewidths=linewidth, cmap=cmap, norm=norm)
        lc.set_array(np.ma.masked_invalid([(strain[i] + strain[j]) / 2 for i, j in data('bond_atoms')]))
        ax.add_collection(lc)
        scatter = ax.scatter(x, y, s=size, c=strain, cmap=cmap, norm=norm,
                             plotnonfinite=True, zorder=5)

        ax.set_xlim(x.min() - 1, x.max() + 1)
        ax.set_ylim(y.min() - 1, y.max() + 1)

        divider = make_axes_locatable(ax)
        cax = divider.append_axes("right", size="5%", pad="3%")
        cb = plt.colorbar(scatter, cax=cax, **colorbar)
        cb.ax.tick_params(labelsize=labelsize)
        cb.set_label(f'$\\epsilon_{{{component}}}$ / %', fontsize=fontsize)

        self._show_axes(ax, show_axes, labelsize, fontsize)

        return fig, ax

#plot COF frame on top of graphene
    def add_COF(self,fig,ax,color,name,path,show_atoms = 'False',clear_after = 'True',transparancy = 1,zorder = 10,linewidth = 1.5,
                outline = 1,outline_color = None,atom_size = None,show_hydrogens = 'True',values = 'height',limit = None,
                labelsize = 12,fontsize = 13,mode = None,ranges = None,weights = None,gradient_range = None):
        """Draw the COF on top of a graphene map and save the figure as path + name + '.png'.

        color sets how the COF is drawn:
        - one color, such as 'black'
        - 'elements' colors the COF by chemical element and adds a legend.
          A dict such as {'N': 'orange'} does the same with your own colors
        - a list of colors, such as ['blue', 'lightgrey', 'red'], maps values of
          the COF itself and adds a second colorbar below the map. This is clearest
          over a map in greys. None does the same with default colors. To see the
          same quantity in both layers on one color scale, use compare_layers instead

        values selects what a list of colors shows: 'height' (from the COF mean,
        in Å), 'angstrom' or 'percent' (bond length change), or 'xx', 'yy' or
        'xy' (strain tensor, in percent). The scale runs from -limit to limit, by
        default the largest value in the COF. mode='ranges' gives each range of
        these values one color instead of a smooth gradient, see out_plane.

        outline is the width in points of the border that separates the COF
        from the map; 0 removes it. outline_color is white by default, and black
        for a list of colors. atom_size is the marker area in points^2.
        The view grows to show the whole COF, unless you zoomed in on the map.
        """
        data = self._layer('cof')
        show_atoms,clear_after,show_hydrogens = (str(flag) == 'True' for flag in (show_atoms,clear_after,show_hydrogens))
        by_element = isinstance(color,dict) or (isinstance(color,str) and color == 'elements')
        by_value = not by_element and not is_color_like(color)
        if not by_value and any(option is not None for option in (mode,ranges,weights,gradient_range)):
            raise ValueError('mode, ranges, weights and gradient_range color the COF by its values; pass a list of colors, or None for the default ones')
        if outline_color is None:
            outline_color = 'black' if by_value else 'white'
        if atom_size is None:
            atom_size = (2.5*linewidth)**2

        symbols = np.array(data('symbols'))
        atoms = np.array([show_hydrogens or symbol != 'H' for symbol in symbols],dtype=bool)
        pairs = np.array(data('bond_atoms'),dtype=int).reshape(-1,2)
        bonds = atoms[pairs].all(axis=1)
        x,y = np.array(data('str_opt_x'))[atoms],np.array(data('str_opt_y'))[atoms]
        left = np.column_stack([data('bondlist_left_coor_x'),data('bondlist_left_coor_y')])[bonds]
        right = np.column_stack([data('bondlist_right_coor_x'),data('bondlist_right_coor_y')])[bonds]

        def frame(width,frame_color,order):
            #one path for all bonds, so that transparent bonds do not add up where they meet
            codes = np.tile([Path.MOVETO,Path.LINETO],len(left))
            path_all = Path(np.stack([left,right],axis=1).reshape(-1,2),codes)
            return ax.add_patch(PathPatch(path_all,fill=False,edgecolor=frame_color,linewidth=width,
                                          capstyle='round',alpha=transparancy,zorder=order))

        def half_bonds(**colors):
            #each bond is stored in both directions, so every atom draws its own half
            return ax.add_collection(LineCollection(np.stack([left,(left+right)/2],axis=1),linewidths=linewidth,
                                                    capstyle='round',alpha=transparancy,zorder=zorder,**colors),autolim=False)

        #room for the labels of the x axis, if the map shows them
        below = 0.22 if ax.get_xlabel() else 0
        view = ax.get_xlim(),ax.get_ylim()
        self._show_cof(ax,x,y)
        map_label = None
        added = []
        if outline > 0:
            added.append(frame(linewidth+2*outline,outline_color,zorder-0.02))
            if show_atoms:
                added.append(ax.scatter(x,y,s=(atom_size**0.5+2*outline)**2,color=outline_color,linewidths=0,
                                        alpha=transparancy,zorder=zorder-0.02))

        if by_element:
            palette = {symbol: self._element_color(symbol) for symbol in sorted(set(symbols[atoms]))}
            if isinstance(color,dict):
                palette.update((symbol,c) for symbol,c in color.items() if symbol in palette)
            added.append(half_bonds(colors=[palette[symbol] for symbol in symbols[pairs[bonds,0]]]))
            atom_colors = {'color': [palette[symbol] for symbol in symbols[atoms]]}
            handles = [Line2D([],[],linestyle='',marker='o',color=c,label=symbol) for symbol,c in palette.items()]
            #keep a legend that is already on the map
            previous = ax.get_legend()
            legend = ax.legend(handles=handles,loc='upper center',bbox_to_anchor=(0.5,-0.02-below),ncol=max(len(handles),1),
                               frameon=False,fontsize=labelsize,title='COF',title_fontsize=fontsize)
            if previous is not None:
                ax.add_artist(previous)
            added.append(legend)
        elif by_value:
            atom_values,bond_values,label = self._layer_values('cof',values)
            label = 'COF '+label+('\n'+self._up() if values == 'height' else '')
            shown = np.concatenate([atom_values[atoms],bond_values[bonds]])
            cmap,norm,colorbar = self._color_scale(shown,color,mode,ranges,limit,None,None,weights,gradient_range)
            added.append(half_bonds(cmap=cmap,norm=norm,array=np.ma.masked_invalid(bond_values[bonds])))
            atom_colors = {'c': atom_values[atoms],'cmap': cmap,'norm': norm,'plotnonfinite': True}
            cax = ax.inset_axes([0,-0.1-below,1,0.05])
            cb = fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal',**colorbar)
            cb.ax.tick_params(labelsize=labelsize)
            cb.set_label(label,fontsize=fontsize)
            added.append(cax)
            #name the layer on the colorbar of the map as well
            if len(fig.axes) > 1 and fig.axes[1].get_ylabel():
                map_label = fig.axes[1].yaxis.label
                map_text = map_label.get_text()
                if not map_text.startswith('Graphene'):
                    map_label.set_text('Graphene '+map_text)
        else:
            added.append(frame(linewidth,color,zorder))
            atom_colors = {'color': color}
        if show_atoms:
            added.append(ax.scatter(x,y,s=atom_size,linewidths=0,alpha=transparancy,zorder=zorder+0.01,**atom_colors))

        fig.savefig(f'{path}{name}.png',dpi = 600, bbox_inches = 'tight')
        if clear_after:
            for artist in added:
                artist.remove()
            if map_label is not None:
                map_label.set_text(map_text)
            ax.set_xlim(view[0])
            ax.set_ylim(view[1])
        return

    def _show_cof(self,ax,x,y):
        """Extend the view to atoms at x and y if it shows all of the graphene (no zoom)."""
        if not len(x) or getattr(self,'bond_diff',None) is None:
            return
        for coordinates,graphene,get,put in ((x,self.str_opt_x,ax.get_xlim,ax.set_xlim),
                                             (y,self.str_opt_y,ax.get_ylim,ax.set_ylim)):
            low,high = get()
            if low <= min(graphene) and high >= max(graphene):
                put(min(low,min(coordinates)-1),max(high,max(coordinates)+1))

    def compare_layers(self,name,path,values = 'percent',color = None,limit = None,linewidth = 1.2,cof_linewidth = 2.5,
                       show_hydrogens = 'True',labelsize = 12,fontsize = 13,mode = None,ranges = None,weights = None,gradient_range = None):
        """Map the same quantity in the graphene and the COF on one color scale.

        The same color means the same value in both layers. The COF is drawn
        on top with thicker bonds and a black border. Call prepare_G and
        prepare_COF first. The figure is saved as path + name + '.png'.

        values is 'percent' or 'angstrom' (bond length change), 'xx', 'yy' or
        'xy' (strain tensor, in percent) or 'height' (from the mean height of
        each layer, in Å). The scale runs from -limit to limit, by default the
        largest value of the two layers. Give the same limit to the figures of
        different structures to compare them (see common_limit). Bonds without a
        value are thin and black.

        mode='gradient' (default) changes the color smoothly with the value,
        mode='ranges' gives each range of values one color, see out_plane.
        """
        show_hydrogens = str(show_hydrogens) == 'True'
        layers = []
        for layer in ('graphene','cof'):
            data = self._layer(layer)
            atom_values,bond_values,label = self._layer_values(layer,values)
            if values == 'height':
                bond_values = bond_values-np.mean(atom_values)
                label = 'Height from layer mean / $\\AA$\n'+self._up()
            atoms = np.array([show_hydrogens or symbol != 'H' for symbol in data('symbols')],dtype=bool)
            bonds = atoms[np.array(data('bond_atoms'),dtype=int).reshape(-1,2)].all(axis=1)
            segments = np.stack([np.column_stack([data(f'bondlist_{end}_coor_x'),data(f'bondlist_{end}_coor_y')])
                                 for end in ('left','right')],axis=1)
            layers.append((segments[bonds],bond_values[bonds]))
            if label.startswith('strain'):
                label = label.capitalize()
        bond_values = np.concatenate([layer_values for _,layer_values in layers])
        cmap,norm,colorbar = self._color_scale(bond_values,color,mode,ranges,limit,None,None,weights,gradient_range)

        fig, ax = plt.subplots()
        ax.set_aspect('equal', adjustable='box')
        for (segments,layer_values),width,order in zip(layers,(linewidth,cof_linewidth),(1,10)):
            known = ~np.isnan(layer_values)
            ax.add_collection(LineCollection(segments[~known],linewidths=linewidth,capstyle='round',colors='black',zorder=order))
            if order == 10:
                ax.add_collection(LineCollection(segments[known],linewidths=width+2,capstyle='round',colors='black',zorder=order))
            ax.add_collection(LineCollection(segments[known],linewidths=width,capstyle='round',cmap=cmap,norm=norm,
                                             array=layer_values[known],zorder=order+1))
        corners = np.concatenate([segments for segments,_ in layers]).reshape(-1,2)
        ax.set_xlim(corners[:,0].min()-1,corners[:,0].max()+1)
        ax.set_ylim(corners[:,1].min()-1,corners[:,1].max()+1)

        cax = make_axes_locatable(ax).append_axes("right", size="5%", pad="3%")
        cb = fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cax,**colorbar)
        cb.ax.tick_params(labelsize=labelsize)
        cb.set_label(label,fontsize=fontsize)
        border = [withStroke(linewidth=cof_linewidth+2,foreground='black')]
        handles = [Line2D([],[],color='0.6',linewidth=linewidth,label='Graphene'),
                   Line2D([],[],color='0.8',linewidth=cof_linewidth,path_effects=border,label='COF')]
        if np.isnan(bond_values).any():
            handles.append(Line2D([],[],color='black',linewidth=linewidth,label='No value'))
        ax.legend(handles=handles,loc='upper center',bbox_to_anchor=(0.5,-0.02),ncol=len(handles),frameon=False,fontsize=labelsize)
        ax.set_xticks([])
        ax.set_yticks([])
        fig.savefig(f'{path}{name}.png',dpi = 600, bbox_inches = 'tight')
        return fig, ax

    @staticmethod
    def _element_color(symbol):
        """Color of an element, with carbon and hydrogen visible on a white map."""
        return {'C': (0.2,0.2,0.2), 'H': (0.7,0.7,0.7)}.get(symbol,tuple(jmol_colors[atomic_numbers[symbol]]))

    def _layer_values(self,layer,values):
        """Return (value of each atom, value of each bond, label) of one layer. Labels do not name the layer."""
        data = self._layer(layer)
        pairs = np.array(data('bond_atoms'),dtype=int).reshape(-1,2)
        if values == 'height':
            return np.array(data('z_change')),np.array(data('bond_z_change')),'height from its mean / $\\AA$'
        if values in ('xx','yy','xy'):
            strain = np.array(data('strain_'+values))
            return strain,strain[pairs].mean(axis=1),f'$\\epsilon_{{{values}}}$ / %'
        if values in ('angstrom','percent'):
            name,label = {'angstrom': ('bond_diff','\u0394d / $\\AA$'),'percent': ('bond_strain','strain / %')}[values]
            change = np.array(data(name))
            #an atom shows the mean of its bonds
            known = ~np.isnan(change)
            count = np.bincount(pairs[known,0],minlength=len(data('str_opt_x')))
            total = np.bincount(pairs[known,0],weights=change[known],minlength=len(count))
            return np.divide(total,count,out=np.full(len(count),np.nan),where=count > 0),change,label
        raise ValueError(f"values must be 'height', 'angstrom', 'percent', 'xx', 'yy' or 'xy', got {values!r}")
