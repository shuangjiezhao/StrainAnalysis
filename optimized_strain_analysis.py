from ase import Atoms
import ase
from ase.geometry.analysis import Analysis
from ase.neighborlist import build_neighbor_list
import matplotlib.pyplot as plt
import numpy as np
from  matplotlib.colors import LinearSegmentedColormap
from  matplotlib.colors import Normalize
from mpl_toolkits.axes_grid1 import make_axes_locatable
from matplotlib.cm import ScalarMappable
from ase import build
from scipy.spatial import cKDTree
import matplotlib.ticker as ticker
from matplotlib.collections import LineCollection
import warnings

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
        positions = geometry.get_positions()
        x = list(map(lambda x:x[0],positions))
        y = list(map(lambda y:y[1],positions))
        z = list(map(lambda z:z[2],positions))
        x_mean = np.mean(x)
        y_mean = np.mean(y)
        z_mean = np.mean(z)
        if plane == 'xy':
            new_positions = list(map(lambda coor:[coor[0],coor[1],2*z_mean-coor[2]],positions))
            geometry.positions = new_positions
        if plane == 'xz':
            new_positions = list(map(lambda coor:[coor[0],2*y_mean-coor[1],coor[2]],positions))
            geometry.positions = new_positions
        if plane == 'yz':
            new_positions = list(map(lambda coor:[2*x_mean-coor[0],coor[1],coor[2]],positions))
            geometry.positions = new_positions
        return 
    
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
            'str_opt_x': x,
            'str_opt_y': y,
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

    def out_plane(self, color, transparency=0.7, linewidth=0.5, vmin=None, vmax=None, labelsize=14, fontsize=16, colorbar_tick_locator=0.1, layer='graphene'):
        """Map the height of the atoms and bonds in Å.

        layer='graphene' (default) measures heights from the reference given to
        prepare_G, layer='cof' from the mean height of the COF.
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
        if vmin is None:
            vmin = min(data('bond_z_change'))
        if vmax is None:
            vmax = max(data('bond_z_change'))
            
        cmap = LinearSegmentedColormap.from_list('rgba', color, N=256)
        norm = Normalize(vmin=vmin, vmax=vmax)
        
        # Create figure and axis
        fig, ax = plt.subplots()
        ax.set_aspect('equal', adjustable='box')
        
        # Create LineCollection for bonds
        lc = LineCollection(segments, linewidths=linewidth, colors=cmap(norm(data('bond_z_change'))))
        ax.add_collection(lc)
        
        # Plot atoms using scatter (more efficient than multiple plot calls)
        scatter = ax.scatter(data('str_opt_x'), data('str_opt_y'), s=1, 
                           c=data('z_change'), cmap=cmap, alpha=transparency,
                           vmin=vmin, vmax=vmax, zorder=5)
        
        # Set plot limits based on data
        ax.set_xlim(np.min(data('str_opt_x')) - 1, np.max(data('str_opt_x')) + 1)
        ax.set_ylim(np.min(data('str_opt_y')) - 1, np.max(data('str_opt_y')) + 1)
        
        # Add colorbar
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("right", size="5%", pad="3%")
        cb = plt.colorbar(scatter, cax=cax)
        cb.locator = ticker.MultipleLocator(base=colorbar_tick_locator)
        cb.update_ticks()
        cb.ax.tick_params(labelsize=labelsize)
        if str(layer).lower() == 'cof':
            cb.set_label('Height from COF mean / $\\AA$', fontsize=fontsize)
        else:
            cb.set_label('\u0394d / $\\AA$', fontsize=fontsize)
        cb.ax.yaxis.set_ticks_position('right')
        
        ax.set_xticks([])
        ax.set_yticks([])
        
        return fig, ax
    
    def in_plane(self, color, linewidth, vmin=None, vmax=None, unit='angstrom', layer='graphene'):
        """Map the bond length change onto the bonds.

        unit='angstrom' (default) colors bonds by the change in length in Å.
        unit='percent' colors them by (after - before) / before * 100.
        vmin and vmax are in the chosen unit.
        layer='graphene' (default) or 'cof' selects the layer to draw.
        """
        data = self._layer(layer)
        if unit == 'angstrom':
            bond_values = data('bond_diff')
            colorbar_label = '\u0394d / $\\AA$'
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
        if vmin is None:
            vmin = np.nanmin(bond_values)
        if vmax is None:
            vmax = np.nanmax(bond_values)
            
        cmap_bond = LinearSegmentedColormap.from_list('rgba', color, N=256)
        # bonds without an original length are grey
        cmap_bond = cmap_bond.with_extremes(bad='0.6')
        norm = Normalize(vmin=vmin, vmax=vmax)
        
        # Create figure and axis
        fig, ax = plt.subplots()
        ax.set_aspect('equal', adjustable='box')
        
        # Create and add LineCollection
        lc = LineCollection(segments, linewidths=linewidth, cmap=cmap_bond, norm=norm)
        lc.set_array(np.array(bond_values))
        ax.add_collection(lc)
        
        # Set plot limits
        ax.set_xlim(np.min(data('bondlist_left_coor_x')) - 1, np.max(data('bondlist_right_coor_x')) + 1)
        ax.set_ylim(np.min(data('bondlist_left_coor_y')) - 1, np.max(data('bondlist_right_coor_y')) + 1)
        
        # Add colorbar
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("right", size="5%", pad="3%")
        cb = plt.colorbar(lc, cax=cax)
        cb.ax.tick_params(labelsize=12)
        cb.set_label(colorbar_label, fontsize=13)
        
        ax.set_xticks([])
        ax.set_yticks([])
        
        return fig, ax

    def strain_map(self, color, component='xx', layer='graphene', linewidth=1.5, size=8, vmin=None, vmax=None, labelsize=12, fontsize=13):
        """Map one component of the strain tensor, in percent, onto the atoms.

        component is 'xx' (stretch along x), 'yy' (stretch along y) or 'xy'
        (shear). Bonds show the mean of their two atoms. Atoms and bonds
        without a value are grey. The color scale is centered on zero unless
        vmin or vmax is given. layer is 'graphene' (default) or 'cof'.
        """
        if component not in ('xx', 'yy', 'xy'):
            raise ValueError(f"component must be 'xx', 'yy' or 'xy', got {component!r}")
        data = self._layer(layer)
        strain = np.array(data('strain_' + component))
        x, y = np.array(data('str_opt_x')), np.array(data('str_opt_y'))

        # Center the color scale on zero
        known = strain[~np.isnan(strain)]
        limit = np.abs(known).max() if len(known) else 0
        if limit < 1e-6: # no strain beyond rounding errors
            limit = 1
        vmin = -limit if vmin is None else vmin
        vmax = limit if vmax is None else vmax
        cmap = LinearSegmentedColormap.from_list('rgba', color, N=256)
        cmap = cmap.with_extremes(bad='0.6')
        norm = Normalize(vmin=vmin, vmax=vmax)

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
        cb = plt.colorbar(scatter, cax=cax)
        cb.ax.tick_params(labelsize=labelsize)
        cb.set_label(f'$\\epsilon_{{{component}}}$ / %', fontsize=fontsize)

        ax.set_xticks([])
        ax.set_yticks([])

        return fig, ax

#plot COF frame on top of graphene
    def add_COF(self,fig,ax,color,name,path,show_atoms = 'False',clear_after = 'True',transparancy = 0.7,zorder = 10,linewidth = 0.5):
        ax2 = fig.add_subplot(111,sharex = ax, sharey = ax)
        ax2.set_position(ax.get_position())
        # Follow the map's colorbar layout and aspect so both layers share one scale
        ax2.set_axes_locator(ax.get_axes_locator())
        ax2.set_aspect('equal', adjustable='box')
        ax2.patch.set_visible(False)
        for i in range(len(self.bondlist_left_coor_x_cof)):
            ax2.plot([self.bondlist_left_coor_x_cof[i],self.bondlist_right_coor_x_cof[i]],[self.bondlist_left_coor_y_cof[i],self.bondlist_right_coor_y_cof[i]],linewidth=linewidth,c=color,alpha = transparancy,zorder = zorder)
        if show_atoms == 'True':
            ax2.scatter(self.str_opt_x_cof, self.str_opt_y_cof,s=1,c=color,alpha = transparancy,zorder = zorder)
        fig.savefig(f'{path}{name}.png',dpi = 600, bbox_inches = 'tight')
        if clear_after == 'True':
            ax2.cla()
        return