import os,sys
import copy
import networkx as nx
import numpy as np

from kinbot import geometry


# Relative to the mean central bond length; tolerate small departures from a
# planar optimized geometry without giving a shallow numerical bend C3 symmetry.
PYRAMIDAL_HEIGHT_TOLERANCE = .05


def _threefold_atom_symmetry(coordinates, center, neighbors):
    """Three equivalent arms give six planar, or three pyramidal rotations.

    The umbrella mode is treated as one harmonic well. In this counting
    convention, the pyramidal value is 6 / 2 = 3 for the two inversion-related
    versions of the minimum. If a future explicit double-well inversion mode
    (for example, a MESS Umbrella block) covers both minima, use the planar
    counting value 6 here, or keep 3 and give that mode symmetry number 2.
    This avoids counting both minima twice; keep the mode's symmetry division
    separate, as sigma_int is kept out of sigma_ext for scanned rotors.
    No inversion partition function is calculated here.
    """
    xyz = np.asarray(coordinates, dtype=float)
    arms = xyz[neighbors]
    normal = np.cross(arms[1] - arms[0], arms[2] - arms[0])
    scale = np.linalg.norm(normal) * np.mean(np.linalg.norm(arms - xyz[center], axis=1))
    if scale == 0:
        return 6  # retain the old rule for a degenerate, non-pyramidal frame
    relative_height = abs(np.dot(xyz[center] - arms[0], normal)) / scale
    return 3 if relative_height > PYRAMIDAL_HEIGHT_TOLERANCE else 6


def conformer_symmetry_numbers(species, geom=None):
    """Apply the parent graph rules at a rigid conformer geometry.

    A saddle or disconnected member must also preserve the whole geometry.
    Each RRHO member represents one pose, even if its parent has scans.
    """
    member = copy.copy(species)
    member.hir = None
    member.geom = np.asarray(species.geom if geom is None else geom, dtype=float)
    calculate_symmetry(member)
    return {'sigma_ext': member.sigma_ext, 'sigma_int': member.sigma_int,
            'nopt': member.nopt}


def configured_external_labels(species):
    """Split only graph-equivalent atoms forbidden by fixed configuration.

    TSs use their saved endpoint spectator graphs; a TS union is not passed
    off as a stable molecule. No global atom identifier is modified.
    """
    from kinbot.stereo_identity import require_supported_identity
    endpoints = (getattr(species, 'configuration_endpoints', ())
                 if getattr(species, 'wellorts', 0) else (species,))
    if not endpoints:
        return None
    identities = [require_supported_identity(endpoint, species.geom)
                  for endpoint in endpoints]
    if not any(item.get('has_configured_stereo') or any(
            any(tag in graph for tag in ('@', '/', '\\'))
            for graph in item['canonical_graphs']) for item in identities):
        return None
    groups = {}
    labels = list(species.atomid)
    next_label = 0
    for atom in range(species.natom):
        groups.setdefault(species.atomid[atom], []).append(atom)
    split = False
    for group in groups.values():
        classes = {}
        for atom in group:
            tagged = [require_supported_identity(endpoint, species.geom, tagged_atom=atom)
                      for endpoint in endpoints]
            # Own IDs preserve homotopy. Mirror-family IDs would incorrectly
            # license the exchange of R and S arms in meso molecules.
            key = tuple(item['id'] for item in tagged)
            if key not in classes:
                classes[key] = next_label
                next_label += 1
            labels[atom] = classes[key]
        split |= len(classes) > 1
    return labels if split else None


def calculate_symmetry(species):
    """Use graph symmetry subject to fixed stereochemistry and reaction roles.

    Limit the external divisor of a rigid saddle or disconnected complex to
    proper rotations of the full structure. Connected wells and saddles with
    projected hindered rotors keep the graph value: exchanged torsional poses
    can already be covered by the scans. Internal divisors remain separate.
    """
    from kinbot.molecular_symmetry import chemical_graph, reaction_atom_labels, rigid_rotation_maps
    species.sigma_ext_source = 'KinBot graph symmetry rules'
    atom_labels = reaction_atom_labels(species)
    _calculate_symmetry(species, external_atomid=atom_labels, internal_atomid=atom_labels)
    if getattr(species, 'hydrogen_bridges', ()):
        # Tree/ring rules do not count a shared-proton connection correctly.
        # Retain ordinary internal-rotor divisors; count whole-molecule proper
        # rotations using the existing geometry and atom-mapping machinery.
        from kinbot.hydrogen_bridges import rotational_symmetry, rotation_axis
        from kinbot.molecular_symmetry import graph_equivalence_classes
        view = copy.copy(species)
        view.bonds = [np.asarray(species.bond)]
        labels = graph_equivalence_classes(species)
        _calculate_symmetry(view, external_atomid=labels, internal_atomid=labels)
        for first in range(species.natom):
            for second in range(first+1, species.natom):
                if species.bond[first, second] and rotation_axis(species, first, second):
                    species.sigma_int[first][second] = view.sigma_int[first][second]
                    species.sigma_int[second][first] = view.sigma_int[second][first]
        species.sigma_ext = rotational_symmetry(species)
        species.sigma_ext_source = 'KinBot hydrogen-bridge rotations'
        return
    labels = configured_external_labels(species)
    if labels is not None:
        view = copy.copy(species)
        classes = {}
        combined = [classes.setdefault((a, b), len(classes))
                    for a, b in zip(atom_labels, labels)]
        _calculate_symmetry(view, external_atomid=combined, internal_atomid=atom_labels)
        species.sigma_ext = min(species.sigma_ext, view.sigma_ext)
    if species.sigma_ext <= 1:
        return
    # A candidate dihedral or a failed scan does not replace a harmonic mode.
    projection = getattr(species, 'rotor_projection', None) or {}
    rank = projection.get('internal_rank', 0)
    scanned = (getattr(species, 'hir', None) is not None and rank > 0
               and len(species.freq) - len(species.reduced_freqs) == rank)
    rigid_saddle = getattr(species, 'wellorts', 0) and not scanned
    if rigid_saddle or not nx.is_connected(chemical_graph(species)):
        rotations = rigid_rotation_maps(species, labels=labels)
        species.sigma_ext = min(species.sigma_ext, len(rotations))
        species.sigma_ext_source = 'KinBot graph symmetry capped by whole-structure rotations'


def _top_order(labels):
    """Number of equivalent substituents that a rotation can exchange."""
    return len(labels) if len(set(labels)) == 1 else 1


def _calculate_symmetry(species, external_atomid=None, internal_atomid=None):
    """
    Calculate the symmetry numbers (external and internal) and
    the number of optical isomers of a molecule based on some
    heuristics for atom-centered symmetry, bond-centered
    symmetry and ring-centered symmetry.

    TODO:
    * Symmetry along consecutive double bonds is not well perceived
    """
    natom = species.natom
    external_atomid = species.atomid if external_atomid is None else external_atomid
    internal_atomid = species.atomid if internal_atomid is None else internal_atomid

    sigma_ext = 1
    nopt = 1
    sigma_int = [[1 for i in range(natom)] for i in range(natom)]
    sigma_int_contrib = [1 for i in range(natom)]
    sigma_ext_contrib = [1 for i in range(natom)]

    # get the number of optical isomers
    for at in range(natom):
        nei = get_neighbors(species,at)
        if len(nei) == 4:
            nei_atomid = sorted([species.atomid[ni] for ni in nei])
            if len(nei_atomid) == len(set(nei_atomid)):
                nopt = 2

    lin = start_linear(species,natom)

    # get all atom-centered symmetries
    for at in range(natom):
        if species.cycle[at] == 0:
            nei = get_neighbors(species,at)
            if len(nei) == 1:  # no symmetry contributions
                continue
            elif len(nei) == 2:
                if external_atomid[nei[0]] == external_atomid[nei[1]]:
                    linear = 0
                    for li in lin:
                        if at in li[1:-1]:
                            linear = 1
                    if not linear:
                        sigma_ext_contrib[at] = 2
            elif len(nei) == 3:
                if (external_atomid[nei[0]] == external_atomid[nei[1]] and
                external_atomid[nei[1]] == external_atomid[nei[2]]):
                    sigma_ext_contrib[at] = _threefold_atom_symmetry(species.geom, at, nei)
            elif len(nei) == 4:
                nei_atomid = sorted([external_atomid[ni] for ni in nei])
                if all([ati == nei_atomid[0] for ati in nei_atomid]):
                    sigma_ext_contrib[at] = 12
                elif any([nei_atomid.count(ati) == 3 for ati in nei_atomid]):
                    continue
                elif all([nei_atomid.count(ati) == 2 for ati in nei_atomid]):
                    sigma_ext_contrib[at] = 2
                elif any([nei_atomid.count(ati) == 2 for ati in nei_atomid]):
                    #not symmetric nor optically active
                    continue
                else:
                    continue
        sigma_ext *= sigma_ext_contrib[at]

    # internal rotational symmetry
    # both atoms can be in a cycle, but not in the same cycle
    for li in lin:
        i = li[0]
        cycle = []
        for cyc in species.cycle_chain:
            if i in cyc:
                cycle.extend(cyc)
        j = li[-1]
        if not j in cycle:
            nei1 = get_neighbors(species,i)
            nei1 = [internal_atomid[ni] for ni in nei1 if ni != li[1]]
            nei2 = get_neighbors(species,j)
            nei2 = [internal_atomid[ni] for ni in nei2 if ni != li[-2]]
            if len(nei1) > 0 and len(nei2) > 0:
                s1 = _top_order(nei1)
                s2 = _top_order(nei2)
                if any([all([bi[li[ai]][li[ai+1]] == 1 for bi in species.bonds]) for ai in range(len(li)-1)]): # single bond in all resonance isomers
                    if sigma_ext_contrib[i] > 1:
                        sigma_int[i][j] = s2
                    elif sigma_ext_contrib[j] > 1:
                        sigma_int[i][j] = s1
                    else:
                        sigma_int[i][j] = lcm(s1,s2)
                if any([any([bi[li[ai]][li[ai+1]] == 1 for bi in species.bonds]) for ai in range(len(li)-1)]): # single bond in all resonance isomers
                    #this info is used to decide whether a ring has external symmetry, see below
                    sigma_int_contrib[i] *= s1
                    sigma_int_contrib[j] *= s2

    # The abstraction rotor omits the transferring H. Its donor--abstractor
    # axis can be bent at H, so it need not occur in the linear bond chains.
    changes = getattr(species, 'reac_bond', None)
    if getattr(species, 'wellorts', 0) and np.shape(changes) == (natom, natom):
        for _, i, j, _ in species.dihed:
            if species.bond[i][j]:
                continue
            transfer = [h for h in get_neighbors(species, i) if species.atom[h] == 'H'
                        and changes[i][h] * changes[j][h] < 0]
            if len(transfer) == 1:
                s1, s2 = (_top_order([internal_atomid[k] for k in get_neighbors(species, center)
                                      if k != transfer[0]]) for center in (i, j))
                sigma_int[i][j] = sigma_int[j][i] = lcm(s1, s2)

    # get all bond-centered symmetries
    for li in lin:
        i = li[0]
        j = li[-1]
        cycle = []
        for cyc in species.cycle_chain:
            if i in cyc:
                cycle.extend(cyc)
        if external_atomid[i] == external_atomid[j] and not j in cycle:
            sigma_ext *= 2

        if species.cycle[i] == 0 and species.cycle[j] == 0 and sigma_ext_contrib[i] == 1 and sigma_ext_contrib[j] == 1:
            nei1 = get_neighbors(species,i)
            nei1 = [external_atomid[ni] for ni in nei1 if ni != li[1]]
            nei2 = get_neighbors(species,j)
            nei2 = [external_atomid[ni] for ni in nei2 if ni != li[-2]]

            if len(nei1) == 0 and len(nei2) > 1 and all([ati == nei2[0] for ati in nei2]):
                #if all the neighbors of j are the same, it should have been taken into account earlier
                nei = get_neighbors(species,j)
                nei = [external_atomid[ni] for ni in nei]
                if not all([ati == nei[0] for ati in nei]):
                    sigma_ext *= len(nei2)
            elif len(nei2) == 0 and len(nei1) > 1 and all([ati == nei1[0] for ati in nei1]):
                #if all the neighbors of i are the same, it should have been taken into account earlier
                nei = get_neighbors(species,i)
                nei = [external_atomid[ni] for ni in nei]
                if not all([ati == nei[0] for ati in nei]):
                    sigma_ext *= len(nei1)
            elif all([ati == nei1[0] for ati in nei1]) and all([ati == nei2[0] for ati in nei2]):
                if len(nei1) == len(nei2) and len(nei1) > 0:
                    sigma_ext *= len(nei1)

    # get all ring-centered symmetries
    cyc_syms = [1 for cyc in species.cycle_chain]
    for index,cyc in enumerate(species.cycle_chain):
        #if any atom on the ring has a contribution to internal symmetry, do not take the current ring
        #into account for external symmetry
        if not sum([sigma_int_contrib[ci] > 1 for ci in cyc]) == 1:
            cyc_atomid = [external_atomid[ci] for ci in cyc]
            symm = 0
            for i in range(len(cyc)):
                new_order = np.roll(np.array(cyc_atomid), -i)
                if all([cyc_atomid[at] == new_order[at] for at in range(len(cyc))]):
                    symm += 1
                new_order_reversed = np.roll(np.array(cyc_atomid[::-1]), -i)
                if all([cyc_atomid[at] == new_order_reversed[at] for at in range(len(cyc))]):
                    symm += 1
            # additional patch: if an atom has two identical neighbors
            # along the ring, but two distinct neighbors outside the ring
            # the symmetry number needs to be divided by 2
            if symm > 1:
                divide = 1
                for at in cyc:
                    nei = get_neighbors(species, at)
                    cyc_nei = [ni for ni in nei if ni in cyc]
                    other_nei = [ni for ni in nei if ni not in cyc]
                    if len(other_nei) > 1:
                        if external_atomid[cyc_nei[0]] == external_atomid[cyc_nei[1]]:
                            if not all([external_atomid[other_nei[0]] == external_atomid[oi] for oi in other_nei]):
                                divide = 2
                symm /= divide
            if symm > 0:
                cyc_syms[index] = symm
    # in the case of fused rings, only keep the largest component of all fused rings
    sigma_ext *= cycle_contribs(species.cycle_chain,cyc_syms)

    species.sigma_ext = sigma_ext
    species.sigma_int = sigma_int
    species.nopt = nopt


def cycle_contribs(cycs,cyc_syms):
    """
    In the cae of isolated cycles, use this factor directly
    In the case of fused rings, only take the maximum contribution
    of all fused rings
    """
    contrib = 1
    visited = [-1 for cyc in cycs]
    for index,cyc in enumerate(cycs):
        ats = cyc[:]
        if visited[index] ==-1:
            visited[index] = 1
            max = cyc_syms[index]
            for i2,cyc2 in enumerate(cycs):
                if not index == i2:
                    if visited[i2] ==-1:
                        if fused(ats,cyc2):
                            visited[i2] = 1
                            if cyc_syms[i2] > max:
                                max = cyc_syms[i2]
                            for at in cyc2:
                                if at not in ats:
                                    ats.append(at)
            contrib *= max
    return contrib

def fused(cyc1,cyc2):
    return len(list(set(cyc1) & set(cyc2))) > 1

def start_linear(species,natom):
    """
    Get all the 'neighbors' of i which are connected to i via
    one or a set of linear bonds. 
    
    This includes 
    * all direct bonds if they are not part of a linear system
    * all sets of consecutive double bonds
    * all sets of alternating triple and single bonds
    
    Only look at indices larger than i, as the other bonds have been considered with lower 
    indices
    """
    lin = []
    
    for i in range(natom - 1):
        for j in range(i+1,natom):
            if species.bond[i][j] > 0:
                if len(get_neighbors(species,j)) == 2:
                    k = [ni for ni in get_neighbors(species,j) if ni != i][0]
                    if geometry.calc_angle(species.geom[i],species.geom[j],species.geom[k]) > np.pi * 175. / 180.:
                        new_lin = get_linear(species,[i,j,k],natom)
                        new = 1
                        for li in lin:
                            if all([ni in li for ni in new_lin]):
                                new = 0
                        if new:
                            lin.append(new_lin)
    
    for i in range(natom - 1):
        for j in range(i+1,natom):
            if species.bond[i][j] > 0:
                new = 1
                for li in lin:
                    if i in li and j in li:
                        new = 0
                if new:
                    lin.append([i,j])
    return lin

def get_linear(species,visited,natom):
    for j in range(natom):
        if j not in visited:
            if species.bond[visited[-1]][j] > 0:
                if geometry.calc_angle(species.geom[visited[-2]],species.geom[visited[-1]],species.geom[j]) > np.pi * 175. / 180.:
                    visited.append(j)
                    return get_linear(species,visited,natom)
            if species.bond[visited[0]][j] > 0:
                if geometry.calc_angle(species.geom[visited[1]],species.geom[visited[0]],species.geom[j]) > np.pi * 175. / 180.:
                    visited.insert(0,j)
                    return get_linear(species,visited,natom)
    return visited
    
def lcm(x, y):
   if x > y:
       z = x
   else:
       z = y

   while(True):
       if((z % x == 0) and (z % y == 0)):
           lcm = z
           break
       z += 1

   return lcm

def get_neighbors(species,at):
    """
    Get the neighbors of atom at in species
    """
    return [i for i,b in enumerate(species.bond[at]) if b > 0]
    
def main():
    """
    Calculate the total rotational symmetry number 
    Calculate the number of optical isomers
    """

if __name__ == "__main__":
    main()
