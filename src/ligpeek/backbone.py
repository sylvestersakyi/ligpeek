"""Peptide-connected paths and frame-resolved DSSP on the complete receptor backbone."""

import mdtraj as md
import numpy as np
from MDAnalysis.lib.distances import minimize_vectors

NAMES = ("N", "CA", "C", "O")


class Backbone:
    def __init__(self, ref, mol, protein_indices, pocket_residues):
        atoms = ref.atoms[protein_indices]
        names = atoms.names
        groups = atoms.resindices
        residues = {}
        for rid in np.unique(groups):
            ids = np.flatnonzero(groups == rid)
            by_name = {name: ids[names[ids] == name] for name in NAMES}
            if all(len(indices) == 1 for indices in by_name.values()):
                residues[int(rid)] = [int(by_name[name][0]) for name in NAMES]
        peptides = set()
        for bond in mol.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if names[a] == "N":
                a, b = b, a
            if names[a] == "C" and names[b] == "N" and groups[a] != groups[b]:
                peptides.add((int(groups[a]), int(groups[b])))
        paths = []
        for rid in residues:
            if not paths or (paths[-1][-1], rid) not in peptides:
                paths.append([])
            paths[-1].append(rid)

        self.topology = md.Topology()
        self.rids = []
        self.segments = []
        self.paths = []
        self.context = set()
        ids = []
        for path in paths:
            chain = self.topology.add_chain()
            start = len(self.rids)
            visible = set()
            for j, rid in enumerate(path):
                residue = self.topology.add_residue(ref.residues[rid].resname, chain)
                for name in NAMES:
                    self.topology.add_atom(
                        name, md.element.get_by_symbol(name[0]), residue
                    )
                ids.extend(protein_indices[residues[rid]])
                if rid in pocket_residues:
                    visible.update(range(max(0, j - 4), min(len(path), j + 5)))
            self.rids.extend(path)
            self.segments.append(slice(start, start + len(path)))
            for j in sorted(visible):
                if j - 1 not in visible:
                    self.paths.append([])
                self.paths[-1].append(path[j])
                self.context.add(path[j])
        self.indices = np.asarray(ids, dtype=int).reshape(-1, 4)
        lookup = {rid: i for i, rid in enumerate(self.rids)}
        self.visible = [lookup[rid] for path in self.paths for rid in path]

    def assign(self, ts):
        if not self.visible:
            return ""
        xyz = ts.positions[self.indices].astype(float)
        box = ts.dimensions
        if box is not None:
            # Unwrap backbone atoms and consecutive peptide units before DSSP.
            ca = xyz[:, 1].copy()
            local = minimize_vectors((xyz - ca[:, None]).reshape(-1, 3), box)
            xyz = local.reshape(xyz.shape)
            origin = ca[self.visible[0]]
            for segment in self.segments:
                anchors = ca[segment]
                distances = minimize_vectors(anchors - origin, box)
                anchor = np.argmin(np.linalg.norm(distances, axis=1))
                steps = minimize_vectors(np.diff(anchors, axis=0), box)
                chain = np.vstack((np.zeros(3), np.cumsum(steps, axis=0)))
                chain += origin + distances[anchor] - chain[anchor]
                xyz[segment] += chain[:, None]
        trajectory = md.Trajectory(xyz.reshape(1, -1, 3) / 10, self.topology)
        return "".join(md.compute_dssp(trajectory)[0, self.visible])
