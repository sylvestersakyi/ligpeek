"""ProLIF chemistry and geometry evaluated on the actual saved coordinates."""

from collections import defaultdict

import numpy as np
from MDAnalysis.lib.distances import capped_distance, minimize_vectors
from MDAnalysis.lib.mdamath import triclinic_vectors
from prolif import Fingerprint
from prolif.interactions import FaceToFace

from .mapping import ReviewError


RULES = {
    "HBAcceptor": (
        "hydrogen-bond",
        "ligand-acceptor",
        {"distance": 3.5, "DHA_angle": (130, 180)},
    ),
    "HBDonor": (
        "hydrogen-bond",
        "ligand-donor",
        {"distance": 3.5, "DHA_angle": (130, 180)},
    ),
    "Hydrophobic": ("hydrophobic", "atom-pair", {"distance": 4.5}),
    "Cationic": ("salt-bridge", "ligand-cation", {"distance": 4.5}),
    "Anionic": ("salt-bridge", "ligand-anion", {"distance": 4.5}),
    "FaceToFace": (
        "pi-stacking",
        "face-to-face",
        {
            "distance": 5.5,
            "plane_angle": (0, 35),
            "normal_to_centroid_angle": (0, 33),
        },
    ),
    "EdgeToFace": (
        "pi-stacking",
        "edge-to-face",
        {
            "distance": 6.5,
            "plane_angle": (50, 90),
            "normal_to_centroid_angle": (0, 30),
            "intersect_radius": 1.5,
        },
    ),
}


class ResidueFeatures:
    """ProLIF's residue interface, with SMARTS matched on the uncut chemistry graph."""

    def __init__(self, parent, group, indices):
        self.parent = parent
        self.group = group
        self.indices = indices
        self.xyz = None

    def GetSubstructMatches(self, pattern):
        return self.parent.matches(pattern).get(self.group, ())

    def GetAtomWithIdx(self, index):
        return self.parent.mol.GetAtomWithIdx(int(self.indices[index]))


class Partner:
    def __init__(self, mol, groups):
        self.mol = mol
        self.groups = np.asarray(groups, dtype=int)
        self.local = np.empty(len(self.groups), dtype=int)
        self.views = {}
        for group in np.unique(self.groups):
            ids = np.flatnonzero(self.groups == group)
            self.views[group] = ResidueFeatures(self, group, ids)
            self.local[ids] = np.arange(len(ids))
        self._matches = {}
        for atom in mol.GetAtoms():
            atom.SetUnsignedProp("mapindex", atom.GetIdx())
        self.heavy = np.array(
            [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1], dtype=int
        )
        # Include ring centers as search points so a centroid cutoff never depends on an atom cutoff.
        rings = set()
        for pattern in FaceToFace().pi_ring:
            for group, matches in self.matches(pattern).items():
                ids = self.views[group].indices
                rings.update(tuple(sorted(ids[list(match)])) for match in matches)
        self.rings = [
            np.array([r for r in sorted(rings) if len(r) == n], dtype=int)
            for n in sorted({len(r) for r in rings})
        ]
        self.point_groups = np.concatenate(
            [self.groups[self.heavy], *(self.groups[r[:, 0]] for r in self.rings)]
        )
        self.bond_levels = self._bond_levels()

    def matches(self, pattern):
        if pattern not in self._matches:
            by_group = defaultdict(list)
            for match in self.mol.GetSubstructMatches(pattern, maxMatches=0):
                group = self.groups[match[0]]
                if all(self.groups[i] == group for i in match):
                    by_group[group].append(tuple(int(self.local[i]) for i in match))
            self._matches[pattern] = by_group
        return self._matches[pattern]

    def _bond_levels(self):
        # One tree per residue. Batch equal depths so making the protein residues
        # whole requires a handful of vector operations per frame.
        roots = [view.indices[0] for view in self.views.values()]
        seen = set(roots)
        levels = []
        while roots:
            parents, children = [], []
            for i in roots:
                for atom in self.mol.GetAtomWithIdx(int(i)).GetNeighbors():
                    j = atom.GetIdx()
                    if j not in seen and self.groups[i] == self.groups[j]:
                        seen.add(j)
                        parents.append(i)
                        children.append(j)
            if children:
                levels.append((np.asarray(parents), np.asarray(children)))
            roots = children
        if len(seen) != len(self.groups):
            raise ReviewError(
                "An analyzed residue contains disconnected atoms. Check the residue selection and bonds."
            )
        return levels

    def whole(self, positions, box):
        xyz = np.asarray(positions, dtype=float)
        if not np.isfinite(xyz).all():
            raise ReviewError("Non-finite ligand or protein coordinates.")
        if box is None:
            return xyz
        result = xyz.copy()
        for parent, child in self.bond_levels:
            result[child] = result[parent] + minimize_vectors(
                xyz[child] - xyz[parent], box
            )
        return result

    def points(self, xyz):
        return np.concatenate(
            [xyz[self.heavy], *(xyz[r].mean(axis=1) for r in self.rings)]
        )


class ContactDetector:
    def __init__(self, ligand, protein):
        self.ligand = ligand
        self.protein = protein
        self.fingerprint = Fingerprint(
            list(RULES),
            parameters={rule: params for rule, (_, _, params) in RULES.items()},
            count=True,
        )
        self.search_radius = (
            max(params["distance"] for _, _, params in RULES.values()) + 1e-4
        )

    def _candidates(self, lig, rec, box):
        lp, rp = self.ligand.points(lig), self.protein.points(rec)
        pairs = capped_distance(
            lp, rp, self.search_radius, box=box, return_distances=False
        )
        if not len(pairs):
            return {}
        groups = self.protein.point_groups[pairs[:, 1]]
        if box is None:
            return {g: [np.zeros(3)] for g in np.unique(groups)}
        cell = triclinic_vectors(box, dtype=np.float64)
        delta = rp[pairs[:, 1]] - lp[pairs[:, 0]]
        translations = minimize_vectors(delta, box) - delta
        lattice = np.rint(translations @ np.linalg.inv(cell)).astype(int)
        images = defaultdict(list)
        for row in np.unique(np.column_stack((groups, lattice)), axis=0):
            images[row[0]].append(row[1:] @ cell)
        return images

    def frame(self, ligand_positions, protein_positions, box):
        if box is not None and (
            not np.isfinite(box).all() or np.linalg.det(triclinic_vectors(box)) <= 0
        ):
            raise ReviewError("Invalid periodic unit cell.")
        lig = self.ligand.whole(ligand_positions, box)
        rec = self.protein.whole(protein_positions, box)
        view = next(iter(self.ligand.views.values()))
        view.xyz = lig[view.indices]
        hits = {}
        for group, translations in self._candidates(lig, rec, box).items():
            partner = self.protein.views[group]
            for shift in translations:
                partner.xyz = rec[partner.indices] + shift
                for rule, matches in self.fingerprint.metadata(view, partner).items():
                    for metadata in matches:
                        left = metadata["parent_indices"]["ligand"]
                        right = metadata["parent_indices"]["protein"]
                        if len(translations) > 1:
                            if RULES[rule][0] == "pi-stacking":
                                d = rec[list(right)].mean(axis=0) - lig[
                                    list(left)
                                ].mean(axis=0)
                            else:
                                d = rec[right[0]] - lig[left[0]]
                            shortest = np.linalg.norm(
                                minimize_vectors(d[None, :], box)[0]
                            )
                            if metadata["distance"] > shortest + 1e-5:
                                continue
                        key = (rule, tuple(sorted(left)), tuple(sorted(right)))
                        if (
                            key not in hits
                            or metadata["distance"] < hits[key][2]["distance"]
                        ):
                            hits[key] = (group, rule, metadata)
        return [hits[key] for key in sorted(hits)]
