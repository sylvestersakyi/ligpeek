"""Read reference/topology identities and stream trajectory metadata in source order."""

import csv
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import MDAnalysis as mda
import numpy as np
from MDAnalysis.exceptions import NoDataError
from MDAnalysis.lib.distances import distance_array, minimize_vectors
from rdkit import Chem

from .mapping import ReviewError, assign_atoms, load_sdf


def _values(group, attr, default=""):
    try:
        return np.asarray(getattr(group, attr))
    except (NoDataError, AttributeError):
        return np.full(len(group), default, dtype=object)


def _identity_elements(universe, structure, topology):
    atoms = universe.atoms
    elements = _values(atoms, "elements").astype(object)
    if topology and structure.suffix.lower() in {".pdb", ".ent", ".gro", ".mol2", ".pqr"}:
        coords = mda.Universe(str(structure), to_guess=())
        try:
            for prop in ("names", "resnames", "resindices"):
                if not np.array_equal(getattr(atoms, prop), getattr(coords.atoms, prop)):
                    raise ReviewError(
                        "Reference structure and topology disagree on atom names or residue order."
                    )
            # A consistent renumbering is common across formats. When both inputs use
            # the same labels, a permutation of them can swap identical ligand copies.
            for prop in ("resids", "chainIDs", "icodes"):
                left = _values(atoms, prop)
                right = _values(coords.atoms, prop)
                if np.array_equal(np.unique(left), np.unique(right)) and not np.array_equal(
                    left, right
                ):
                    raise ReviewError(f"Reference structure and topology disagree on {prop} order.")
            # PSF and other simulation topologies can omit PDB chain labels and
            # insertion codes. The verified coordinate order lets us restore these.
            for prop, target, source in (
                ("chainIDs", atoms, coords.atoms),
                ("icodes", universe.residues, coords.residues),
            ):
                current = _values(target, prop).astype(object)
                labels = _values(source, prop)
                missing = current == ""
                known = ~missing & (labels != "")
                if np.any(missing & (labels != "")) and np.all(current[known] == labels[known]):
                    current[missing] = labels[missing]
                    universe.add_TopologyAttr(prop, current)
            # Some formats (e.g. PSF) have masses/types, while the reference PDB carries elements.
            extra = _values(coords.atoms, "elements")
            both = (elements != "") & (extra != "")
            if np.any(elements[both] != extra[both]):
                raise ReviewError("Reference structure and topology give conflicting elements.")
            elements[elements == ""] = extra[elements == ""]
        finally:
            coords.trajectory.close()
    return np.array([str(e).strip().capitalize() for e in elements])


def _choose_ligand(universe, mol, elements, selection):
    if selection:
        atoms = universe.select_atoms(selection)
        if len(atoms.residues) != 1 or len(atoms) != len(atoms.residues[0].atoms):
            raise ReviewError(
                "Select one entire ligand residue. Use resindex to distinguish copies."
            )
        return atoms

    target = Counter(a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() != 1)
    candidates = []
    for res in universe.residues:
        if len(res.atoms) >= sum(target.values()):
            if Counter(e for e in elements[res.atoms.indices] if e != "H") == target:
                candidates.append(res)
    if len(candidates) != 1:
        labels = ", ".join(f"{r.resname} {r.resid} (resindex {r.ix})" for r in candidates[:12])
        raise ReviewError(
            "Choose one complete ligand with --select; matching residues: " + (labels or "none")
        )
    return candidates[0].atoms


def _bond_pairs(atoms):
    try:
        return [tuple(map(int, edge)) for edge in atoms.bonds.indices]
    except NoDataError:
        return []


def _source_time(ts):
    # Some readers synthesize 1 ps/frame in the absence of recorded times.
    # XTC stores an explicit time. DCD's reader sets time from its header.
    value = ts.data.get("time")
    if value is None:
        return None
    if not np.isfinite(value):
        raise ReviewError(f"Non-finite simulation time at frame {ts.frame}.")
    return float(value)


@contextmanager
def open_trajectory(topfile, trajectory, expected_atoms):
    with TemporaryDirectory(prefix="ligpeek-reader-") as temp:
        # MDAnalysis caches XDR offsets beside the path it opened. Keep input directories read-only.
        link = Path(temp) / trajectory.name
        link.symlink_to(trajectory.resolve(strict=True))
        mobile = mda.Universe(str(topfile), str(link), to_guess=())
        try:
            if mobile.trajectory.n_atoms != expected_atoms:
                raise ReviewError("Trajectory and topology disagree on atom count.")
            yield mobile.trajectory
        finally:
            mobile.trajectory.close()


def _read_frames(topfile, trajectory, expected_atoms, csv_path, first_frame):
    with open_trajectory(topfile, trajectory, expected_atoms) as reader:
        nframes = len(reader)
        if not nframes:
            raise ReviewError("Trajectory contains no frames.")
        summary = {"count": 0, "first_ps": None, "last_ps": None, "stride_ps": None}
        pose = first_frame(reader[0])
        prev = None
        uniform = True
        with csv_path.open("w", newline="") as stream:
            table = csv.writer(stream)
            table.writerow(["frame_index", "time_ps", "stored_step"])
            for ts in reader:
                t = _source_time(ts)
                step = ts.data.get("step")
                table.writerow([int(ts.frame), t, step])
                if summary["count"] == 0:
                    summary["first_ps"] = t
                elif prev is None or t is None:
                    uniform = False
                elif summary["count"] == 1:
                    summary["stride_ps"] = t - prev
                elif summary["stride_ps"] is None or not np.isclose(
                    t - prev, summary["stride_ps"], rtol=1e-4, atol=1e-5
                ):
                    uniform = False
                prev = t
                summary["last_ps"] = t
                summary["count"] += 1
        if summary["count"] != nframes:
            raise ReviewError(
                f"Trajectory reports {nframes} frames but only {summary['count']} were read."
            )
        if not uniform or (summary["stride_ps"] is not None and summary["stride_ps"] <= 0):
            summary["stride_ps"] = None
        return summary, pose


def _unwrapped_ligand(mol, pairs, ts):
    pos = {i: ts.positions[j].astype(float) for i, j in pairs.items()}
    if ts.dimensions is None:
        return pos
    imaged = {}
    for root in pos:
        if root in imaged:
            continue
        imaged[root] = pos[root]
        pending = [root]
        while pending:
            i = pending.pop()
            for neighbor in mol.GetAtomWithIdx(i).GetNeighbors():
                k = neighbor.GetIdx()
                if k in pos and k not in imaged:
                    delta = minimize_vectors((pos[k] - pos[i])[None, :], ts.dimensions)[0]
                    imaged[k] = imaged[i] + delta
                    pending.append(k)
    return imaged


def _pocket_pose(ts, mol, pairs, protein_atoms, elements):
    positions = _unwrapped_ligand(mol, pairs, ts)
    heavy = [v for i, v in positions.items() if mol.GetAtomWithIdx(i).GetAtomicNum() != 1]
    center = np.mean(heavy or list(positions.values()), axis=0)
    if not np.isfinite(ts.positions).all():
        raise ReviewError("First saved frame contains non-finite coordinates.")
    # Draw complete nearby protein residues, using only source-frame coordinates.
    protein_xyz = ts.positions[protein_atoms.indices].astype(float) - center
    if ts.dimensions is not None and len(protein_xyz):
        protein_xyz = minimize_vectors(protein_xyz, ts.dimensions)
    ligand_xyz = np.asarray(heavy or list(positions.values())) - center
    nearby = np.any(distance_array(protein_xyz, ligand_xyz) <= 5, axis=1)
    keep = np.isin(protein_atoms.resindices, np.unique(protein_atoms.resindices[nearby]))
    atoms = protein_atoms[keep]
    xyz = protein_xyz[keep]
    pocket = [
        {
            "xyz": p.round(3).tolist(),
            "label": f"{a.resname}{a.resid} {a.name}",
            "element": str(elements[a.index]),
        }
        for a, p in zip(atoms, xyz, strict=True)
    ]
    # Intra-residue lines are display geometry only. They are not interaction assignments.
    pt = Chem.GetPeriodicTable()
    bonds = []
    for residue_index in np.unique(atoms.resindices):
        ids = np.flatnonzero(atoms.resindices == residue_index)
        radii = np.array([pt.GetRcovalent(str(elements[atoms[k].index])) for k in ids])
        dist = distance_array(xyz[ids], xyz[ids])
        a, b = np.where(
            np.triu((dist > 0.6) & (dist <= radii[:, None] + radii[None, :] + 0.25), k=1)
        )
        bonds.extend([[int(ids[i]), int(ids[j])] for i, j in zip(a, b, strict=True)])
    return (
        {i: (v - center).round(4).tolist() for i, v in positions.items()},
        pocket,
        bonds,
        int(len(np.unique(atoms.resindices))),
    )


def map_ligand(ref, structure, topology, mol, selection, atom_map):
    elements = _identity_elements(ref, structure, topology)
    atoms = _choose_ligand(ref, mol, elements, selection)
    if not all(elements[atoms.indices]):
        raise ReviewError(
            "Ligand elements are missing. Supply a labeled PDB reference with the topology."
        )
    assigned = assign_atoms(
        mol,
        atoms.indices,
        elements[atoms.indices],
        atoms.positions,
        _bond_pairs(atoms),
        ref.dimensions,
        atom_map,
    )
    return elements, atoms, assigned


def read_review(structure, topology, trajectory, sdf, selection, atom_map, frames_csv):
    mol = load_sdf(sdf)
    topfile = topology or structure
    ref = mda.Universe(str(topfile), str(structure), to_guess=())
    try:
        elements, atoms, assigned = map_ligand(ref, structure, topology, mol, selection, atom_map)
        protein = ref.select_atoms("protein")
        protein = protein[~np.isin(elements[protein.indices], ["H", ""])]
        frames, (positions, pocket, pocket_bonds, residue_count) = _read_frames(
            topfile,
            trajectory,
            len(ref.atoms),
            frames_csv,
            lambda ts: _pocket_pose(ts, mol, assigned.pairs, protein, elements),
        )
        residue = atoms.residues[0]
        records = []
        for i, j in sorted(assigned.pairs.items()):
            atom = ref.atoms[j]
            records.append(
                {
                    "sdf_atom": i + 1,
                    "topology_index": j,
                    "atom_name": atom.name,
                    "element": str(elements[j]),
                    "xyz": positions[i],
                }
            )
        return mol, {
            "schema_version": 1,
            "ligand": mol.GetProp("_Name").strip() or sdf.stem,
            "resname": residue.resname,
            "resid": int(residue.resid),
            "resindex": int(residue.ix),
            "chain": str(_values(atoms, "chainIDs")[0]) or str(residue.segid),
            "method": assigned.method,
            "hydrogen_note": assigned.hydrogen_note,
            "system_atoms": len(ref.atoms),
            "frames": frames,
            "atoms": records,
            "ligand_bonds": [
                [b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1]
                for b in mol.GetBonds()
                if b.GetBeginAtomIdx() in positions and b.GetEndAtomIdx() in positions
            ],
            "pocket_atoms": pocket,
            "pocket_bonds": pocket_bonds,
            "pocket_residues": residue_count,
            "files": {
                "structure": structure.name,
                "topology": topfile.name,
                "trajectory": trajectory.name,
                "ligand": sdf.name,
            },
        }
    finally:
        ref.trajectory.close()
