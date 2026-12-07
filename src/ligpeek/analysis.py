"""Stream frame-resolved contact observations and uninterrupted sampled runs to disk."""

import csv
import hashlib
import json
from collections import Counter
from contextlib import ExitStack
from importlib.metadata import version

import MDAnalysis as mda
import numpy as np

from . import __version__
from .chemistry import prepare_ligand, prepare_protein
from .contacts import RULES, ContactDetector, Partner
from .mapping import ReviewError, load_sdf
from .reader import _source_time, _values, map_ligand, open_trajectory
from .tables import write_analysis_page


FAMILIES = tuple(dict.fromkeys(family for family, _, _ in RULES.values()))
IDENTITY = (
    "contact_id",
    "interaction",
    "subtype",
    "rule",
    "ligand_sdf_atoms",
    "ligand_atoms",
    "ligand_topology_indices",
    "donor_hydrogen_topology_index",
    "donor_hydrogen_sdf_atom",
    "receptor_chain",
    "receptor_segid",
    "receptor_resname",
    "receptor_resid",
    "receptor_icode",
    "receptor_resindex",
    "receptor_atoms",
    "receptor_topology_indices",
)
METRICS = (
    "distance_A",
    "DHA_angle_deg",
    "plane_angle_deg",
    "normal_centroid_angle_deg",
    "intersect_distance_A",
)
EVENT = ("first_frame", "last_frame", "first_time_ps", "last_time_ps", "observations")


def csv_table(stack, path, fields):
    writer = csv.DictWriter(
        stack.enter_context(path.open("w", newline="")), fieldnames=fields
    )
    writer.writeheader()
    return writer


def join(values):
    return " ".join(str(v) for v in values if v is not None)


def acute(angle):
    if angle is None:
        return None
    return round(min(angle, 180 - angle), 5)


class ObservationLabels:
    def __init__(self, ref, receptor, lig_ids, rec_ids, sdf_numbers):
        self.lig_ids = lig_ids
        self.rec_ids = rec_ids
        self.sdf = sdf_numbers
        self.names = ref.atoms.names
        self.residues = {}
        for residue in receptor.residues:
            self.residues[residue.ix] = {
                "receptor_chain": str(_values(residue.atoms, "chainIDs")[0]),
                "receptor_segid": str(_values(residue.atoms, "segids")[0]),
                "receptor_resname": residue.resname,
                "receptor_resid": int(residue.resid),
                "receptor_icode": str(_values(residue.atoms, "icodes")[0]),
                "receptor_resindex": int(residue.ix),
            }

    def row(self, group, rule, metadata):
        left = metadata["parent_indices"]["ligand"]
        right = metadata["parent_indices"]["protein"]
        lig = self.lig_ids[list(left)]
        rec = self.rec_ids[list(right)]
        family, subtype, _ = RULES[rule]
        ligand_anchor = left[:1] if family == "hydrogen-bond" else left
        hydrogen = (
            lig[1] if rule == "HBDonor" else rec[1] if rule == "HBAcceptor" else None
        )
        row = {
            "contact_id": f"{rule}|L{','.join(map(str, sorted(lig)))}|R{','.join(map(str, sorted(rec)))}",
            "interaction": family,
            "subtype": subtype,
            "rule": rule,
            "ligand_sdf_atoms": join(self.sdf[i] for i in ligand_anchor),
            "ligand_topology_indices": join(lig),
            "ligand_atoms": join(self.names[lig]),
            "donor_hydrogen_topology_index": hydrogen,
            "donor_hydrogen_sdf_atom": self.sdf[left[1]] if rule == "HBDonor" else None,
            **self.residues[group],
            "receptor_atoms": join(self.names[rec]),
            "receptor_topology_indices": join(rec),
            "distance_A": round(metadata["distance"], 6),
            "DHA_angle_deg": round(metadata["DHA_angle"], 5)
            if "DHA_angle" in metadata
            else None,
            "plane_angle_deg": acute(metadata.get("plane_angle")),
            "normal_centroid_angle_deg": acute(
                metadata.get("normal_to_centroid_angle")
            ),
            "intersect_distance_A": round(metadata["intersect_distance"], 6)
            if "intersect_distance" in metadata
            else None,
        }
        return row


class EventRuns:
    def __init__(self, writer):
        self.active = {}
        self.writer = writer
        self.count = 0

    def record(self, rows, frame, time):
        present = set()
        for row in rows:
            key = row["contact_id"]
            present.add(key)
            if key not in self.active:
                self.active[key] = {
                    **{k: row[k] for k in IDENTITY},
                    "first_frame": frame,
                    "first_time_ps": time,
                    "observations": 0,
                }
            run = self.active[key]
            run.update(
                last_frame=frame,
                last_time_ps=time,
                observations=run["observations"] + 1,
            )
        for key in sorted(self.active.keys() - present):
            self.writer.writerow(self.active.pop(key))
            self.count += 1


def input_digests(args):
    paths = {
        "structure": args.structure,
        "topology": args.topology or args.structure,
        "trajectory": args.trajectory,
        "ligand_sdf": args.ligand_sdf,
    }
    unique = {}
    for path in set(p.resolve() for p in paths.values()):
        with path.open("rb") as stream:
            unique[path] = hashlib.file_digest(stream, "sha256").hexdigest()
    return {role: unique[path.resolve()] for role, path in paths.items()}


def analyze(args, stage):
    topfile = args.topology or args.structure
    sdf = load_sdf(args.ligand_sdf)
    with ExitStack() as stack:
        ref = mda.Universe(str(topfile), str(args.structure), to_guess=())
        stack.callback(ref.trajectory.close)
        elements, bound, assignment = map_ligand(
            ref, args.structure, args.topology, sdf, args.select, args.atom_map
        )
        protein = ref.select_atoms("protein").difference(bound)
        lig_mol, lig_ids, sdf_numbers, missing_h = prepare_ligand(
            sdf, assignment, bound, elements
        )
        prot_mol, rec_ids, bond_source = prepare_protein(
            ref, topfile, protein, elements
        )
        detector = ContactDetector(
            Partner(lig_mol, np.zeros(len(lig_ids), dtype=int)),
            Partner(prot_mol, ref.atoms.resindices[rec_ids]),
        )
        labels = ObservationLabels(ref, protein, lig_ids, rec_ids, sdf_numbers)
        reader = stack.enter_context(
            open_trajectory(topfile, args.trajectory, len(ref.atoms))
        )
        stop = len(reader) if args.stop is None else args.stop
        if not (0 <= args.start < stop <= len(reader)) or args.stride < 1:
            raise ReviewError(
                f"Require 0 <= start < stop <= {len(reader)} and stride >= 1."
            )
        summary = {
            "schema_version": 1,
            "input_sha256": input_digests(args),
            "source_frames": len(reader),
            "start_inclusive": args.start,
            "stop_exclusive": stop,
            "stride": args.stride,
            "frames_analyzed": 0,
            "contact_observations": 0,
            "first_time_ps": None,
            "last_time_ps": None,
            "periodic_frames": 0,
            "files": {
                key: str(path)
                for key, path in (
                    ("structure", args.structure),
                    ("topology", topfile),
                    ("trajectory", args.trajectory),
                    ("ligand_sdf", args.ligand_sdf),
                )
            },
            "ligand": {
                "name": sdf.GetProp("_Name").strip() or args.ligand_sdf.stem,
                "resname": bound.residues[0].resname,
                "resid": int(bound.residues[0].resid),
                "resindex": int(bound.residues[0].ix),
                "chain": str(_values(bound, "chainIDs")[0]),
                "segid": str(_values(bound, "segids")[0]),
                "selection": args.select,
                "mapping": assignment.method,
                "mapping_note": assignment.hydrogen_note,
                "net_formal_charge": sum(
                    a.GetFormalCharge() for a in lig_mol.GetAtoms()
                ),
                "donor_sites_without_hydrogen_coordinates_sdf": missing_h,
            },
            "protein": {
                "selection": "protein excluding the selected ligand",
                "residues": len(protein.residues),
                "bonds": bond_source,
                "chemistry": "MDAnalysis RDKit bond-order and formal-charge inferrer on the whole protein",
            },
            "geometry": {
                "distance": "angstrom",
                "time": "ps as reported by the input reader, blank if unavailable",
                "angle": "degrees, ring angles folded to 0 through 90",
                "periodicity": "Bond-based reconstruction within residues and ligand, minimum-image atom or centroid distances in each stored unit cell. Cartesian distances when cell absent",
            },
            "numbering": "SDF atoms start at 1. Topology, residue and original trajectory indices start at 0.",
            "rules": {
                rule: {"interaction": family, "subtype": subtype, "parameters": params}
                for rule, (family, subtype, params) in RULES.items()
            },
            "chemistry_patterns": "ProLIF 2.2.3 default SMARTS for the listed rules. All matches on the full protein and SDF chemistry graphs.",
            "software": {
                p: version(p)
                for p in ("prolif", "MDAnalysis", "rdkit", "numpy", "networkx", "openmm")
            },
            "observations_by_type": dict.fromkeys(FAMILIES, 0),
            "frames_by_type": dict.fromkeys(FAMILIES, 0),
        }
        summary["software"]["ligpeek"] = __version__
        atom_map = csv_table(
            stack,
            stage / "atom-map.csv",
            ["sdf_atom", "topology_index", "atom_name", "element"],
        )
        for number, idx in zip(sdf_numbers, lig_ids, strict=True):
            atom_map.writerow(
                dict(
                    sdf_atom=number,
                    topology_index=idx,
                    atom_name=labels.names[idx],
                    element=elements[idx],
                )
            )
        frames = csv_table(
            stack,
            stage / "frames.csv",
            ("frame_index", "time_ps", "stored_step", "contacts", *FAMILIES),
        )
        contacts = csv_table(
            stack,
            stage / "contacts.csv",
            ("frame_index", "time_ps", *IDENTITY, *METRICS),
        )
        runs = EventRuns(csv_table(stack, stage / "events.csv", (*EVENT, *IDENTITY)))
        for ts in reader[args.start : stop : args.stride]:
            t, frame = _source_time(ts), int(ts.frame)
            hits = detector.frame(
                ts.positions[lig_ids], ts.positions[rec_ids], ts.dimensions
            )
            rows = [labels.row(*hit) for hit in hits]
            counts = Counter(row["interaction"] for row in rows)
            for row in rows:
                contacts.writerow(dict(frame_index=frame, time_ps=t, **row))
            frames.writerow(
                dict(
                    frame_index=frame,
                    time_ps=t,
                    stored_step=ts.data.get("step"),
                    contacts=len(rows),
                    **{k: counts[k] for k in FAMILIES},
                )
            )
            runs.record(rows, frame, t)
            for family, n in counts.items():
                summary["observations_by_type"][family] += n
                summary["frames_by_type"][family] += 1
            if not summary["frames_analyzed"]:
                summary["first_time_ps"] = t
            summary["last_time_ps"] = t
            summary["periodic_frames"] += int(ts.dimensions is not None)
            summary["frames_analyzed"] += 1
            summary["contact_observations"] += len(rows)
        if summary["frames_analyzed"] != len(range(args.start, stop, args.stride)):
            raise ReviewError(
                "The trajectory ended before the requested frame range was read."
            )
        runs.record([], None, None)
        summary["contact_runs"] = runs.count
    (stage / "analysis.json").write_text(json.dumps(summary, indent=2) + "\n")
    write_analysis_page(stage, summary)
    return summary
