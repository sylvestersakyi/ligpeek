"""Audit an exported player against the Stage 2 tables and original XTC coordinates."""

import argparse
import csv
import json
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

import mdtraj as md
import numpy as np

from player_data import read_manifest, read_chunk


def angle(a, b):
    return np.degrees(
        np.arccos(
            np.clip(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)), -1, 1)
        )
    )


def check_observation(obs, c, xyz, ref):
    a, b = xyz[c["ligand"]].astype(float), xyz[c["receptor"]].astype(float)
    if len(obs) > 6:
        b += obs[6]
    metrics = dict(distance_A=np.linalg.norm(a[0] - b[0]))
    if c["family"] == "hydrogen-bond":
        d, h, acc = (a[0], a[1], b[0]) if c["rule"] == "HBDonor" else (b[0], b[1], a[0])
        metrics["DHA_angle_deg"] = angle(d - h, acc - h)
    if c["family"] == "pi-stacking":
        ca, cb = a.mean(axis=0), b.mean(axis=0)
        delta = cb - ca
        n = np.cross(a[0] - ca, a[1] - ca)
        m = np.cross(b[0] - cb, b[1] - cb)

        def acute(v):
            return min(v, 180 - v)

        aa, ab = acute(angle(n, delta)), acute(angle(m, -delta))
        face = c["rule"] == "FaceToFace"
        metrics.update(
            distance_A=np.linalg.norm(delta),
            plane_angle_deg=acute(angle(n, m)),
            normal_centroid_angle_deg=aa if aa <= (33 if face else 30) else ab,
        )
        if not face:
            point = np.linalg.lstsq(
                np.stack([n, m]), [0, np.dot(m, delta)], rcond=None
            )[0]
            metrics["intersect_distance_A"] = min(
                np.linalg.norm(point), np.linalg.norm(point - delta)
            )
    for field, value in metrics.items():
        error = abs(float(ref[field]) - value)
        if error > (0.02 if field.endswith("_deg") else 0.002):
            raise ValueError(f"{c['id']}: {field} differs by {error}")
    return abs(float(ref["distance_A"]) - metrics["distance_A"])


def audit(folder, analysis, xtc):
    manifest = read_manifest(folder)
    sites = manifest["sites"]
    # Image shifts between independently reconstructed residues do not affect these bonds.
    pairs = np.array(
        [
            (a, b)
            for a, b in manifest["bonds"]
            if sites[a]["residue"] == sites[b]["residue"]
        ],
        dtype=int,
    ).reshape(-1, 2)
    indices = np.array([a["topology"] for a in sites])
    take = np.sort(indices)
    map_to_take = np.searchsorted(take, indices)
    sampled = manifest["frames"]
    summary = Counter()
    largest_distance = largest_bond = 0.0
    with ExitStack() as stack:
        trajectory = stack.enter_context(md.formats.XTCTrajectoryFile(str(xtc)))
        stream = iter(
            csv.DictReader(
                stack.enter_context((analysis / "contacts.csv").open(newline=""))
            )
        )
        row = next(stream, None)
        for start in range(0, len(sampled), manifest["chunkSize"]):
            xyz, rows = read_chunk(folder, manifest, start // manifest["chunkSize"])
            if not np.isfinite(xyz).all():
                raise ValueError("Non-finite displayed coordinates")
            raw, boxes = [], []
            for offset, found in enumerate(rows):
                k = start + offset
                source, stamp = sampled[k]
                if trajectory.tell() != source:
                    trajectory.seek(source)
                pos, t, _, box = trajectory.read(n_frames=1, atom_indices=take)
                if float(t[0]) != stamp:
                    raise ValueError(f"Time mismatch at {source}")
                raw.append(pos[0])
                boxes.append(box[0])
                expected = {}
                while row and int(row["frame_index"]) <= source:
                    if int(row["frame_index"]) == source:
                        expected[row["contact_id"]] = row
                    row = next(stream, None)
                seen = set()
                for ob in found:
                    c = manifest["contacts"][ob[0]]
                    ref = expected[c["id"]]
                    if c["id"] in seen:
                        raise ValueError("Duplicate contact")
                    seen.add(c["id"])
                    if [sites[i]["topology"] for i in c["receptor"]] != list(
                        map(int, ref["receptor_topology_indices"].split())
                    ):
                        raise ValueError("Incorrect 3D protein indices")
                    if [sites[i]["topology"] for i in c["ligand"]] != list(
                        map(int, ref["ligand_topology_indices"].split())
                    ):
                        raise ValueError("Incorrect 3D ligand indices")
                    if c["anchors"] != list(map(int, ref["ligand_sdf_atoms"].split())):
                        raise ValueError("Wrong 2D anchor")
                    table = [
                        float(ref[f]) if ref[f] else None for f in manifest["metrics"]
                    ]
                    if ob[1:6] != table:
                        raise ValueError("Contact inspector differs from CSV")
                    largest_distance = max(
                        largest_distance, check_observation(ob, c, xyz[offset], ref)
                    )
                if seen != set(expected):
                    raise ValueError(f"Missing contacts at source frame {source}")
                summary["observations"] += len(found)
            tr = md.Trajectory(np.array(raw), topology=None)
            tr.unitcell_vectors = np.array(boxes)
            if len(pairs):
                distances = (
                    md.compute_distances(tr, map_to_take[pairs], periodic=True) * 10
                )
                shown = np.linalg.norm(
                    xyz[:, pairs[:, 0]] - xyz[:, pairs[:, 1]], axis=2
                )
                error = float(np.abs(distances - shown).max())
                if error > 0.002:
                    raise ValueError(
                        f"Displayed covalent bond differs from the XTC by {error} Å"
                    )
                largest_bond = max(largest_bond, error)
                summary["coordinate_bond_checks"] += shown.size
            summary["frames"] += len(rows)
            summary["chunks"] += 1
    return {
        **summary,
        "displayed_atoms": len(sites),
        "max_contact_distance_error_A": largest_distance,
        "max_covalent_bond_error_A": largest_bond,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("player", "analysis", "xtc"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.player, args.analysis, args.xtc), indent=2))
