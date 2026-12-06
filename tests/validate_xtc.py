"""Audit short XTC analyses with MDTraj, independently of the detector and MDAnalysis."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import mdtraj as md
import numpy as np


def table(folder, name):
    with (folder / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def trip_angle(a, b):
    cos = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
    return np.degrees(np.arccos(np.clip(cos, -1, 1)))


def ring_metrics(traj, left, right):
    # Work in nm until exporting the distances. Ring atoms are listed in cycle order.
    def whole_ring(cycle):
        delta = md.compute_displacements(
            traj, list(zip(cycle[:-1], cycle[1:])), periodic=True
        )
        zero = np.zeros((traj.n_frames, 1, 3))
        return traj.xyz[:, cycle[:1]] + np.concatenate(
            [zero, delta.cumsum(axis=1)], axis=1
        )

    lig, rec = whole_ring(left), whole_ring(right)
    lc, rc = lig.mean(axis=1), rec.mean(axis=1)
    centers = md.Trajectory(np.stack([lc, rc], axis=1), topology=None)
    centers.unitcell_vectors = traj.unitcell_vectors
    deltas = md.compute_displacements(centers, [[0, 1]])[:, 0]
    ln = np.cross(lig[:, 0] - lc, lig[:, 1] - lc)
    rn = np.cross(rec[:, 0] - rc, rec[:, 1] - rc)
    for d, n, m in zip(deltas, ln, rn, strict=True):
        angle = trip_angle(n, m)
        first, second = trip_angle(n, d), trip_angle(m, -d)
        a, b = min(first, 180 - first), min(second, 180 - second)
        yield np.linalg.norm(d) * 10, min(angle, 180 - angle), a, b, n, m, d


def measure(traj, row, indices):
    left = [indices[int(i)] for i in row["ligand_topology_indices"].split()]
    right = [indices[int(i)] for i in row["receptor_topology_indices"].split()]
    rule = row["rule"]
    if rule in ("FaceToFace", "EdgeToFace"):
        face = rule == "FaceToFace"
        cut = 33 if face else 30
        metrics, active = [], []
        for dist, plane, a, b, n, m, delta in ring_metrics(traj, left, right):
            angle = a if a <= cut else b
            values = {
                "distance_A": dist,
                "plane_angle_deg": plane,
                "normal_centroid_angle_deg": angle,
            }
            passes = (
                dist <= (5.5 if face else 6.5)
                and (plane <= 35 if face else plane >= 50)
                and angle <= cut
            )
            if not face and plane > 1e-5:
                normals = np.stack([n, m])
                point = np.linalg.lstsq(normals, [0, np.dot(m, delta)], rcond=None)[0]
                values["intersect_distance_A"] = (
                    min(np.linalg.norm(point), np.linalg.norm(point - delta)) * 10
                )
                passes = passes and values["intersect_distance_A"] <= 1.5
            metrics.append(values)
            active.append(passes)
        return metrics, active
    distances = (
        md.compute_distances(traj, [[left[0], right[0]]], periodic=True)[:, 0] * 10
    )
    if rule in ("HBAcceptor", "HBDonor"):
        donor, hydrogen, acceptor = (
            (right[0], right[1], left[0])
            if rule == "HBAcceptor"
            else (left[0], left[1], right[0])
        )
        angles = np.degrees(
            md.compute_angles(traj, [[donor, hydrogen, acceptor]], periodic=True)[:, 0]
        )
        return [
            {"distance_A": d, "DHA_angle_deg": a}
            for d, a in zip(distances, angles, strict=True)
        ], (distances <= 3.5) & (angles >= 130)
    return [{"distance_A": d} for d in distances], distances <= 4.5


def validate(folder, xtc):
    frames = table(folder, "frames.csv")
    contacts = table(folder, "contacts.csv")
    by_contact = defaultdict(dict)
    all_indices = set()
    for row in contacts:
        key, n = row["contact_id"], int(row["frame_index"])
        if n in by_contact[key]:
            raise ValueError(f"Duplicate observation: {key} in frame {n}")
        by_contact[key][n] = row
        all_indices.update(
            int(i)
            for k in ("ligand_topology_indices", "receptor_topology_indices")
            for i in row[k].split()
        )
    take = sorted(all_indices or {0})
    indices = {atom: i for i, atom in enumerate(take)}
    xyz, boxes = [], []
    with md.formats.XTCTrajectoryFile(str(xtc)) as source:
        for frame in frames:
            n = int(frame["frame_index"])
            if source.tell() != n:
                source.seek(n)
            x, t, step, box = source.read(n_frames=1, atom_indices=take)
            np.testing.assert_allclose(t[0], float(frame["time_ps"]), atol=1e-5, rtol=0)
            if frame["stored_step"]:
                assert step[0] == int(frame["stored_step"])
            xyz.append(x[0])
            if box is not None and np.linalg.det(box[0]) > 0:
                boxes.append(box[0])
    traj = md.Trajectory(np.array(xyz), topology=None)
    if boxes:
        traj.unitcell_vectors = np.array(boxes)
    max_errors, h_patterns, intervals = Counter(), [], []
    frame_counts = Counter()
    checked = Counter()
    for key, observed in by_contact.items():
        example = next(iter(observed.values()))
        values, active = measure(traj, example, indices)
        segment = None
        for frame, geom, predicted in zip(frames, values, active, strict=True):
            n = int(frame["frame_index"])
            if bool(predicted) != (n in observed):
                raise ValueError(
                    f"Independent on/off mismatch at frame {n}, {key}: {geom}"
                )
            if not predicted:
                segment = None
                continue
            frame_counts[n] += 1
            if segment is None:
                segment = [key, n, n, 1]
                intervals.append(segment)
            else:
                segment[2] = n
                segment[3] += 1
            for field, value in geom.items():
                err = abs(float(observed[n][field]) - value)
                if err > (0.02 if field.endswith("_deg") else 0.0002):
                    raise ValueError(
                        f"Geometry mismatch at frame {n}, {key}, {field}: {err}"
                    )
                max_errors[field] = max(max_errors[field], float(err))
            checked[example["interaction"]] += 1
        if example["interaction"] == "hydrogen-bond":
            h_patterns.append(
                {
                    "sdf_atoms": example["ligand_sdf_atoms"],
                    "residue": example["receptor_resname"]
                    + " "
                    + example["receptor_resid"],
                    "receptor_atoms": example["receptor_atoms"],
                    "rule": example["rule"],
                    "present_frames": len(observed),
                    "first_five": [
                        {
                            "frame": int(f["frame_index"]),
                            "time_ps": float(f["time_ps"]),
                            "distance_A": round(float(v["distance_A"]), 3),
                            "angle_deg": round(float(v["DHA_angle_deg"]), 2),
                            "present": bool(b),
                        }
                        for f, v, b in zip(
                            frames[:5], values[:5], active[:5], strict=True
                        )
                    ],
                }
            )
    for row in frames:
        assert frame_counts[int(row["frame_index"])] == int(row["contacts"])
    recorded = [
        [
            r["contact_id"],
            int(r["first_frame"]),
            int(r["last_frame"]),
            int(r["observations"]),
        ]
        for r in table(folder, "events.csv")
    ]
    assert sorted(intervals) == sorted(recorded), "Event intervals disagree"
    return {
        "method": "MDTraj XTC coordinates, periodic geometry and times; thresholds reevaluated on every sampled frame for every observed atom/ring pair",
        "mdtraj": md.__version__,
        "frames": len(frames),
        "observed_identities_tested": len(by_contact),
        "presence_or_absence_checks": len(by_contact) * len(frames),
        "geometry_rows": sum(checked.values()),
        "rows_by_type": dict(checked),
        "event_intervals_checked": len(intervals),
        "maximum_absolute_errors": dict(max_errors),
        "hydrogen_bonds": h_patterns,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path)
    parser.add_argument("xtc", type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.analysis, args.xtc), indent=2))
