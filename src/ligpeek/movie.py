"""Export a fixed 2D diagram, sparse contact runs, and frame-indexed 3D pocket chunks."""

import base64
import csv
import json
import shutil
from bisect import bisect_left, bisect_right
from collections import defaultdict
from contextlib import ExitStack
from importlib.resources import files
from .branding import template as branded_template
from pathlib import Path
from tempfile import TemporaryDirectory

import mdtraj
import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import capped_distance, minimize_vectors

from . import __version__
from .analysis import METRICS, analyze, input_digests
from .backbone import Backbone, NAMES
from .chemistry import prepare_ligand, prepare_protein
from .contacts import Partner
from .mapping import ReviewError, load_sdf
from .reader import _source_time, map_ligand, open_trajectory
from .report import drawing

CHUNK_SIZE = 64


def encoded(value):
    return json.dumps(value, separators=(",", ":"), allow_nan=False).replace(
        "<", "\\u003c"
    )


def ints(value):
    return [int(i) for i in value.split()]


def frame_range(folder, summary, args):
    start = summary["start_inclusive"] if args.start is None else args.start
    stop = summary["stop_exclusive"] if args.stop is None else args.stop
    stride = summary["stride"] if args.stride is None else args.stride
    if not 0 <= start < stop <= summary["source_frames"] or stride < 1:
        raise ReviewError("Choose a nonempty source frame range and a positive stride.")
    wanted = range(start, stop, stride)
    with (folder / "frames.csv").open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if int(r["frame_index"]) in wanted]
    frames = [int(r["frame_index"]) for r in rows]
    if frames != list(wanted):
        raise ReviewError(
            "The contact analysis does not contain every requested frame."
        )
    return frames, rows


def contact_definitions(folder, frames):
    definitions, by_id, residues = [], {}, {}
    with (folder / "events.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            a = bisect_left(frames, int(row["first_frame"]))
            b = bisect_right(frames, int(row["last_frame"])) - 1
            if a > b:
                continue
            key = row["contact_id"]
            if key not in by_id:
                rid = int(row["receptor_resindex"])
                residues[rid] = dict(
                    name=row["receptor_resname"],
                    number=row["receptor_resid"],
                    icode=row["receptor_icode"],
                    chain=row["receptor_chain"],
                    segid=row["receptor_segid"],
                )
                by_id[key] = len(definitions)
                definitions.append(
                    dict(
                        id=key,
                        residue=rid,
                        rule=row["rule"],
                        family=row["interaction"],
                        subtype=row["subtype"],
                        anchors=ints(row["ligand_sdf_atoms"]),
                        hydrogen=int(row["donor_hydrogen_sdf_atom"])
                        if row["donor_hydrogen_sdf_atom"]
                        else None,
                        ligand=ints(row["ligand_topology_indices"]),
                        receptor=ints(row["receptor_topology_indices"]),
                        receptorNames=row["receptor_atoms"],
                        runs=[],
                    )
                )
            definitions[by_id[key]]["runs"].append([a, b])
    for contact in definitions:
        merged = []
        for a, b in sorted(contact["runs"]):
            if merged and a <= merged[-1][1] + 1:
                merged[-1][1] = max(b, merged[-1][1])
            else:
                merged.append([a, b])
        contact["runs"] = merged
    return definitions, by_id, residues


def rotation(source, reference):
    x = source - source.mean(axis=0)
    y = reference - reference.mean(axis=0)
    if len(x) < 3 or min(np.linalg.matrix_rank(x), np.linalg.matrix_rank(y)) < 2:
        return np.eye(3)
    u, _, vt = np.linalg.svd(x.T @ y)
    u[:, -1] *= np.linalg.det(u @ vt)
    return u @ vt


class Pocket:
    def __init__(
        self, ref, elements, model, protein, first, contacts, residues, points
    ):
        lm, li, sdf_numbers, _ = model
        pm, pi, _ = protein
        self.li, self.pi = li, pi
        self.lig = Partner(lm, np.zeros(len(li), dtype=int))
        self.prot = Partner(pm, ref.atoms.resindices[pi])
        heavy = self.prot.heavy
        near = capped_distance(
            first.positions[li[self.lig.heavy]],
            first.positions[pi[heavy]],
            5.0,
            box=first.dimensions,
            return_distances=False,
        )
        keep = set(residues)
        if len(near):
            keep.update(self.prot.groups[heavy[near[:, 1]]])
        self.backbone = Backbone(ref, pm, pi, keep)
        participating = {i for c in contacts for i in c["receptor"]}
        self.rec = np.array(
            [
                i
                for i in range(len(pi))
                if (
                    self.prot.groups[i] in keep
                    or (
                        self.prot.groups[i] in self.backbone.context
                        and ref.atoms[pi[i]].name in NAMES
                    )
                )
                and (elements[pi[i]] != "H" or pi[i] in participating)
            ],
            dtype=int,
        )
        self.sites = []
        for i, number in zip(li, sdf_numbers, strict=True):
            self.sites.append(
                dict(
                    topology=int(i),
                    sdf=number,
                    element=str(elements[i]),
                    name=str(ref.atoms.names[i]),
                    residue=None,
                )
            )
        for j in self.rec:
            i = pi[j]
            self.sites.append(
                dict(
                    topology=int(i),
                    sdf=None,
                    element=str(elements[i]),
                    name=str(ref.atoms.names[i]),
                    residue=int(self.prot.groups[j]),
                    contextOnly=bool(self.prot.groups[j] not in keep),
                )
            )
        backbone_sites = {(s["residue"], s["name"]): i for i, s in enumerate(self.sites)}
        self.paths = [
            [[backbone_sites[rid, "CA"], backbone_sites[rid, "O"]] for rid in path]
            for path in self.backbone.paths
        ]
        by_top = {s["topology"]: j for j, s in enumerate(self.sites)}
        self.bonds = []
        for mol, indices in ((lm, li), (pm, pi)):
            for bond in mol.GetBonds():
                a, b = (
                    by_top.get(indices[k])
                    for k in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
                )
                if a is not None and b is not None:
                    self.bonds.append([a, b])
        for c in contacts:
            expected = c["receptorNames"].split()
            actual = [ref.atoms[i].name for i in c["receptor"]]
            if actual != expected or any(
                ref.atoms[i].resindex != c["residue"] for i in c["receptor"]
            ):
                raise ReviewError(
                    "Receptor identity differs from the contact analysis."
                )
            residue = ref.residues[c["residue"]]
            if (
                residue.resname != residues[c["residue"]]["name"]
                or str(residue.resid) != residues[c["residue"]]["number"]
            ):
                raise ReviewError(
                    "Protein residue labels differ from the contact analysis."
                )
            c["ligand"] = [by_top[i] for i in c["ligand"]]
            c["receptor"] = [by_top[i] for i in c["receptor"]]
        self.grouped = self.prot.groups[self.rec]
        self.unique, self.group_of = np.unique(self.grouped, return_inverse=True)
        self.representatives = np.array(
            [
                next(
                    (
                        j
                        for j in np.flatnonzero(self.grouped == rid)
                        if ref.atoms[pi[self.rec[j]]].name == "CA"
                    ),
                    np.flatnonzero(self.grouped == rid)[0],
                )
                for rid in self.unique
            ],
            dtype=int,
        )
        self.align = np.array(
            [
                j
                for j, s in enumerate(self.sites)
                if s["residue"] is not None and not s["contextOnly"] and s["name"] == "CA"
            ],
            dtype=int,
        )
        if len(self.align) < 3:
            self.align = self.lig.heavy
        first_xyz = self.imaged(first)
        self.reference = first_xyz[self.align].copy()
        common = [
            i
            for i, n in enumerate(sdf_numbers)
            if n in points and elements[li[i]] != "H"
        ]
        self.orientation = (
            rotation(
                first_xyz[common],
                np.array([points[sdf_numbers[i]] for i in common]).reshape(-1, 3),
            )
            if common
            else np.eye(3)
        )
        self.reference_xyz = first_xyz @ self.orientation

    def imaged(self, ts):
        box = ts.dimensions
        lig = self.lig.whole(ts.positions[self.li], box)
        center = lig[self.lig.heavy].mean(axis=0)
        rec = self.prot.whole(ts.positions[self.pi], box)[self.rec] - center
        if box is not None and len(rec):
            anchors = rec[self.representatives]
            rec += (minimize_vectors(anchors, box) - anchors)[self.group_of]
        return np.vstack((lig - center, rec))

    def frame(self, ts, observations, contacts):
        xyz = self.imaged(ts)
        rot = rotation(xyz[self.align], self.reference) @ self.orientation
        for obs in observations:
            c = contacts[obs[0]]
            left, right = c["ligand"], c["receptor"]
            if c["family"] == "pi-stacking":
                delta = xyz[right].mean(axis=0) - xyz[left].mean(axis=0)
            else:
                delta = xyz[right[0]] - xyz[left[0]]
            nearest = (
                minimize_vectors(delta[None, :], ts.dimensions)[0]
                if ts.dimensions is not None
                else delta
            )
            if abs(np.linalg.norm(nearest) - obs[1]) > 0.002:
                raise ReviewError(
                    f"Contact distance disagrees with trajectory at frame {ts.frame}: {c['id']}"
                )
            if c["family"] == "hydrogen-bond":
                shift = nearest - delta
                if c["rule"] == "HBAcceptor":
                    d, h, a = xyz[right[0]] + shift, xyz[right[1]] + shift, xyz[left[0]]
                else:
                    d, h, a = xyz[left[0]], xyz[left[1]], xyz[right[0]] + shift
                dh, ah = d - h, a - h
                cos_angle = np.dot(dh, ah) / (np.linalg.norm(dh) * np.linalg.norm(ah))
                angle = np.degrees(np.arccos(np.clip(cos_angle, -1, 1)))
                if not np.isclose(angle, obs[2], atol=0.02, rtol=0):
                    raise ReviewError(
                        f"Hydrogen-bond angle disagrees at source frame {ts.frame}: {c['id']}"
                    )
            if np.linalg.norm(nearest - delta) > 0.02:
                obs.append(((nearest - delta) @ rot).round(5).tolist())
        return (xyz @ rot).astype("<f4")


def hydrogen_positions(pocket, axes):
    """Place a selected explicit H without changing the fixed heavy-atom depiction."""
    bonded = defaultdict(list)
    for a, b in pocket.bonds:
        if pocket.sites[a]["residue"] is None and pocket.sites[b]["residue"] is None:
            bonded[a].append(b)
            bonded[b].append(a)
    positions = {}
    for site, others in bonded.items():
        parent = pocket.sites[site]["sdf"]
        if parent not in axes:
            continue
        hydrogens = [
            pocket.sites[j]["sdf"]
            for j in others
            if pocket.sites[j]["element"] == "H"
            and pocket.sites[j]["sdf"] is not None
            and pocket.sites[j]["sdf"] not in axes
        ]
        directions = []
        lengths = []
        for j in others:
            s = pocket.sites[j]["sdf"]
            if s in axes:
                vector = axes[s] - axes[parent]
                directions.append(np.arctan2(vector[1], vector[0]) % (2 * np.pi))
                lengths.append(np.linalg.norm(vector))
        distance = np.clip(0.72 * np.median(lengths) if lengths else 26.0, 20.0, 31.0)
        for number in sorted(hydrogens):
            if directions:
                angles = sorted(directions)
                gaps = np.diff([*angles, angles[0] + 2 * np.pi])
                gap = int(np.argmax(gaps))
                direction = (angles[gap] + gaps[gap] / 2) % (2 * np.pi)
            else:
                direction = 0.0
            directions.append(direction)
            point = axes[parent] + distance * np.array(
                [np.cos(direction), np.sin(direction)]
            )
            positions[number] = {"parent": parent, "point": point.round(3).tolist()}
    return positions


def layout(pocket, definitions, residues, points):
    # Order residues by their interacting atoms and the projected pocket pose.
    # Equally spaced slots preserve this order and prevent labels chasing the ligand.
    center = np.array([400.0, 245.0])
    radius = np.array([325.0, 182.0])
    axes = {
        i: np.array([400 + (v[0] - 380) * 0.74, 245 + (-v[1] - 245) * 0.74])
        for i, v in points.items()
    }
    groups = {rid: [] for rid in residues}
    for c in definitions:
        n = sum(b - a + 1 for a, b in c["runs"])
        groups[c["residue"]].append(
            (np.mean([axes[k] for k in c["anchors"]], axis=0), n)
        )
    angles = []
    for rid, rows in groups.items():
        weights = np.array([n for _, n in rows])
        target = (
            np.average([p for p, _ in rows], axis=0, weights=weights) - center
        ) / radius
        ids = [
            j
            for j, s in enumerate(pocket.sites)
            if s["residue"] == rid and s["element"] != "H"
        ]
        pose = pocket.reference_xyz[ids].mean(axis=0)[:2] * [1, -1]
        direction = target / max(0.15, np.linalg.norm(target)) + 0.56 * pose / max(
            1.0, np.linalg.norm(pose)
        )
        angles.append((np.arctan2(direction[1], direction[0]), rid))
    angles.sort()
    n = len(angles)
    if n:
        preferred = np.array([ang for ang, _ in angles])
        offsets = np.arange(n) * 2 * np.pi / n
        phase = np.angle(np.exp(1j * (preferred - offsets)).sum())
        # Grow the contour for larger pockets. The ligand stays centrally readable.
        radius *= max(1.0, n / 13.0)
        for (_, rid), theta in zip(angles, phase + offsets, strict=True):
            residues[rid]["angle"] = round(float(theta), 6)
    w, h = (2 * (radius + [76, 60])).tolist()
    return dict(
        width=w,
        height=h,
        center=center.tolist(),
        radius=radius.tolist(),
        points={i: v.round(3).tolist() for i, v in axes.items()},
        hydrogens=hydrogen_positions(pocket, axes),
    )


def write_chunk(folder, index, coords, rows, secondary):
    raw = base64.b64encode(np.ascontiguousarray(coords, dtype="<f4").tobytes()).decode(
        "ascii"
    )
    (folder / f"{index}.js").write_text(
        f"window.LigPeekChunk({index},{encoded(dict(xyz=raw, rows=rows, secondary=secondary))});\n",
        encoding="utf-8",
    )


def export_movie(args, folder, analysis):
    info = json.loads((analysis / "analysis.json").read_text())
    if info.get("schema_version") != 1:
        raise ReviewError("Unsupported contact analysis schema.")
    if args.analysis and "input_sha256" in info:
        for role, digest in input_digests(args).items():
            if info["input_sha256"].get(role) != digest:
                raise ReviewError(
                    f"The {role} file differs from the one used for this contact analysis."
                )
    frames, frame_rows = frame_range(analysis, info, args)
    definitions, by_id, residues = contact_definitions(analysis, frames)
    top = args.topology or args.structure
    mol = load_sdf(args.ligand_sdf)
    (folder / "chunks").mkdir()
    with ExitStack() as stack:
        ref = mda.Universe(str(top), str(args.structure), to_guess=())
        stack.callback(ref.trajectory.close)
        elements, bound, assigned = map_ligand(
            ref,
            args.structure,
            args.topology,
            mol,
            args.select or info["ligand"]["selection"],
            args.atom_map,
        )
        model = prepare_ligand(mol, assigned, bound, elements)
        with (analysis / "atom-map.csv").open(newline="") as f:
            verified = {
                int(r["sdf_atom"]): (
                    int(r["topology_index"]),
                    r["atom_name"],
                    r["element"],
                )
                for r in csv.DictReader(f)
                if r["sdf_atom"]
            }
        mapped = {
            i + 1: (int(j), ref.atoms[j].name, elements[j])
            for i, j in assigned.pairs.items()
        }
        if (
            mapped != verified
            or int(bound.residues[0].ix) != info["ligand"]["resindex"]
        ):
            raise ReviewError(
                "The selected ligand or SDF atom mapping differs from the contact analysis."
            )
        protein = prepare_protein(
            ref, top, ref.select_atoms("protein").difference(bound), elements
        )
        reader = stack.enter_context(
            open_trajectory(top, args.trajectory, len(ref.atoms))
        )
        if len(reader) != info["source_frames"]:
            raise ReviewError(
                "The trajectory length differs from the contact analysis."
            )
        skeleton, points = drawing(mol, set(mapped), True)
        if any(
            not c["anchors"] or not set(c["anchors"]).issubset(points)
            for c in definitions
        ):
            raise ReviewError(
                "A contact refers to a ligand anchor absent from the chemical drawing."
            )
        pocket = Pocket(
            ref,
            elements,
            model,
            protein,
            reader[frames[0]],
            definitions,
            residues,
            points,
        )
        diagram = layout(pocket, definitions, residues, points)
        stream = stack.enter_context((analysis / "contacts.csv").open(newline=""))
        contacts = iter(csv.DictReader(stream))
        row = next(contacts, None)
        xyz, chunk_rows, stamps, secondary = [], [], [], []
        active_runs = defaultdict(set)
        ends = defaultdict(set)
        for idx, c in enumerate(definitions):
            for a, b in c["runs"]:
                active_runs[a].add(idx)
                ends[b + 1].add(idx)
        expected = set()
        for k, (frame, fr) in enumerate(zip(frames, frame_rows, strict=True)):
            ts = reader[frame]
            t = _source_time(ts)
            table_time = float(fr["time_ps"]) if fr["time_ps"] else None
            if t != table_time or (
                fr["stored_step"] and int(fr["stored_step"]) != ts.data.get("step")
            ):
                raise ReviewError(
                    f"Source time or step differs from the analysis at frame {frame}."
                )
            observations = []
            while row is not None and int(row["frame_index"]) <= frame:
                if int(row["frame_index"]) == frame:
                    if row["contact_id"] not in by_id:
                        raise ReviewError(
                            "A contact record is missing from the event intervals."
                        )
                    observations.append(
                        [
                            by_id[row["contact_id"]],
                            *[float(row[f]) if row[f] else None for f in METRICS],
                        ]
                    )
                row = next(contacts, None)
            expected.difference_update(ends.get(k, ()))
            expected.update(active_runs.get(k, ()))
            if (
                {o[0] for o in observations} != expected
                or len(observations) != len(expected)
                or len(expected) != int(fr["contacts"])
            ):
                raise ReviewError(
                    f"Contact records, events and frame totals disagree at frame {frame}."
                )
            stamps.append([frame, t])
            xyz.append(pocket.frame(ts, observations, definitions))
            secondary.append(pocket.backbone.assign(ts))
            chunk_rows.append(observations)
            if len(xyz) == CHUNK_SIZE or k == len(frames) - 1:
                write_chunk(folder / "chunks", k // CHUNK_SIZE, xyz, chunk_rows, secondary)
                xyz, chunk_rows, secondary = [], [], []
    manifest = dict(
        schema=1,
        playerVersion=__version__,
        title=args.title or info["ligand"]["name"],
        ligand=info["ligand"],
        frames=stamps,
        sites=pocket.sites,
        backbonePaths=pocket.paths,
        dsspVersion=mdtraj.__version__,
        bonds=pocket.bonds,
        residues=residues,
        contacts=definitions,
        layout=diagram,
        rules=info["rules"],
        chunkSize=CHUNK_SIZE,
        metrics=METRICS,
        sourceFrames=info["source_frames"],
        trajectory=Path(info["files"]["trajectory"]).name,
        software=info["software"],
        inputs={role: Path(path).name for role, path in info["files"].items()},
        inputSha256=info.get("input_sha256", {}),
        geometry=info["geometry"],
        analysisSettings={key: info[key] for key in ("start_inclusive", "stop_exclusive", "stride", "chemistry_patterns")},
    )
    source = files("ligpeek")
    page = (
        branded_template("player.html", manifest)
        .replace("<!--LIGAND-->", skeleton)
        .replace("__MANIFEST__", encoded(manifest))
    )
    (folder / "index.html").write_text(page, encoding="utf-8")
    assets = folder / "assets"
    assets.mkdir()
    for asset in source.joinpath("assets").iterdir():
        if not asset.is_file() or not asset.name.endswith((".css", ".js", ".txt", ".woff2")):
            continue
        name = asset.name
        with (
            asset.open("rb") as src,
            (assets / name).open("wb") as dst,
        ):
            shutil.copyfileobj(src, dst)
    return len(frames)


def movie(args, folder):
    if args.analysis:
        return export_movie(args, folder, args.analysis)
    with TemporaryDirectory(prefix="ligpeek-analysis-", dir=folder.parent) as tmp:
        if args.start is None:
            args.start = 0
        if args.stride is None:
            args.stride = 1
        analyze(args, Path(tmp))
        return export_movie(args, folder, Path(tmp))
