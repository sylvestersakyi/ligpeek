import contextlib
import csv
import io
import tempfile
import unittest
from pathlib import Path

import numpy as np
from rdkit import Chem

from ligpeek.cli import main
from test_contacts import make_files, molecule, write_parts
from player_data import read_manifest, read_chunk


def ring_fixture(folder):
    lig = molecule("[nH+]1ccccc1")
    phe = molecule("c1ccccc1")
    acid = molecule("CC(=O)[O-]")

    def ring(m):
        xyz = []
        for atom in m.GetAtoms():
            hydrogen = atom.GetAtomicNum() == 1
            k = atom.GetNeighbors()[0].GetIdx() if hydrogen else atom.GetIdx()
            t = k * np.pi / 3
            xyz.append(
                [
                    np.cos(t) * (2.44 if hydrogen else 1.4),
                    np.sin(t) * (2.44 if hydrogen else 1.4),
                    0,
                ]
            )
        return np.array(xyz)

    a, b = ring(lig), ring(phe)
    conf = Chem.Conformer(len(a))
    for i, p in enumerate(a):
        conf.SetAtomPosition(i, p)
    lig.AddConformer(conf)
    with Chem.SDWriter(str(folder / "ligand.sdf")) as w:
        w.write(lig)
    acid_xyz = np.array(
        [
            [6.25, 0, 0],
            [4.8, 0, 0],
            [4.15, 1.05, 0],
            [4.15, -1.05, 0],
            [6.6, 1.0, 0],
            [6.6, -0.5, 0.85],
            [6.6, -0.5, -0.85],
        ]
    )

    def names(m):
        return [a.GetSymbol() + str(a.GetIdx() + 1) for a in m.GetAtoms()]

    face = b + [0, 0, 3.8]
    edge = b[:, [0, 2, 1]] + [0, 0, 4.5]
    parts = [
        (phe, face, "PHE", "A", 70, names(phe)),
        (acid, acid_xyz, "ASP", "A", 92, names(acid)),
        (lig, a, "LIG", "X", 1, names(lig)),
    ]
    return write_parts(
        folder,
        parts,
        [
            np.vstack((p, acid_xyz + shift, a))
            for p, shift in (
                (face, [0, 0, 0]),
                (edge, [0, 0, 0]),
                (b + [0, 0, 10], [0, 10, 0]),
                (face, [0, 0, 0]),
            )
        ],
    )


class MovieTests(unittest.TestCase):
    def invoke(self, args, name, code=0):
        out = self.folder / name
        with (
            contextlib.redirect_stdout(io.StringIO()),
            contextlib.redirect_stderr(io.StringIO()),
        ):
            self.assertEqual(main([*args, "--output", str(out)]), code)
        self.assertEqual(out.exists(), code == 0)
        return out

    def setUp(self):
        ctx = tempfile.TemporaryDirectory()
        self.addCleanup(ctx.cleanup)
        self.folder = Path(ctx.name)

    def test_movie_extracts_exact_overlaps_gaps_and_subsets(self):
        args = make_files(self.folder)
        analysis = self.invoke(args, "analysis")
        movie = self.invoke(["movie", *args[1:], "--analysis", str(analysis)], "movie")
        m = read_manifest(movie)
        self.assertEqual(m["frames"], [[0, 2], [1, 4], [2, 6], [3, 8], [4, 10]])
        xyz, rows = read_chunk(movie, m, 0)
        self.assertEqual([len(r) for r in rows], [1, 2, 1, 0, 1])
        for site in m["sites"]:
            self.assertTrue("topology" in site and "element" in site)
        for frame, observations in enumerate(rows):
            for key, distance, angle, *_ in observations:
                c = m["contacts"][key]
                donor, hydrogen = c["receptor"]
                (acceptor,) = c["ligand"]
                self.assertEqual(m["sites"][acceptor]["sdf"], 2)
                self.assertAlmostEqual(
                    np.linalg.norm(xyz[frame, donor] - xyz[frame, acceptor]),
                    distance,
                    places=4,
                )
                self.assertAlmostEqual(angle, 180, places=2)
        self.assertEqual(
            {tuple(tuple(r) for r in c["runs"]) for c in m["contacts"]},
            {((0, 1), (4, 4)), ((1, 2),)},
        )
        sub = self.invoke(
            [
                "movie",
                *args[1:],
                "--analysis",
                str(analysis),
                "--start",
                "1",
                "--stop",
                "5",
                "--stride",
                "2",
            ],
            "sub",
        )
        subm = read_manifest(sub)
        self.assertEqual(subm["frames"], [[1, 4], [3, 8]])
        self.assertEqual([len(r) for r in read_chunk(sub, subm, 0)[1]], [2, 0])
        empty = self.invoke(
            [
                "movie",
                *args[1:],
                "--analysis",
                str(analysis),
                "--start",
                "3",
                "--stop",
                "4",
            ],
            "empty",
        )
        empty_m = read_manifest(empty)
        self.assertEqual(empty_m["contacts"], [])
        self.assertEqual(read_chunk(empty, empty_m, 0)[1], [[]])
        for file in ["player.js", "player.css", "pocket.js", "third-party-notices.txt"]:
            self.assertTrue((movie / "assets" / file).is_file())

    def test_fresh_movie_as_first_entry_point_and_ring_anchor_members(self):
        args = ring_fixture(self.folder)
        movie = self.invoke(["movie", *args[1:]], "movie")
        m = read_manifest(movie)
        xyz, rows = read_chunk(movie, m, 0)
        for i, rule in ((0, "FaceToFace"), (1, "EdgeToFace"), (3, "FaceToFace")):
            (row,) = [r for r in rows[i] if m["contacts"][r[0]]["rule"] == rule]
            c = m["contacts"][row[0]]
            self.assertEqual(set(c["anchors"]), set(range(1, 7)))
            distance = np.linalg.norm(
                xyz[i, c["receptor"]].mean(axis=0) - xyz[i, c["ligand"]].mean(axis=0)
            )
            self.assertAlmostEqual(distance, row[1], places=4)
            self.assertIn(
                "salt-bridge", {m["contacts"][r[0]]["family"] for r in rows[i]}
            )
        self.assertFalse(rows[2])

    def test_reuse_checks_source_identity_even_in_an_empty_frame(self):
        args = make_files(self.folder)
        analysis = self.invoke([*args, "--start", "3", "--stop", "4"], "analysis")
        structure = self.folder / "pose.pdb"
        structure.write_text("REMARK DIFFERENT SOURCE FILE\n" + structure.read_text())
        self.invoke(["movie", *args[1:], "--analysis", str(analysis)], "bad-source", 2)

    def test_reused_analysis_rejects_wrong_measurement(self):
        args = make_files(self.folder)
        analysis = self.invoke(args, "analysis")
        path = analysis / "contacts.csv"
        with path.open(newline="") as f:
            reader = csv.DictReader(f)
            fields = reader.fieldnames
            rows = list(reader)
        rows[0]["distance_A"] = "1.1"
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fields)
            w.writeheader()
            w.writerows(rows)
        self.invoke(["movie", *args[1:], "--analysis", str(analysis)], "bad", 2)


if __name__ == "__main__":
    import sys

    if len(sys.argv) == 3 and sys.argv[1] == "--fixtures":
        for name, create in (("switch", make_files), ("rings", ring_fixture)):
            target = Path(sys.argv[2]).resolve() / name
            target.mkdir(parents=True, exist_ok=True)
            args = create(target)
            if main(["movie", *args[1:], "--output", str(target / "player")]):
                raise SystemExit(2)
    else:
        unittest.main()
