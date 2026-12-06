import contextlib
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.mdamath import triclinic_vectors
from rdkit import Chem

from ligpeek.cli import main
from ligpeek.contacts import ContactDetector, Partner
from ligpeek.chemistry import prepare_ligand
from ligpeek.mapping import Correspondence


def molecule(smiles, hydrogens=True):
    mol = Chem.MolFromSmiles(smiles)
    return Chem.AddHs(mol) if hydrogens else mol


def engine(lig, prot, groups=None):
    return ContactDetector(
        Partner(lig, [0] * lig.GetNumAtoms()),
        Partner(prot, [1] * prot.GetNumAtoms() if groups is None else groups),
    )


def rules(results, name):
    return [metadata for _, rule, metadata in results if rule == name]


# An aldehyde acceptor at the origin, a hydroxyl donor on +x with its H aimed at the oxygen.
ALDEHYDE = np.array([[-1.2, 0, 0], [0, 0, 0], [-1.8, 0.9, 0], [-1.8, -0.9, 0]])
ALCOHOL = np.array(
    [
        [4.25, 0, 0],
        [2.85, 0, 0],
        [4.6, 1, 0],
        [4.6, -0.5, 0.85],
        [4.6, -0.5, -0.85],
        [1.89, 0, 0],
    ]
)


class RuleTests(unittest.TestCase):
    def test_direction_angle_distance_and_hydrogen_identity(self):
        lig, rec = molecule("C=O"), molecule("CO")
        forward = engine(lig, rec)
        (m,) = rules(forward.frame(ALDEHYDE, ALCOHOL, None), "HBAcceptor")
        self.assertEqual(m["parent_indices"], {"ligand": (1,), "protein": (1, 5)})
        self.assertAlmostEqual(m["distance"], 2.85)
        self.assertAlmostEqual(m["DHA_angle"], 180)
        bent = ALCOHOL.copy()
        bent[-1] = [2.85, 0.96, 0]
        self.assertFalse(rules(forward.frame(ALDEHYDE, bent, None), "HBAcceptor"))
        self.assertFalse(
            rules(forward.frame(ALDEHYDE, ALCOHOL + [1, 0, 0], None), "HBAcceptor")
        )
        (reverse,) = rules(engine(rec, lig).frame(ALCOHOL, ALDEHYDE, None), "HBDonor")
        self.assertEqual(reverse["parent_indices"], {"ligand": (1, 5), "protein": (1,)})

    def test_multiple_matches_on_one_residue(self):
        # Ammonium has four distinct donor H atoms. Two point within the rule's cone.
        prot = molecule("[NH4+]")
        xyz = np.array(
            [[3, 0, 0], [2, 0.3, 0], [2, -0.3, 0], [3.8, 0, 0.6], [3.8, 0, -0.6]]
        )
        matches = rules(
            engine(molecule("C=O"), prot).frame(ALDEHYDE, xyz, None), "HBAcceptor"
        )
        self.assertEqual(
            {m["parent_indices"]["protein"] for m in matches}, {(0, 1), (0, 2)}
        )

    def test_hydrophobes_and_distance_cutoff(self):
        propane = molecule("CCC", False)
        detect = engine(propane, Chem.Mol(propane))
        xyz = np.array([[-1.4, 0, 0], [0, 0, 0], [1.4, 0, 0]])
        hits = detect.frame(xyz, xyz + [0, 4.49, 0], None)
        self.assertEqual(len(rules(hits, "Hydrophobic")), 1)
        self.assertFalse(
            rules(detect.frame(xyz, xyz + [0, 4.51, 0], None), "Hydrophobic")
        )

    def test_salt_bridges_include_both_resonance_sites_and_require_charge(self):
        anion = molecule("CC(=O)[O-]", False)
        cation = molecule("C[NH3+]", False)
        xyz = np.array([[5.1, 0, 0], [4.1, 0, 0], [3.9, 1, 0], [3.9, -1, 0]])
        cat = np.array([[-1.3, 0, 0], [0, 0, 0]])
        detect = engine(cation, anion)
        hits = rules(detect.frame(cat, xyz, None), "Cationic")
        self.assertEqual({m["parent_indices"]["protein"] for m in hits}, {(2,), (3,)})
        self.assertEqual(
            len(rules(engine(anion, cation).frame(xyz, cat, None), "Anionic")), 2
        )
        self.assertFalse(rules(detect.frame(cat, xyz + [1, 0, 0], None), "Cationic"))
        self.assertFalse(
            rules(
                engine(molecule("CN", False), anion).frame(cat, xyz, None), "Cationic"
            )
        )

    def test_ring_anchors_both_modes_and_offset_rejection(self):
        ring = molecule("c1ccccc1", False)
        detect = engine(ring, Chem.Mol(ring))
        t = np.arange(6) * np.pi / 3
        xy = np.column_stack((1.4 * np.cos(t), 1.4 * np.sin(t), np.zeros(6)))
        face = rules(detect.frame(xy, xy + [0, 0, 3.8], None), "FaceToFace")
        self.assertEqual(len(face), 1)
        self.assertEqual(set(face[0]["parent_indices"]["ligand"]), set(range(6)))
        self.assertEqual(set(face[0]["parent_indices"]["protein"]), set(range(6)))
        self.assertAlmostEqual(face[0]["distance"], 3.8)
        edge = xy[:, [0, 2, 1]] + [0, 0, 4.5]
        (edge_match,) = rules(detect.frame(xy, edge, None), "EdgeToFace")
        self.assertAlmostEqual(edge_match["plane_angle"], 90)
        self.assertLess(edge_match["intersect_distance"], 1e-6)
        self.assertFalse(
            rules(detect.frame(xy, xy + [3.7, 0, 3.5], None), "FaceToFace")
        )
        self.assertFalse(
            rules(detect.frame(xy, edge + [0, 3.0, 0], None), "EdgeToFace")
        )
        cell = [15, 17, 16, 83, 78, 68]
        vectors = triclinic_vectors(cell, dtype=np.float64)
        split_l, split_r = xy.copy(), (xy + [0, 0, 3.8]).copy()
        split_l[2:4] += vectors[1]
        split_r[3:] -= vectors[2]
        (wrapped,) = rules(
            detect.frame(split_l, split_r + vectors[0], cell), "FaceToFace"
        )
        self.assertAlmostEqual(wrapped["distance"], 3.8, places=5)

    def test_triclinic_wrapping_independent_images(self):
        d = engine(molecule("C=O"), molecule("CO"))
        box = [11.0, 13.0, 15.0, 78.0, 82.0, 64.0]
        a, b, c = triclinic_vectors(box, dtype=np.float64)
        lig = ALDEHYDE.astype(float).copy()
        rec = ALCOHOL.astype(float).copy() + b - a
        lig[0] += c
        rec[-1] += a + c
        (hit,) = rules(d.frame(lig, rec, box), "HBAcceptor")
        self.assertAlmostEqual(hit["distance"], 2.85, places=5)
        self.assertAlmostEqual(hit["DHA_angle"], 180, places=4)
        self.assertEqual(hit["parent_indices"]["protein"], (1, 5))


def make_files(directory):
    lig, donor = molecule("C=O"), molecule("CO")
    other = ALCOHOL[:, [1, 0, 2]]
    conformer = Chem.Conformer(4)
    for k, p in enumerate(ALDEHYDE):
        conformer.SetAtomPosition(k, p)
    lig.AddConformer(conformer)
    sdf = directory / "ligand.sdf"
    with Chem.SDWriter(str(sdf)) as writer:
        writer.write(lig)
    # Deliberately reverse the ligand order relative to its SDF.
    perm = list(reversed(range(4)))
    parts = [
        (donor, ALCOHOL, "SER", "A", 58, ["CB", "OG", "HB1", "HB2", "HB3", "HG"]),
        (donor, other, "SER", "B", 58, ["CB", "OG", "HB1", "HB2", "HB3", "HG"]),
        (
            Chem.RenumberAtoms(lig, perm),
            ALDEHYDE[perm],
            "LIG",
            "X",
            1,
            ["H2", "H1", "O1", "C1"],
        ),
    ]
    frames = [
        np.concatenate(
            (ALCOHOL + [0, 9 * (1 - a), 0], other + [9 * (1 - b), 0, 0], ALDEHYDE[perm])
        )
        for a, b in ((1, 0), (1, 1), (0, 1), (0, 0), (1, 0))
    ]
    return write_parts(directory, parts, frames)


def write_parts(directory, parts, frames):
    sdf = directory / "ligand.sdf"
    pdb_lines, psf_atoms, edges = [], [], []
    for mol, xyz, name, chain, resid, names in parts:
        offset = len(pdb_lines)
        for i, (p, n, atom) in enumerate(zip(xyz, names, mol.GetAtoms(), strict=True)):
            serial = i + offset + 1
            el = atom.GetSymbol()
            x, y, z = p
            record = "HETATM" if name == "LIG" else "ATOM  "
            pdb_lines.append(
                f"{record}{serial:5d} {n:>4s} {name:3s} {chain}{resid:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}"
            )
            psf_atoms.append(
                f"{serial} {chain} {resid} {name} {n} {el} 0.0 {atom.GetMass():.4f}"
            )
        edges.extend(
            (b.GetBeginAtomIdx() + offset + 1, b.GetEndAtomIdx() + offset + 1)
            for b in mol.GetBonds()
        )
    pdb, psf, xtc = (directory / s for s in ("pose.pdb", "bonds.psf", "frames.xtc"))
    pdb.write_text("\n".join(pdb_lines) + "\nEND\n")
    psf.write_text(
        "PSF NAMD\n\n1 !NTITLE\nREMARKS controlled MD contact fixture\n\n"
        + f"{len(psf_atoms)} !NATOM\n"
        + "\n".join(psf_atoms)
        + f"\n\n{len(edges)} !NBOND: bonds\n"
        + "\n".join(
            " ".join(f"{i} {j}" for i, j in edges[k : k + 4])
            for k in range(0, len(edges), 4)
        )
        + "\n"
    )
    ref = mda.Universe(str(pdb))
    ref.dimensions = [28, 32, 33, 90, 90, 90]
    with mda.Writer(str(xtc), n_atoms=len(ref.atoms)) as writer:
        for i, positions in enumerate(frames):
            ref.atoms.positions = positions
            ref.trajectory.ts.time = (i + 1) * 2
            writer.write(ref.atoms)
    return [
        "analyze",
        "--structure",
        str(pdb),
        "--topology",
        str(psf),
        "--trajectory",
        str(xtc),
        "--ligand-sdf",
        str(sdf),
        "--select",
        "resname LIG",
    ]


class AnalysisTests(unittest.TestCase):
    def test_actual_trajectory_overlap_gap_return_and_stride(self):
        with tempfile.TemporaryDirectory() as folder:
            tmp = Path(folder)
            args = make_files(tmp)

            def run(name, opts=()):
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(
                        main([*args, *opts, "--output", str(tmp / name)]), 0
                    )
                return tmp / name

            def read(out, name):
                with (out / name).open(newline="") as f:
                    return list(csv.DictReader(f))

            result = run("full")
            frames = read(result, "frames.csv")
            self.assertEqual([int(r["contacts"]) for r in frames], [1, 2, 1, 0, 1])
            self.assertEqual([float(r["time_ps"]) for r in frames], [2, 4, 6, 8, 10])
            rows = read(result, "contacts.csv")
            self.assertEqual({r["ligand_sdf_atoms"] for r in rows}, {"2"})
            self.assertEqual({r["ligand_topology_indices"] for r in rows}, {"14"})
            self.assertEqual(
                {r["donor_hydrogen_topology_index"] for r in rows}, {"5", "11"}
            )
            self.assertEqual(
                {(r["receptor_segid"], r["receptor_resid"]) for r in rows},
                {("A", "58"), ("B", "58")},
            )
            self.assertEqual({r["receptor_chain"] for r in rows}, {"A", "B"})
            self.assertTrue(all(r["receptor_atoms"] == "OG HG" for r in rows))
            self.assertEqual(
                {
                    (
                        r["receptor_segid"],
                        r["first_frame"],
                        r["last_frame"],
                        r["observations"],
                    )
                    for r in read(result, "events.csv")
                },
                {("A", "0", "1", "2"), ("B", "1", "2", "2"), ("A", "4", "4", "1")},
            )
            summ = json.loads((result / "analysis.json").read_text())
            self.assertEqual(summ["contact_observations"], 5)
            skip = run("sub", ["--start", "1", "--stop", "5", "--stride", "2"])
            self.assertEqual(
                [(r["frame_index"], r["contacts"]) for r in read(skip, "frames.csv")],
                [("1", "2"), ("3", "0")],
            )
            empty = run("empty", ["--start", "3", "--stop", "4"])
            self.assertEqual(read(empty, "contacts.csv"), [])
            self.assertEqual(read(empty, "events.csv"), [])
            for options in (
                ["--stop", "6"],
                ["--start", "4", "--stop", "4"],
                ["--stride", "0"],
            ):
                with contextlib.redirect_stderr(io.StringIO()):
                    self.assertEqual(
                        main([*args, *options, "--output", str(tmp / "bad")]), 2
                    )
                self.assertFalse((tmp / "bad").exists())

    def test_sdf_with_implicit_h_uses_real_topology_hydrogens(self):
        prot = molecule("CO")
        u = mda.Universe.empty(6, n_residues=1, trajectory=True)
        u.add_bonds([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in prot.GetBonds()])
        elems = np.array([a.GetSymbol() for a in prot.GetAtoms()])
        mapped = Correspondence({0: 0, 1: 1}, "fixture", "")
        mol, ids, sdf, missing = prepare_ligand(
            molecule("CO", False), mapped, u.atoms, elems
        )
        self.assertEqual(list(ids), list(range(6)))
        self.assertEqual(sdf, [1, 2, None, None, None, None])
        self.assertEqual(missing, [])
        (hit,) = rules(
            engine(mol, molecule("C=O")).frame(ALCOHOL, ALDEHYDE, None), "HBDonor"
        )
        self.assertEqual(hit["parent_indices"]["ligand"], (1, 5))
        _, _, _, missing = prepare_ligand(prot, mapped, u.atoms[:2], elems)
        self.assertEqual(missing, [2])
