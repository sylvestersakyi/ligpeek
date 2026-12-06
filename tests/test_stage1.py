import contextlib
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from ligpeek.cli import main
from ligpeek.mapping import ReviewError, assign_atoms
from ligpeek.reader import _choose_ligand, _identity_elements, _source_time


def embedded(smiles, with_h=True):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=18) == 0
    return mol if with_h else Chem.RemoveHs(mol)


def topology(mol):
    return (
        list(range(mol.GetNumAtoms())),
        [a.GetSymbol() for a in mol.GetAtoms()],
        mol.GetConformer().GetPositions(),
        [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()],
    )


class CorrespondenceTests(unittest.TestCase):
    def test_reordered_explicit_atoms(self):
        ref = embedded("CCO")
        ids = list(reversed(range(ref.GetNumAtoms())))
        reordered = Chem.RenumberAtoms(ref, ids)
        result = assign_atoms(reordered, *topology(ref))
        self.assertEqual(result.pairs, dict(enumerate(ids)))

    def test_translated_unique_graph(self):
        ref = embedded("CCO", False)
        ids, elems, xyz, edges = topology(ref)
        result = assign_atoms(ref, ids, elems, xyz + 15, edges)
        self.assertEqual(result.method, "Unique element and connectivity match")

    def test_symmetric_requires_human_assignment(self):
        ref = embedded("CC", False)
        ids, elems, xyz, edges = topology(ref)
        with self.assertRaisesRegex(ReviewError, "Ambiguous"):
            assign_atoms(ref, ids, elems, xyz + 15, edges)
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "confirmed.csv"
            path.write_text("sdf_atom,topology_index\n1,1\n2,0\n")
            self.assertEqual(
                assign_atoms(ref, ids, elems, xyz + 15, edges, map_path=path).pairs, {0: 1, 1: 0}
            )
            path.write_text("sdf_atom,topology_index\n1,0\n2,0\n")
            with self.assertRaisesRegex(ReviewError, "exactly once"):
                assign_atoms(ref, ids, elems, xyz + 15, edges, map_path=path)

    def test_missing_bonds_with_different_pose(self):
        ref = embedded("CCO", False)
        ids, elems, xyz, _ = topology(ref)
        with self.assertRaisesRegex(ReviewError, "bonds are missing"):
            assign_atoms(ref, ids, elems, xyz + 15, [])

    def test_bonds_and_elements_checked(self):
        ref = embedded("CCO", False)
        ids, elems, xyz, edges = topology(ref)
        with self.assertRaisesRegex(ReviewError, "bonds disagree"):
            assign_atoms(ref, ids, elems, xyz, [(0, 2), (1, 2)])
        with self.assertRaisesRegex(ReviewError, "element counts"):
            assign_atoms(ref, ids, ["C", "C", "N"], xyz, edges)

    def test_reference_wrapped_by_one_box(self):
        ref = embedded("CO")
        ids, elems, xyz, edges = topology(ref)
        xyz[0, 0] += 20
        result = assign_atoms(ref, ids, elems, xyz, edges, box=[20, 20, 20, 90, 90, 90])
        self.assertEqual(result.pairs, dict(enumerate(ids)))

    def test_implicit_sdf_and_explicit_topology(self):
        ref = embedded("CCO")
        result = assign_atoms(Chem.RemoveHs(ref), *topology(ref))
        self.assertEqual(len(result.pairs), 3)
        self.assertIn("Heavy-atom", result.hydrogen_note)


class ReaderTests(unittest.TestCase):
    def test_separate_structure_cannot_swap_identical_residue_copies(self):
        with tempfile.TemporaryDirectory() as folder:
            files = []
            for label, order in (("top", (1, 2)), ("swapped", (2, 1))):
                file = Path(folder) / f"{label}.pdb"
                lines = [
                    f"HETATM{i:5d}  C1  LIG A{r:4d}       0.000   0.000   0.000  1.00  0.00           C"
                    for i, r in enumerate(order, 1)
                ]
                file.write_text("\n".join(lines) + "\nEND\n")
                files.append(file)
            u = mda.Universe(str(files[0]), to_guess=())
            try:
                with self.assertRaisesRegex(ReviewError, "resids order"):
                    _identity_elements(u, files[1], files[0])
            finally:
                u.trajectory.close()

    def test_multiple_identical_ligand_copies_require_selection(self):
        u = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 1, 1], trajectory=True)
        u.add_TopologyAttr("names", ["C1", "O2", "C1", "O2"])
        u.add_TopologyAttr("resnames", ["LIG", "LIG"])
        u.add_TopologyAttr("resids", [5, 6])
        elements = np.array(["C", "O", "C", "O"])
        mol = embedded("CO", False)
        with self.assertRaisesRegex(ReviewError, "resindex 1"):
            _choose_ligand(u, mol, elements, None)
        with self.assertRaisesRegex(ReviewError, "entire ligand"):
            _choose_ligand(u, mol, elements, "index 0")
        self.assertEqual(_choose_ligand(u, mol, elements, "resindex 1").indices.tolist(), [2, 3])

    def test_missing_time_remains_unspecified(self):
        ts = mda.coordinates.base.Timestep(1)
        self.assertIsNone(_source_time(ts))
        ts.time = 0.0
        self.assertEqual(_source_time(ts), 0.0)

    def test_separate_psf_pdb_dcd_and_sdf(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            ligand = embedded("CO", False)
            ligand.SetProp("_Name", "two-atom fixture")
            sdf = tmp / "ligand.sdf"
            writer = Chem.SDWriter(str(sdf))
            writer.write(ligand)
            writer.close()
            pdb = tmp / "pose.pdb"
            xyz = ligand.GetConformer().GetPositions()
            lines = []
            for serial, (el, pos) in enumerate(zip(("C", "O"), xyz), 1):
                name = el + str(serial)
                x, y, z = pos
                lines.append(
                    f"HETATM{serial:5d} {name:>4s} LIG A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}"
                )
            pdb.write_text("\n".join(lines) + "\nCONECT    1    2\nEND\n")
            psf = tmp / "system.psf"
            psf.write_text(
                "PSF NAMD\n\n1 !NTITLE\nREMARKS test\n\n2 !NATOM\n"
                "1 A 1 LIG C1 C 0.0 12.01\n2 A 1 LIG O2 O 0.0 16.00\n\n"
                "1 !NBOND: bonds\n1 2\n"
            )
            u = mda.Universe(str(pdb))
            u.dimensions = [25, 25, 25, 90, 90, 90]
            dcd = tmp / "run.dcd"
            with mda.Writer(str(dcd), n_atoms=2, dt=2.0) as traj:
                for n in range(3):
                    u.atoms.positions = xyz + n
                    traj.write(u.atoms)
            output = tmp / "result"
            argv = [
                "review",
                "--structure",
                str(pdb),
                "--topology",
                str(psf),
                "--trajectory",
                str(dcd),
                "--ligand-sdf",
                str(sdf),
                "--output",
                str(output),
            ]
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main(argv), 0)
            data = json.loads((output / "review.json").read_text())
            self.assertEqual(data["frames"]["count"], 3)
            self.assertAlmostEqual(data["frames"]["stride_ps"], 2.0, places=4)
            self.assertEqual([a["atom_name"] for a in data["atoms"]], ["C1", "O2"])
            with (output / "frames.csv").open() as f:
                self.assertEqual([int(r["frame_index"]) for r in csv.DictReader(f)], [0, 1, 2])
            self.assertIn('class="atom-target"', (output / "index.html").read_text())
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(main(argv), 2)
            psf.write_text(psf.read_text().replace("LIG C1", "LIG Z9"))
            argv[-1] = str(tmp / "bad-output")
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(main(argv), 2)
            self.assertFalse(Path(argv[-1]).exists())


if __name__ == "__main__":
    unittest.main()
