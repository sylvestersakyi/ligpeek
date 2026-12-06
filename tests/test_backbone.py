import unittest

import MDAnalysis as mda
import numpy as np
from rdkit import Chem

from ligpeek.backbone import Backbone


class BackboneTests(unittest.TestCase):
    def test_expansion_stops_at_missing_atoms_and_broken_peptides(self):
        groups = np.repeat(np.arange(18), 4)
        u = mda.Universe.empty(len(groups), n_residues=18, atom_resindex=groups)
        names = ["N", "CA", "C", "O"] * 18
        names[7 * 4 + 3] = "CB"  # Residue 7 has no carbonyl oxygen.
        u.add_TopologyAttr("names", names)
        u.add_TopologyAttr("resnames", ["ALA"] * 18)
        mol = Chem.RWMol()
        for name in names:
            mol.AddAtom(Chem.Atom(name[0]))
        for i in range(17):
            if i != 10:
                mol.AddBond(4 * i + 2, 4 * (i + 1), Chem.BondType.SINGLE)
        backbone = Backbone(u, mol, np.arange(len(groups)), {6, 10, 11})
        self.assertEqual(
            backbone.paths, [list(range(2, 7)), [8, 9, 10], list(range(11, 16))]
        )
        self.assertEqual(backbone.topology.n_chains, 3)
        self.assertEqual(len(backbone.visible), 13)
