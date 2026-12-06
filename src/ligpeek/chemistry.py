"""Establish one chemistry graph per partner before reading trajectory frames."""

from collections import defaultdict

import numpy as np
from MDAnalysis.exceptions import NoDataError
from rdkit import Chem

from .mapping import ReviewError
from .reader import _bond_pairs


def prepare_protein(ref, topfile, protein, elements):
    if not len(protein):
        raise ReviewError("No protein residues were recognized in the topology.")
    ids = protein.indices
    if not all(elements[ids]):
        raise ReviewError("Provide a reference with elements for every protein atom.")
    with_h = set(protein.resindices[elements[ids] == "H"])
    if set(protein.resindices) - with_h:
        raise ReviewError(
            "Stage 2 needs an all-atom protein with explicit hydrogen coordinates in every residue."
        )
    try:
        ref.atoms.elements
    except NoDataError:
        ref.add_TopologyAttr("elements", elements)
    else:
        ref.atoms.elements = elements
    if topfile.suffix.lower() in {".pdb", ".ent"}:
        # Most PDBs omit standard peptide bonds from CONECT. Use named residue
        # templates, which retain the caps and inter-residue chemistry.
        from openmm.app import PDBFile

        native = PDBFile(str(topfile)).topology
        native_atoms = list(native.atoms())
        if len(native_atoms) != len(ref.atoms) or any(
            native_atoms[i].element is None
            or native_atoms[i].element.symbol != elements[i]
            for i in ids
        ):
            raise ReviewError(
                "PDB template atom order differs from the input. Supply a bonded topology."
            )
        selected = set(ids)
        bonds = [
            (a.index, b.index)
            for a, b in native.bonds()
            if a.index in selected and b.index in selected
        ]
        ref.add_bonds(bonds)
        source = "OpenMM PDB residue templates and input CONECT records"
    else:
        source = "Bonds from the supplied simulation topology"
    pairs = _bond_pairs(protein)
    bonded = {i for edge in pairs for i in edge}
    if any(i not in bonded for i in ids):
        raise ReviewError(
            "Protein connectivity is incomplete. Supply a bonded topology with explicit hydrogens."
        )
    mol = protein.convert_to.rdkit(cache=False)
    Chem.SanitizeMol(mol)
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ReviewError(
            "Protein chemistry contains an unresolved radical. Check connectivity and protonation."
        )
    idx = np.array([ids[a.GetIntProp("_MDAnalysis_index")] for a in mol.GetAtoms()])
    return mol, idx, source


def prepare_ligand(mol, assignment, atoms, elements):
    """Keep SDF chemistry and numbers. Only use hydrogens with source coordinates."""
    mol = Chem.Mol(mol)
    pairs = assignment.pairs
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        atom.SetIntProp("sdf_atom", i + 1)
        if i in pairs:
            atom.SetIntProp("topology_index", int(pairs[i]))
    if any(a.GetAtomicNum() == 1 and a.GetIdx() not in pairs for a in mol.GetAtoms()):
        mol = Chem.RemoveHs(mol)
    extra = {int(i) for i in atoms.indices if elements[i] == "H"} - set(pairs.values())
    if extra:
        heavy = {
            a.GetIntProp("topology_index"): a.GetIdx()
            for a in mol.GetAtoms()
            if a.GetAtomicNum() > 1
        }
        parents = defaultdict(list)
        for a, b in _bond_pairs(atoms):
            if a in extra and b in heavy:
                parents[a].append(heavy[b])
            if b in extra and a in heavy:
                parents[b].append(heavy[a])
        if any(len(parents[i]) != 1 for i in extra):
            raise ReviewError(
                "A trajectory ligand hydrogen has no unique bonded parent. Supply a bonded topology or an SDF with the mapped hydrogens."
            )
        protonation = defaultdict(list)
        for i in sorted(extra):
            protonation[parents[i][0]].append(i)
        edit = Chem.RWMol(mol)
        for parent, children in protonation.items():
            atom = edit.GetAtomWithIdx(parent)
            if atom.GetNumImplicitHs() + atom.GetNumExplicitHs() != len(children):
                raise ReviewError(
                    "Ligand SDF and trajectory hydrogen counts disagree at a mapped atom. Check protonation."
                )
            atom.SetNumExplicitHs(0)
            atom.SetNoImplicit(True)
            for j in children:
                hydrogen = Chem.Atom("H")
                hydrogen.SetIntProp("topology_index", j)
                edit.AddBond(parent, edit.AddAtom(hydrogen), Chem.BondType.SINGLE)
        mol = edit.GetMol()
        Chem.SanitizeMol(mol)
    if any(not a.HasProp("topology_index") for a in mol.GetAtoms()):
        raise ReviewError("One or more ligand atoms lack a trajectory coordinate.")
    ids = np.array([a.GetIntProp("topology_index") for a in mol.GetAtoms()])
    sdf = [
        a.GetIntProp("sdf_atom") if a.HasProp("sdf_atom") else None
        for a in mol.GetAtoms()
    ]
    missing_donor_h = [
        sdf[a.GetIdx()]
        for a in mol.GetAtoms()
        if a.GetAtomicNum() in (7, 8, 16)
        and a.GetNumExplicitHs() + a.GetNumImplicitHs() > 0
    ]
    return mol, ids, sdf, missing_donor_h
