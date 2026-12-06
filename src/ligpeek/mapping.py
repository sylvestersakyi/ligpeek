"""Map explicit SDF atoms onto one simulation residue, without assuming atom order."""

import csv
from collections import Counter
from dataclasses import dataclass

import networkx as nx
import numpy as np
from MDAnalysis.lib.distances import distance_array
from rdkit import Chem


class ReviewError(ValueError):
    pass


def load_sdf(path):
    supplier = Chem.SDMolSupplier(str(path), removeHs=False, strictParsing=True)
    if len(supplier) != 1:
        raise ReviewError("Provide a readable SDF containing one ligand record.")
    mol = supplier[0]
    if mol is None or not mol.GetNumAtoms():
        raise ReviewError("The ligand SDF has no atoms.")
    if any(a.GetAtomicNum() == 0 or a.HasQuery() for a in mol.GetAtoms()) or any(
        b.HasQuery() or b.GetBondType() == Chem.BondType.UNSPECIFIED for b in mol.GetBonds()
    ):
        raise ReviewError("Provide a ligand SDF with identified elements and explicit chemical bond orders.")
    return mol


@dataclass
class Correspondence:
    # Pairs are (zero-based SDF index, zero-based topology index).
    pairs: dict[int, int]
    method: str
    hydrogen_note: str


def _read_confirmation(path):
    with path.open(newline="") as src:
        reader = csv.DictReader(src)
        if not {"sdf_atom", "topology_index"}.issubset(reader.fieldnames or []):
            raise ReviewError(
                "Atom map must include sdf_atom (one-based) and topology_index (zero-based)."
            )
        mapping = {}
        for row in reader:
            key = int(row["sdf_atom"]) - 1
            if key in mapping:
                raise ReviewError(f"Duplicate SDF atom {key + 1} in the supplied map.")
            mapping[key] = int(row["topology_index"])
    return mapping


def _edges(graph):
    return {frozenset(pair) for pair in graph.edges}


def assign_atoms(mol, indices, elements, reference_xyz, bonds, box=None, map_path=None):
    """Prefer an unambiguous same-coordinate match; otherwise require a unique graph match."""
    sdf_elements = {a.GetIdx(): a.GetSymbol() for a in mol.GetAtoms()}
    sim_elements = dict(zip(map(int, indices), elements, strict=True))
    hydrogen_note = ""
    if ("H" in sdf_elements.values()) != ("H" in sim_elements.values()):
        sdf_elements = {i: e for i, e in sdf_elements.items() if e != "H"}
        sim_elements = {i: e for i, e in sim_elements.items() if e != "H"}
        hydrogen_note = "Heavy-atom correspondence. Explicit hydrogens occur in only one input."
    if Counter(sdf_elements.values()) != Counter(sim_elements.values()):
        raise ReviewError(
            "Ligand element counts differ. Check the selected residue and protonation."
        )
    sim_graph = nx.Graph()
    sim_graph.add_nodes_from((i, {"element": e}) for i, e in sim_elements.items())
    sim_graph.add_edges_from((i, j) for i, j in bonds if i in sim_elements and j in sim_elements)
    sdf_graph = nx.Graph()
    sdf_graph.add_nodes_from((i, {"element": e}) for i, e in sdf_elements.items())
    sdf_graph.add_edges_from(
        (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in sdf_elements and b.GetEndAtomIdx() in sdf_elements
    )
    sim_edges = _edges(sim_graph)

    def validate(mapping):
        if set(mapping) != set(sdf_elements) or set(mapping.values()) != set(sim_elements):
            raise ReviewError(
                "The atom map must cover the matched atoms exactly once on each side."
            )
        if any(sdf_elements[i] != sim_elements[j] for i, j in mapping.items()):
            raise ReviewError("The atom map pairs different chemical elements.")
        if sim_edges and _edges(nx.relabel_nodes(sdf_graph, mapping)) != sim_edges:
            raise ReviewError("The SDF and topology ligand bonds disagree with the atom map.")

    if map_path is not None:
        supplied = _read_confirmation(map_path)
        validate(supplied)
        return Correspondence(supplied, "User-confirmed map", hydrogen_note)

    # Rounding a PDB coordinate can change the position by <0.001 angstrom.
    # The tight tolerance intentionally does not equate two different ligand poses.
    if mol.GetNumConformers() and mol.GetConformer().Is3D():
        sdf_ids = list(sdf_elements)
        sim_ids = [i for i in indices if int(i) in sim_elements]
        kept = [k for k, i in enumerate(indices) if int(i) in sim_elements]
        xyz = mol.GetConformer().GetPositions()[sdf_ids]
        dist = distance_array(xyz, np.asarray(reference_xyz)[kept], box=box)
        candidates = (dist <= 0.02) & np.equal.outer(
            list(sdf_elements.values()), [sim_elements[int(i)] for i in sim_ids]
        )
        if (candidates.sum(axis=0) == 1).all() and (candidates.sum(axis=1) == 1).all():
            mapping = {
                i: int(sim_ids[k]) for i, k in zip(sdf_ids, candidates.argmax(axis=1), strict=True)
            }
            validate(mapping)
            return Correspondence(mapping, "Unique reference-coordinate match", hydrogen_note)

    if not sim_edges and sdf_graph.number_of_edges():
        raise ReviewError(
            "Reference coordinates do not identify the atoms and ligand topology bonds are missing. "
            "Supply bonded topology or a confirmed --atom-map CSV."
        )
    matcher = nx.algorithms.isomorphism.GraphMatcher(
        sdf_graph,
        sim_graph,
        node_match=nx.algorithms.isomorphism.categorical_node_match("element", None),
    )
    matches = matcher.isomorphisms_iter()
    first = next(matches, None)
    if first is None:
        raise ReviewError(
            "The ligand SDF and selected topology residue have different connectivity."
        )
    other = next(matches, None)
    if other is not None:
        atom = next(i for i in first if first[i] != other[i])
        listing = ", ".join(f"{int(j)}:{e}" for j, e in sim_elements.items())
        raise ReviewError(
            f"Ambiguous correspondence. SDF atom {atom + 1} can match topology index "
            f"{first[atom]} or {other[atom]}. Confirm the intended assignment with --atom-map CSV "
            "(columns sdf_atom,topology_index), or supply a pose-matched SDF. "
            f"Selected topology atoms (index:element): {listing}"
        )
    validate(first)
    return Correspondence(first, "Unique element and connectivity match", hydrogen_note)
