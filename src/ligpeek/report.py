import csv
import html
import json
from .branding import template as branded_template

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D


def drawing(source, mapped, hide_hydrogens):
    mol = Chem.Mol(source)
    for atom in mol.GetAtoms():
        atom.SetIntProp("_reviewNumber", atom.GetIdx() + 1)
        for prop in ("atomLabel", "molFileAlias", "_displayLabel", "_displayLabelW"):
            if atom.HasProp(prop):
                atom.ClearProp(prop)
    if hide_hydrogens:
        mol = Chem.RemoveHs(mol)
    rdDepictor.Compute2DCoords(mol, canonOrient=True)
    for atom in mol.GetAtoms():
        atom.SetProp("atomNote", str(atom.GetIntProp("_reviewNumber")))
    drawer = rdMolDraw2D.MolDraw2DSVG(760, 490)
    options = drawer.drawOptions()
    options.padding = 0.095
    options.annotationFontScale = 0.79
    options.bondLineWidth = 2.3
    options.clearBackground = False
    mol = rdMolDraw2D.PrepareMolForDrawing(mol, addChiralHs=False)
    drawer.DrawMolecule(mol)
    points = {}
    targets = []
    for atom in mol.GetAtoms():
        num = atom.GetIntProp("_reviewNumber")
        if num not in mapped:
            continue
        pos = drawer.GetDrawCoords(atom.GetIdx())
        points[num] = [pos.x, -pos.y, 0.0]
        label = f"{atom.GetSymbol()} · SDF atom {num}"
        targets.append(
            f'<circle class="atom-target" data-atom="{num}" cx="{pos.x:.3f}" cy="{pos.y:.3f}" '
            f'r="13"><title>{html.escape(label)}</title></circle>'
        )
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    svg = svg[svg.index("<svg ") :].replace("</svg>", "".join(targets) + "</svg>")
    return svg, points


def export_review(folder, mol, data):
    records = data["atoms"]
    mapped = {a["sdf_atom"] for a in records}
    skeleton, points = drawing(mol, mapped, True)
    has_h = any(a["element"] == "H" for a in records)
    full = drawing(mol, mapped, False)[0] if has_h else ""
    # Rigidly orient the 3D camera toward the 2D drawing while preserving all 3D geometry.
    anchors = [a for a in records if a["sdf_atom"] in points and a["element"] != "H"]
    rotation = np.eye(3)
    if len(anchors) >= 3:
        xyz = np.array([a["xyz"] for a in anchors])
        xy = np.array([points[a["sdf_atom"]] for a in anchors])
        u, _, vt = np.linalg.svd((xyz - xyz.mean(axis=0)).T @ (xy - xy.mean(axis=0)))
        u[:, -1] *= np.linalg.det(u @ vt)
        rotation = u @ vt
    data["view_rotation"] = rotation.tolist()
    data["position_unit"] = "angstrom"
    data["pose_frame_index"] = 0
    payload = json.dumps(data, allow_nan=False, ensure_ascii=True, separators=(",", ":"))
    (folder / "review.json").write_text(payload + "\n", encoding="utf-8")
    with (folder / "atom-map.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, ["sdf_atom", "topology_index", "atom_name", "element"], extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(records)
    template = branded_template("review.html")
    page = template.replace("<!--SKELETON-->", skeleton).replace("<!--EXPLICIT-->", full)
    # The payload is inside a script element. Escaping '<' keeps filenames and SDF titles inert.
    page = page.replace("/*REVIEW_DATA*/", payload.replace("<", "\\u003c"))
    (folder / "index.html").write_text(page, encoding="utf-8")
