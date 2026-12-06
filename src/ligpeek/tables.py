"""A bounded, offline table for inspecting the contact measurements."""

import csv
import json
from .branding import template as branded_template
from itertools import islice


def write_analysis_page(stage, summary):
    with (stage / "events.csv").open(newline="") as stream:
        sample = list(islice(csv.DictReader(stream), 5000))
    sample.sort(key=lambda r: (int(r["first_frame"]), r["contact_id"]))
    columns = (
        "interaction",
        "subtype",
        "ligand_sdf_atoms",
        "ligand_atoms",
        "receptor_chain",
        "receptor_segid",
        "receptor_resname",
        "receptor_resid",
        "receptor_icode",
        "receptor_atoms",
        "first_frame",
        "last_frame",
        "first_time_ps",
        "last_time_ps",
        "observations",
        "donor_hydrogen_sdf_atom",
    )
    with (stage / "atom-map.csv").open(newline="") as stream:
        atoms = [
            [r["sdf_atom"], r["atom_name"]]
            for r in csv.DictReader(stream)
            if r["sdf_atom"]
        ]
    data = {
        "summary": {
            k: summary[k]
            for k in (
                "frames_analyzed",
                "first_time_ps",
                "last_time_ps",
                "stride",
                "contact_observations",
                "contact_runs",
                "frames_by_type",
                "observations_by_type",
            )
        },
        "name": summary["ligand"]["name"],
        "missing": summary["ligand"]["donor_sites_without_hydrogen_coordinates_sdf"],
        "atoms": atoms,
        "runs": [[r[k] for k in columns] for r in sample],
    }
    template = branded_template("tables.html")
    encoded = json.dumps(data, ensure_ascii=True, separators=(",", ":")).replace(
        "<", "\\u003c"
    )
    (stage / "index.html").write_text(template.replace("__ANALYSIS_DATA__", encoded))
