"""Bibliographic entries embedded in player bundles and standalone intervals."""

from html import escape

REPOSITORY = "https://github.com/sylvestersakyi/ligpeek"
BETA = "0.5.0b1"
BETA_URL = f"{REPOSITORY}/tree/v{BETA}"

# Entries include human-readable bibliographic details for disconnected readers.
METHODS = (
    (
        "Interaction detection",
        "Bouysset & Fiorucci (2021). ProLIF: a library to encode molecular interactions as fingerprints.",
        "https://doi.org/10.1186/s13321-021-00548-6",
    ),
    (
        "Trajectory analysis",
        "Michaud-Agrawal et al. (2011). MDAnalysis: A toolkit for the analysis of molecular dynamics simulations.",
        "https://doi.org/10.1002/jcc.21787",
    ),
    (
        "Trajectory analysis",
        "Gowers et al. (2016). MDAnalysis: A Python Package for the Rapid Analysis of Molecular Dynamics Simulations.",
        "https://doi.org/10.25080/majora-629e541a-00e",
    ),
    (
        "Ligand chemistry and 2D drawing",
        "RDKit contributors. RDKit: Open-source cheminformatics. Cite the installed release.",
        "https://www.rdkit.org/docs/Overview.html#citing-the-rdkit",
    ),
    (
        "3D rendering",
        "Sehnal et al. (2021). Mol* Viewer: modern web app for 3D visualization and analysis of large biomolecular structures.",
        "https://doi.org/10.1093/nar/gkab314",
    ),
    (
        "Atom mapping by graph matching",
        "Hagberg, Schult & Swart (2008). Exploring network structure, dynamics, and function using NetworkX.",
        "https://doi.org/10.25080/TCWV9851",
    ),
    (
        "Coordinate arrays and numerical operations",
        "Harris et al. (2020). Array programming with NumPy.",
        "https://doi.org/10.1038/s41586-020-2649-2",
    ),
)
OPENMM = (
    "OpenMM",
    "Eastman et al. (2024, published online 2023). OpenMM 8: Molecular Dynamics Simulation with Machine Learning Potentials.",
    "https://doi.org/10.1021/acs.jpcb.3c06662",
)
CARTOON = (
    (
        "Secondary-structure calculation",
        "McGibbon et al. (2015). MDTraj: A Modern Open Library for the Analysis of Molecular Dynamics Trajectories.",
        "https://doi.org/10.1016/j.bpj.2015.08.015",
    ),
    (
        "DSSP method",
        "Kabsch & Sander (1983). Dictionary of protein secondary structure: Pattern recognition of hydrogen-bonded and geometrical features.",
        "https://doi.org/10.1002/bip.360221211",
    ),
)
DEMO = (
    (
        "Benchmark inputs",
        "Ross et al. (2023). The maximal and current accuracy of rigorous protein-ligand binding free energy calculations.",
        "https://doi.org/10.1038/s42004-023-01019-9",
    ),
    (
        "Protein force field",
        "Maier et al. (2015). ff14SB: Improving the Accuracy of Protein Side Chain and Backbone Parameters from ff99SB.",
        "https://doi.org/10.1021/acs.jctc.5b00255",
    ),
    (
        "Water model",
        "Jorgensen et al. (1983). Comparison of simple potential functions for simulating liquid water.",
        "https://doi.org/10.1063/1.445869",
    ),
    (
        "Sodium and chloride parameters",
        "Joung & Cheatham (2008). Determination of alkali and halide monovalent ion parameters for use in explicitly solvated biomolecular simulations.",
        "https://doi.org/10.1021/jp8001614",
    ),
    (
        "Water-model-specific ions",
        "Joung & Cheatham (2009). Molecular dynamics simulations of the dynamic and energetic properties of alkali and halide ions using water-model-specific ion parameters.",
        "https://doi.org/10.1021/jp902584c",
    ),
    (
        "Ligand force field",
        "Boothroyd et al. (2023). Development and Benchmarking of Open Force Field 2.0.0: The Sage Small Molecule Force Field.",
        "https://doi.org/10.1021/acs.jctc.3c00039",
    ),
    (
        "AM1-BCC charge model specified by Sage",
        "Jakalian, Jack & Bayly (2002). Fast, efficient generation of high-quality atomic charges. AM1-BCC model: II. Parameterization and validation.",
        "https://doi.org/10.1002/jcc.10128",
    ),
)


def reference_list(entries):
    items = []
    for role, reference, url in entries:
        link = escape(url, quote=True)
        items.append(
            f'<li><strong>{escape(role)}.</strong> {escape(reference)} <a href="{link}">{link}</a></li>'
        )
    return "<ul>" + "".join(items) + "</ul>"


def report_credits(manifest, is_demo):
    player_version = manifest.get("playerVersion")
    software = manifest.get("software") or {}
    # The published demo includes data exported before its tagged release.
    version = BETA if is_demo and player_version == "0.5.0a2" else player_version
    url = BETA_URL if version == BETA else REPOSITORY
    label = f" (Version {escape(version)})" if version else ""
    year = "2026" if version in {BETA, "0.5.0a2", "0.4.0a1"} else "n.d."
    citation = f'Sakyi, S. ({year}). <i>LigPeek</i>{label} [Computer software]. GitHub. <a href="{url}">{url}</a>'
    details = ["<h3>Citing LigPeek</h3>", f"<p>{citation}</p>"]
    analysis = software.get("ligpeek")
    if analysis and analysis != player_version:
        details.append(
            f"<p>Contact analysis generated with LigPeek {escape(analysis)}.</p>"
        )
    refs = list(METHODS)
    if software.get("rdkit") == "2024.9.2":
        refs.append(
            (
                "Recorded RDKit release",
                "RDKit contributors (2024). rdkit/rdkit: 2024_09_2 (Q3 2024) Release.",
                "https://doi.org/10.5281/zenodo.13990314",
            )
        )
    if manifest.get("backbonePaths"):
        refs.extend(CARTOON)
    # The analysis uses OpenMM's templates when its topology input is a PDB.
    inputs = manifest.get("inputs") or {}
    if is_demo or str(
        inputs.get("topology") or inputs.get("structure", "")
    ).lower().endswith((".pdb", ".ent")):
        refs.append(OPENMM)
    details.append(
        "<details><summary>Scientific software and methods</summary>"
        + reference_list(refs)
        + "</details>"
    )
    if is_demo:
        details.append(
            "<details><summary>TYK2 simulation references</summary>"
            + reference_list(DEMO)
            + "</details>"
        )
    details.append(
        f'<p><a href="{REPOSITORY}/blob/main/CREDITS.md">Full software and development credits</a></p>'
    )
    return "".join(details)
