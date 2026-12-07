"""Self-contained identity and notices for local and static reports."""

import base64
import html
from importlib.resources import files

from .credits import report_credits


def template(name, manifest=None):
    package = files("ligpeek")
    assets = package.joinpath("assets")
    icon = base64.b64encode(assets.joinpath("ligpeek.svg").read_bytes()).decode("ascii")
    page = package.joinpath(name).read_text(encoding="utf8")
    page = page.replace("__LIGPEEK_ICON__", "data:image/svg+xml;base64," + icon)
    if name != "player.html":
        return page
    source = (manifest or {}).get("inputSha256", {})
    is_demo = (
        source.get("trajectory")
        == "c7de5698f99aaa5fbbdce6d42940357d1af5ce39f0f56dba94984a6c8c46be6f"
        and source.get("ligand_sdf")
        == "c9595f2e2e5012bf9bcb968976a24bf7c7190230bc45104f452e0ce9bf81be5d"
    )
    text = assets.joinpath("ligpeek-license.txt").read_text(encoding="utf8")
    notices = (
        "<details><summary>LigPeek license</summary><pre>"
        + html.escape(text)
        + "</pre></details>"
    )
    if is_demo:
        text = assets.joinpath("tyk2-notices.txt").read_text(encoding="utf8")
        notices += (
            "<h3>TYK2–jmc_28 example</h3><p>The 10 ns conventional OpenMM trajectory was generated on Crotone. "
            "The starting receptor and ligand came from the Open Free Energy prepared JACS set, adapted from "
            'the public FEP+ benchmark. <a href="https://doi.org/10.1038/s42004-023-01019-9">Ross et al. (2023)</a> · '
            '<a href="https://github.com/OpenFreeEnergy/IndustryBenchmarks2024/tree/28bc504031c6096d9da99bb2668a5969ed1308d4/industry_benchmarks/input_structures/prepared_structures/jacs_set/tyk2">Prepared inputs</a></p>'
            "<p>The Gallicchio Lab builder by Emilio Gallicchio adapts code by Bill Swope. "
            "It used OpenFF Toolkit and openmmforcefields with Sage 2.0.0, ff14SB and TIP3P water "
            "with Joung–Cheatham ions. AToM-OpenMM supplied restraint utilities during preparation.</p>"
            "<details><summary>Dataset licenses and input provenance</summary><pre>"
            + html.escape(text)
            + "</pre></details>"
        )
    return page.replace(
        "<!--PROJECT-NOTICES-->", report_credits(manifest or {}, is_demo) + notices
    )
