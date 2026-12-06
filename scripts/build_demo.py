"""Create the public GitHub Pages site from the verified, complete TYK2 player."""

import argparse
import io
from pathlib import Path
import re
import shutil

from ligpeek.offline import render_player, source_manifest, write_offline


PREVIEW_TITLE = "LigPeek | Explore protein–ligand contacts in 2D"
PREVIEW_DESCRIPTION = (
    "See which residues contact your ligand as a molecular dynamics trajectory plays. "
    "Explore the full 10 ns TYK2 demo in 2D and 3D."
)
DEMO_URL = "https://sylvestersakyi.github.io/ligpeek/"


def build(bundle, output):
    page = (bundle / "index.html").read_text()
    manifest = source_manifest(page)
    if manifest["inputSha256"].get(
        "trajectory"
    ) != "c7de5698f99aaa5fbbdce6d42940357d1af5ce39f0f56dba94984a6c8c46be6f" or manifest[
        "frames"
    ] != [[i, 2 * (i + 1)] for i in range(5000)]:
        raise ValueError(
            "The public demo requires the verified 5,000-frame TYK2 trajectory."
        )
    output.mkdir(parents=True, exist_ok=False)
    (output / ".nojekyll").touch()
    assets = output / "assets"
    assets.mkdir()
    from importlib.resources import files

    for f in files("ligpeek").joinpath("assets").iterdir():
        if f.is_file():
            (assets / f.name).write_bytes(f.read_bytes())
    dest = output / "chunks"
    dest.mkdir()
    for i in range(
        (len(manifest["frames"]) + manifest["chunkSize"] - 1) // manifest["chunkSize"]
    ):
        shutil.copyfile(bundle / "chunks" / f"{i}.js", dest / f"{i}.js")
    actions = (
        '<nav class="local-actions"><a href="https://github.com/sylvestersakyi/ligpeek#open-your-own-trajectory">'
        'Analyze your own trajectory</a><button type="button" id="downloadRange">Export interval</button></nav>'
    )
    preview = Path(__file__).with_name("ligpeek-preview.png")
    shutil.copyfile(preview, output / preview.name)
    share_head = f"""<title>{PREVIEW_TITLE}</title>
<meta name="description" content="{PREVIEW_DESCRIPTION}">
<meta property="og:type" content="website">
<meta property="og:site_name" content="LigPeek">
<meta property="og:url" content="{DEMO_URL}">
<meta property="og:title" content="{PREVIEW_TITLE}">
<meta property="og:description" content="{PREVIEW_DESCRIPTION}">
<meta property="og:image" content="{DEMO_URL}{preview.name}">
<meta property="og:image:width" content="1200">
<meta property="og:image:height" content="627">
<meta property="og:image:alt" content="LigPeek showing the TYK2 ligand contact diagram beside the 3D binding pocket.">
"""
    site = render_player(page, manifest).replace("<!--LOCAL-ACTIONS-->", actions)
    (output / "index.html").write_text(site.replace("<title>LigPeek</title>", share_head))
    stream = io.BytesIO()
    write_offline(bundle, stream, first=0, last=0)
    shell = stream.getvalue().decode()
    shell, n = re.subn(
        r'(<script id="manifest" type="application/json">).*?(</script>)',
        r"\g<1><!--REPORT-MANIFEST-->\g<2>",
        shell,
        flags=re.S,
    )
    assert n == 1
    shell, n = re.subn(
        r'<script type="application/json" id="chunk-0">.*?</script>',
        "<!--REPORT-CHUNKS-->",
        shell,
        flags=re.S,
    )
    assert n == 1
    (assets / "report-template.txt").write_text(shell)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.bundle, args.output)
