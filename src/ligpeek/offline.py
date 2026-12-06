"""Pack a window of a local player into one portable HTML file."""

import base64
import json
import math
import re
from bisect import bisect_left, bisect_right
from importlib.resources import files
from .branding import template as branded_template

from .mapping import ReviewError
from .movie import encoded


def source_manifest(page):
    match = re.search(
        r'<script id="manifest" type="application/json">(.*?)</script>', page, re.S
    )
    if not match:
        raise ReviewError("Choose a player bundle containing index.html and chunks/.")
    data = json.loads(match[1])
    if data.get("schema") != 1:
        raise ReviewError("Unsupported player bundle version.")
    return data


def render_player(page, m):
    original = re.search(r'(<g id="ligand"[^>]*>)(.*?)</g><g id="markers"', page, re.S)
    if not original:
        raise ReviewError("The player is missing its ligand diagram.")
    template = branded_template("player.html", m)
    return template.replace("<!--LIGAND-->", original[2]).replace(
        "__MANIFEST__", encoded(m)
    )


def data_url(mime, raw):
    return "data:" + mime + ";base64," + base64.b64encode(raw).decode("ascii")


def write_offline(
    bundle,
    stream,
    first=None,
    last=None,
    start_ps=None,
    end_ps=None,
    style=None,
    families=None,
):
    page = (bundle / "index.html").read_text(encoding="utf8")
    m = source_manifest(page)
    if style is not None or families is not None:
        if style not in (None, "ball-stick", "trace", "cartoon", "spacefill"):
            raise ReviewError("Unknown receptor style.")
        allowed = ["hydrogen-bond", "hydrophobic", "salt-bridge", "pi-stacking"]
        if families is not None and not set(families).issubset(allowed):
            raise ReviewError("Unknown interaction family.")
        m["view"] = dict(
            style=style or "ball-stick",
            families=allowed if families is None else families,
        )
    stamps = m["frames"]
    if start_ps is not None or end_ps is not None:
        if first is not None or last is not None:
            raise ReviewError("Choose either source-frame endpoints or times in ps.")
        times = [t for _, t in stamps]
        if any(t is None for t in times) or any(
            b <= a for a, b in zip(times, times[1:])
        ):
            raise ReviewError(
                "Recorded times are unavailable or unordered. Select source frames."
            )
        if any(not math.isfinite(t) for t in (start_ps, end_ps) if t is not None):
            raise ReviewError("Choose finite times in ps.")
        if start_ps is not None and end_ps is not None and start_ps > end_ps:
            raise ReviewError("Choose times in ascending order.")
        # DCD unit conversion can move a nominal endpoint by a few parts per billion.
        begin = (
            0
            if start_ps is None
            else bisect_left(times, start_ps - max(1e-8, abs(start_ps) * 1e-8))
        )
        end = (
            len(times)
            if end_ps is None
            else bisect_right(times, end_ps + max(1e-8, abs(end_ps) * 1e-8))
        )
    else:
        ids = [f for f, _ in stamps]
        try:
            begin = 0 if first is None else ids.index(first)
            end = len(ids) if last is None else ids.index(last) + 1
        except ValueError as exc:
            raise ReviewError("Choose endpoints from the saved source frames.") from exc
    if begin >= end:
        raise ReviewError("The requested interval contains no saved frames.")

    remap = {}
    kept = []
    for i, c in enumerate(m["contacts"]):
        runs = [
            [max(a, begin) - begin, min(b, end - 1) - begin]
            for a, b in c["runs"]
            if a < end and b >= begin
        ]
        if runs:
            remap[i] = len(kept)
            kept.append(dict(c, runs=runs))
    m.update(contacts=kept, frames=stamps[begin:end])
    assets = files("ligpeek").joinpath("assets")
    template = render_player(page, m)
    css = assets.joinpath("player.css").read_text(encoding="utf8")
    css = re.sub(
        r'url\("([\w-]+\.woff2)"\)',
        lambda found: 'url("'
        + data_url("font/woff2", assets.joinpath(found[1]).read_bytes())
        + '")',
        css,
    )
    template = template.replace(
        '<link rel="stylesheet" href="assets/player.css">', "<style>" + css + "</style>"
    )
    for name in ("pocket.js", "player.js"):
        template = template.replace(
            'src="assets/' + name + '"',
            'src="'
            + data_url("text/javascript", assets.joinpath(name).read_bytes())
            + '"',
        )
    licenses = {
        name: data_url("text/plain", assets.joinpath(name).read_bytes())
        for name in ("third-party-notices.txt", "plex-license.txt")
    }
    head, tail = template.split("<!--OFFLINE-DATA-->")
    stream.write(head.encode())
    stream.write(
        (
            '<script id="offlineLicenses" type="application/json">'
            + encoded(licenses)
            + "</script>"
        ).encode()
    )
    size = m["chunkSize"]
    frame_bytes = len(m["sites"]) * 12
    coords = bytearray()
    rows = []
    secondary = []
    out_id = 0
    for chunk_id in range(begin // size, (end - 1) // size + 1):
        raw = (bundle / "chunks" / f"{chunk_id}.js").read_text(encoding="utf8")
        prefix = f"window.LigPeekChunk({chunk_id},"
        if not raw.startswith(prefix) or not raw.rstrip().endswith(");"):
            raise ReviewError("Unrecognized trajectory chunk.")
        data = json.loads(raw.rstrip()[len(prefix) : -2])
        xyz = base64.b64decode(data["xyz"], validate=True)
        count = min(size, len(stamps) - chunk_id * size)
        if len(data["rows"]) != count or len(xyz) != count * frame_bytes:
            raise ReviewError(f"Incomplete trajectory chunk {chunk_id}.")
        for j in range(
            max(0, begin - chunk_id * size), min(count, end - chunk_id * size)
        ):
            if m.get("backbonePaths"):
                secondary.append(data["secondary"][j])
            coords.extend(xyz[j * frame_bytes : (j + 1) * frame_bytes])
            rows.append([[remap[r[0]], *r[1:]] for r in data["rows"][j]])
            if len(rows) == size or chunk_id * size + j + 1 == end:
                payload = encoded(
                    dict(
                        xyz=base64.b64encode(coords).decode("ascii"),
                        rows=rows,
                        secondary=secondary,
                    )
                )
                stream.write(
                    f'<script type="application/json" id="chunk-{out_id}">{payload}</script>\n'.encode()
                )
                coords.clear()
                rows.clear()
                secondary.clear()
                out_id += 1
    stream.write(tail.encode())
