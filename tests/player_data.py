"""Read the portable player payload for independent tests."""

import base64
import json
import re

import numpy as np


def read_manifest(folder):
    page = (folder / "index.html").read_text()
    return json.loads(
        re.search(
            r'<script id="manifest" type="application/json">(.*?)</script>', page, re.S
        )[1]
    )


def read_chunk(folder, manifest, n):
    source = (folder / "chunks" / f"{n}.js").read_text()
    block = json.loads(source.split(",", 1)[1].rsplit(");", 1)[0])
    xyz = np.frombuffer(base64.b64decode(block["xyz"]), dtype="<f4").reshape(
        len(block["rows"]), len(manifest["sites"]), 3
    )
    return xyz, block["rows"]
