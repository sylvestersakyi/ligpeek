import base64
import contextlib
import io
import json
import re
import tempfile
import unittest
from pathlib import Path

from ligpeek.cli import main
from ligpeek.local_app import create_app
from ligpeek.offline import source_manifest
from test_contacts import make_files


class PortablePlayerTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.args = make_files(self.root)
        self.bundle = self.root / "cli"
        self.assertEqual(
            main(["movie", *self.args[1:], "--output", str(self.bundle)]), 0
        )

    def test_time_export_keeps_coordinates_and_clips_runs(self):
        report = self.root / "report.html"
        args = [
            "export",
            "--bundle",
            str(self.bundle),
            "--start-ps",
            "3",
            "--end-ps",
            "7.99999998",  # Nominal 8 ps with DCD conversion roundoff.
            "--output",
            str(report),
        ]
        self.assertEqual(main(args), 0)
        page = report.read_text()
        m = source_manifest(page)
        for rendered in (page, (self.bundle / "index.html").read_text()):
            self.assertIn(f"(Version {m['playerVersion']}) [Computer software]", rendered)
            self.assertIn("10.25080/majora-629e541a-00e", rendered)
            self.assertNotIn("TYK2 simulation references", rendered)
            self.assertNotIn("10.1038/s42004-023-01019-9", rendered)
        self.assertEqual(m["frames"], [[1, 4], [2, 6], [3, 8]])
        src = json.loads(
            (self.bundle / "chunks/0.js")
            .read_text()
            .split(",", 1)[1]
            .rsplit(");", 1)[0]
        )
        subset = json.loads(re.search(r'id="chunk-0">(.*?)</script>', page, re.S)[1])
        stride = 12 * len(m["sites"])
        self.assertEqual(
            base64.b64decode(subset["xyz"]),
            base64.b64decode(src["xyz"])[stride : 4 * stride],
        )
        self.assertEqual([len(f) for f in subset["rows"]], [2, 1, 0])
        for i, contact in enumerate(m["contacts"]):
            active = [
                j
                for j, rows in enumerate(subset["rows"])
                if any(r[0] == i for r in rows)
            ]
            self.assertEqual(
                active, [k for a, b in contact["runs"] for k in range(a, b + 1)]
            )
        original = report.read_bytes()
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(main(args), 2)
        self.assertEqual(original, report.read_bytes())

    def test_picker_matches_cli_and_reports_input_errors(self):
        workspace = self.root / "reports"
        client = create_app(workspace, [self.bundle]).test_client()
        body = client.get("/new").get_data(as_text=True)
        token = json.loads(re.search(r'"X-Viewer-Token":("[^"]+")', body)[1])

        def post(overrides=None):
            data = {
                k.replace("--", "").replace("-", "_"): v
                for k, v in zip(self.args[1::2], self.args[2::2])
            }
            for k in ("structure", "topology", "trajectory", "ligand_sdf"):
                path = Path(data[k])
                data[k] = (io.BytesIO(path.read_bytes()), path.name)
            data.update(overrides or {})
            return client.post("/analyze", data=data, headers={"X-Viewer-Token": token})

        self.assertEqual(client.post("/analyze").status_code, 403)
        for override in [
            {"select": "resname LIG and index 0"},
            {"ligand_sdf": (io.BytesIO(b"invalid"), "bad.sdf")},
        ]:
            result = post(override)
            self.assertEqual(result.status_code, 400)
            self.assertTrue(result.json["error"])
        import MDAnalysis as mda

        pose = mda.Universe(str(self.root / "pose.pdb"))
        with mda.Writer(str(self.root / "wrong.dcd"), n_atoms=1) as writer:
            writer.write(pose.atoms[:1])
        bad = post(
            {
                "trajectory": (
                    io.BytesIO((self.root / "wrong.dcd").read_bytes()),
                    "wrong.dcd",
                )
            }
        )
        self.assertEqual(bad.status_code, 400)
        self.assertIn("atom", bad.json["error"].lower())
        self.assertFalse(list(workspace.iterdir()))
        result = post()
        self.assertEqual(result.status_code, 200, result.json)
        bundle = workspace / result.json["url"].split("/")[2]
        self.assertEqual(
            source_manifest((bundle / "index.html").read_text()),
            source_manifest((self.bundle / "index.html").read_text()),
        )
        self.assertEqual(
            (bundle / "chunks/0.js").read_bytes(),
            (self.bundle / "chunks/0.js").read_bytes(),
        )
        res = client.get(result.json["url"] + "export.html?first=1&last=2")
        self.assertEqual(
            source_manifest(res.get_data(as_text=True))["frames"], [[1, 4], [2, 6]]
        )
        res.close()
        # A coordinate-only PDB has no recorded times; the player preserves that fact.
        untimed = post(
            {
                "trajectory": (
                    io.BytesIO((self.root / "pose.pdb").read_bytes()),
                    "frames.pdb",
                )
            }
        )
        self.assertEqual(untimed.status_code, 200, untimed.json)
        url = untimed.json["url"]
        self.assertIsNone(
            source_manifest(client.get(url).get_data(as_text=True))["frames"][0][1]
        )
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(
                main(
                    [
                        "export",
                        "--bundle",
                        str(workspace / url.split("/")[2]),
                        "--start-ps",
                        "2",
                        "--output",
                        str(self.root / "invalid.html"),
                    ]
                ),
                2,
            )
        self.assertFalse((self.root / "invalid.html").exists())
