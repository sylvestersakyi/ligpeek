"""A loopback file picker sharing the headless player's analysis pipeline."""

from argparse import Namespace
from importlib.resources import files
from .branding import template as branded_template
from pathlib import Path
from secrets import compare_digest, token_urlsafe
from tempfile import TemporaryDirectory, TemporaryFile
from threading import Lock
from uuid import uuid4
import webbrowser

from flask import (
    Flask,
    abort,
    jsonify,
    redirect,
    render_template_string,
    request,
    send_file,
    send_from_directory,
    url_for,
)
from MDAnalysis.exceptions import SelectionError
from werkzeug.serving import make_server
from werkzeug.utils import secure_filename

from .cli import create_report
from .mapping import ReviewError
from .offline import render_player, source_manifest, write_offline


def create_app(workspace, bundles=()):
    app = Flask(__name__, static_folder=None)
    app.config["TRUSTED_HOSTS"] = ["127.0.0.1", "localhost"]
    workspace = Path(workspace).resolve()
    workspace.mkdir(parents=True, exist_ok=True)
    library = {str(n): Path(p).resolve() for n, p in enumerate(bundles)}
    for root in library.values():
        if not (root / "index.html").is_file() or not (root / "chunks").is_dir():
            raise ReviewError(f"Choose an exported player directory: {root}")
    token = token_urlsafe(32)
    analysis_slot = Lock()
    package = files("ligpeek")

    def folder(key):
        if key in library:
            return library[key]
        if len(key) == 32 and all(c in "0123456789abcdef" for c in key):
            path = workspace / key
            if (path / "index.html").is_file():
                return path
        abort(404)

    @app.get("/")
    def home():
        return redirect(url_for("player", key="0") if library else url_for("picker"))

    @app.get("/new")
    def picker():
        return render_template_string(
            branded_template("picker.html"), token=token
        )

    @app.get("/ui/<name>")
    def ui_asset(name):
        if name != "player.css" and not name.endswith(".woff2"):
            abort(404)
        return send_from_directory(str(package.joinpath("assets")), name)

    @app.post("/analyze")
    def analyze_files():
        if not compare_digest(request.headers.get("X-Viewer-Token", ""), token):
            abort(403)
        if not analysis_slot.acquire(blocking=False):
            return jsonify(
                error="Another analysis is running. Try again when it finishes."
            ), 409
        try:
            with TemporaryDirectory(prefix=".inputs-", dir=workspace) as tmp:
                paths = {}
                formats = {
                    "structure": {".pdb", ".gro", ".ent"},
                    "topology": {".psf", ".prmtop", ".parm7", ".tpr"},
                    "trajectory": {".xtc", ".dcd", ".trr", ".pdb"},
                    "ligand_sdf": {".sdf"},
                    "atom_map": {".csv"},
                }
                for role, suffixes in formats.items():
                    upload = request.files.get(role)
                    if not upload or not upload.filename:
                        if role in ("structure", "trajectory", "ligand_sdf"):
                            raise ReviewError(
                                "Choose a file for " + role.replace("_", " ") + "."
                            )
                        paths[role] = None
                        continue
                    name = secure_filename(upload.filename)
                    if Path(name).suffix.lower() not in suffixes:
                        raise ReviewError(
                            f"Choose a supported {role.replace('_', ' ')} file ({', '.join(sorted(suffixes))})."
                        )
                    path = Path(tmp) / role / name
                    path.parent.mkdir()
                    upload.save(path)
                    paths[role] = path
                key = uuid4().hex
                args = Namespace(
                    command="movie",
                    **paths,
                    output=workspace / key,
                    analysis=None,
                    select=request.form.get("select") or None,
                    title=request.form.get("title") or None,
                    **{
                        k: int(request.form[k]) if request.form.get(k) else None
                        for k in ("start", "stop", "stride")
                    },
                )
                create_report(args)
                return jsonify(url=url_for("player", key=key))
        except (ValueError, OSError, RuntimeError, SelectionError) as exc:
            return jsonify(error=str(exc)), 400
        finally:
            analysis_slot.release()

    @app.get("/b/<key>/")
    def player(key):
        root = folder(key)
        page = (root / "index.html").read_text(encoding="utf8")
        actions = '<nav class="local-actions"><a href="/new">Open trajectory</a><a id="exportInterval" download href="export.html">Export interval</a></nav>'
        return render_player(page, source_manifest(page)).replace(
            "<!--LOCAL-ACTIONS-->", actions
        )

    @app.get("/b/<key>/<kind>/<name>")
    def asset(key, kind, name):
        if kind not in ("assets", "chunks"):
            abort(404)
        root = folder(key)
        path = package.joinpath("assets") if kind == "assets" else root / kind
        return send_from_directory(str(path), name)

    @app.get("/b/<key>/export.html")
    def export(key):
        root = folder(key)
        stream = TemporaryFile()
        try:
            limits = {
                k: int(request.args[k]) for k in ("first", "last") if k in request.args
            }
            families = request.args.get("families")
            write_offline(
                root,
                stream,
                style=request.args.get("style"),
                families=None
                if families is None
                else list(filter(None, families.split(","))),
                **limits,
            )
            stream.seek(0)
            tag = f"-{limits['first']}-{limits['last']}" if len(limits) == 2 else ""
            return send_file(
                stream,
                mimetype="text/html",
                as_attachment=True,
                download_name=f"{root.name}{tag}.html",
            )
        except (OSError, ValueError) as exc:
            stream.close()
            return jsonify(error=str(exc)), 400
        except BaseException:
            stream.close()
            raise

    return app


def serve(args):
    app = create_app(args.workspace, args.bundle)
    server = make_server("127.0.0.1", args.port, app, threaded=True)
    url = f"http://127.0.0.1:{server.server_port}/"
    print(
        f"Local viewer: {url}\nAnalysis bundles: {args.workspace.resolve()}", flush=True
    )
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    finally:
        server.server_close()
