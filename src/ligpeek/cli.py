import argparse
import sys
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from MDAnalysis.exceptions import SelectionError

from .mapping import ReviewError
from .reader import read_review
from .report import export_review


def create_report(args):
    destination = args.output.resolve()
    if destination.exists():
        raise ReviewError(
            f"Output already exists: {destination}. Choose a fresh report directory."
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".ligpeek-", dir=destination.parent) as temp:
        stage = Path(temp) / "result"
        stage.mkdir()
        if args.command == "review":
            mol, data = read_review(
                args.structure,
                args.topology,
                args.trajectory,
                args.ligand_sdf,
                args.select,
                args.atom_map,
                stage / "frames.csv",
            )
            export_review(stage, mol, data)
            message = f"{len(data['atoms'])} mapped atoms; {data['frames']['count']} trajectory frames\nMapping: {data['method']}"
        elif args.command == "movie":
            from .movie import movie

            count = movie(args, stage)
            message = f"{count} source frames in the 2D and 3D contact player"
        else:
            from .analysis import analyze

            data = analyze(args, stage)
            message = f"{data['frames_analyzed']} frames; {data['contact_observations']} atom- or ring-resolved observations"
        stage.rename(destination)
    print(message)
    print(destination / "index.html")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Review ligand atom identity and measure MD contacts."
    )
    sub = parser.add_subparsers(dest="command", required=True)
    review = sub.add_parser(
        "review", help="Review atom identity at the first saved frame."
    )
    analyze = sub.add_parser(
        "analyze", help="Measure frame-resolved receptor-ligand contacts."
    )
    player = sub.add_parser(
        "movie", help="Build the 2D and 3D contact player with an atom timeline."
    )
    player.add_argument(
        "--analysis", type=Path, help="Reuse a contact analysis for the same inputs."
    )
    player.add_argument("--title", help="Display title, for example TYK2 / jmc_28.")
    for command in (review, analyze, player):
        command.add_argument(
            "--structure",
            required=True,
            type=Path,
            help="Reference coordinates, e.g. PDB",
        )
        command.add_argument(
            "--topology",
            type=Path,
            help="Separate topology, e.g. PSF; defaults to --structure",
        )
        command.add_argument("--trajectory", required=True, type=Path)
        command.add_argument("--ligand-sdf", required=True, type=Path)
        command.add_argument(
            "--select", help="MDAnalysis selection for one complete ligand residue"
        )
        command.add_argument(
            "--atom-map", type=Path, help="Confirmed CSV mapping for ambiguous atoms"
        )
        command.add_argument(
            "--output", required=True, type=Path, help="Fresh output directory"
        )
    for command in (analyze, player):
        command.add_argument(
            "--start",
            type=int,
            default=0 if command is analyze else None,
            help="First source frame (zero-based, inclusive)",
        )
        command.add_argument(
            "--stop", type=int, help="Exclusive source frame limit (default: end)"
        )
        command.add_argument(
            "--stride",
            type=int,
            default=1 if command is analyze else None,
            help="Analyze every Nth source frame",
        )
    app = sub.add_parser(
        "open", help="Open the local file picker or an existing player."
    )
    app.add_argument(
        "--bundle",
        type=Path,
        action="append",
        default=[],
        help="Existing player to open.",
    )
    app.add_argument(
        "--workspace", type=Path, default=Path.home() / "ligpeek-reports"
    )
    app.add_argument("--port", type=int, default=0)
    app.add_argument("--no-browser", action="store_true")
    export = sub.add_parser("export", help="Save a self-contained offline HTML report.")
    export.add_argument("--bundle", type=Path, required=True)
    export.add_argument("--output", type=Path, required=True)
    for flag in ("first-frame", "last-frame"):
        export.add_argument("--" + flag, type=int, help="Inclusive saved source frame.")
    for flag in ("start-ps", "end-ps"):
        export.add_argument(
            "--" + flag, type=float, help="Inclusive recorded time in ps."
        )
    args = parser.parse_args(argv)
    try:
        if args.command == "open":
            from .local_app import serve

            serve(args)
        elif args.command == "export":
            from .offline import write_offline

            args.output.parent.mkdir(parents=True, exist_ok=True)
            with TemporaryDirectory(dir=args.output.parent) as tmp:
                staged = Path(tmp) / "report.html"
                with staged.open("wb") as stream:
                    write_offline(
                        args.bundle,
                        stream,
                        args.first_frame,
                        args.last_frame,
                        args.start_ps,
                        args.end_ps,
                    )
                os.link(staged, args.output)
            print(args.output.resolve())
        else:
            create_report(args)
    except (ValueError, OSError, SelectionError) as exc:
        print(
            f"{args.command.capitalize()} could not be completed: {exc}",
            file=sys.stderr,
        )
        return 2
    return 0
