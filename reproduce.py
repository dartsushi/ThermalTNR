#!/usr/bin/env python3
"""Check the paper inputs, regenerate its figures, or run fresh eight-thread calculations."""
import argparse
from contextlib import contextmanager
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def run(command):
    print("+ " + " ".join(map(str, command)), flush=True)
    subprocess.run(list(map(str, command)), cwd=ROOT, check=True)


def julia_command(executable, script):
    if not (shutil.which(executable) or Path(executable).is_file()):
        raise RuntimeError("Julia is unavailable; use --julia /path/to/julia")
    return [executable, f"--project={ROOT}", "--threads=8", str(ROOT / script)]


@contextmanager
def environment(updates):
    previous = {key: os.environ.get(key) for key in updates}
    os.environ.update({key: str(value) for key, value in updates.items()})
    try:
        yield
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def validator():
    sys.path.insert(0, str(ROOT / "benchmarks"))
    import validate_paper
    return validate_paper


def figures(args):
    import nbformat
    from nbclient import NotebookClient
    output = args.output_dir.resolve()
    data = args.data_dir.resolve()
    validator().validate_all(data)
    sources = [ROOT / "benchmarks/prl_figures.ipynb"]
    with tempfile.TemporaryDirectory(prefix="thermaltnr-figures-") as temporary:
        settings = dict(THERMALTNR_OUTPUT_DIR=output, THERMALTNR_DATA_DIR=data,
                        MPLCONFIGDIR=Path(temporary) / "mpl",
                        IPYTHONDIR=Path(temporary) / "ipython",
                        JUPYTER_RUNTIME_DIR=Path(temporary) / "jupyter")
        if args.spectrum_sweeps is not None:
            settings["THERMALTNR_SPECTRUM_SWEEPS"] = args.spectrum_sweeps
        with environment(settings):
            for source in sources:
                print(f"Executing {source.relative_to(ROOT)}", flush=True)
                notebook = nbformat.read(source, as_version=4)
                NotebookClient(notebook, timeout=300, kernel_name="python3",
                               resources={"metadata": {"path": str(source.parent)}}).execute()
                nbformat.validate(notebook)
                destination = output / "notebooks" / source.name
                destination.parent.mkdir(parents=True, exist_ok=True)
                def relocate_link(match):
                    target, separator, fragment = match.group(2).partition("#")
                    if not target or ":" in target or Path(target).is_absolute():
                        return match.group(0)
                    original = (source.parent / target).resolve()
                    if not original.exists():
                        return match.group(0)
                    relative = os.path.relpath(original, destination.parent)
                    return match.group(1) + relative + (separator + fragment if separator else "") + ")"
                for cell in notebook.cells:
                    if cell.cell_type == "markdown":
                        cell.source = re.sub(r"(!?\[[^\]]*\]\()([^\s)]+)\)", relocate_link, cell.source)
                notebook.metadata["paper_source"] = str(source.relative_to(ROOT))
                nbformat.write(notebook, destination)
                print(f"Executed copy: {destination}", flush=True)
    print(f"Figures: {output / 'pdf'}\nPreviews: {output / 'png'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--julia", default=os.environ.get("JULIA", "julia"))
    commands = parser.add_subparsers(dest="command", required=True)
    setup = commands.add_parser("setup", help="Install the pinned TNRKit source and Julia dependencies")
    setup.add_argument("--tnrkit-path", type=Path)
    setup.add_argument("--offline", action="store_true")
    check = commands.add_parser("check", help="Run the Python data checks and Julia numerical tests")
    group = check.add_mutually_exclusive_group()
    group.add_argument("--python-only", action="store_true")
    group.add_argument("--julia-only", action="store_true")
    plot = commands.add_parser("figures", help="Regenerate the paper figures from measured data")
    plot.add_argument("--only", choices=("all", "globaltnr"), default="all")
    plot.add_argument("--data-dir", type=Path, default=ROOT / "benchmarks")
    plot.add_argument("--output-dir", type=Path, default=ROOT / "output")
    plot.add_argument("--spectrum-sweeps", type=int, choices=(160, 480))
    calculate = commands.add_parser("calculate", help="Run fresh simulations; completed points are resumed")
    calculate.add_argument("--tasks", nargs="+", choices=("table", "sweep", "alpha", "spectrum", "reference", "ctm480"),
                           default=["table", "sweep", "alpha", "spectrum"])
    calculate.add_argument("--output-dir", type=Path, default=ROOT / "results/reproduced")
    calculate.add_argument("--dry-run", action="store_true")
    validate = commands.add_parser("validate", help="Check all measured data and CFT normalizations")
    validate.add_argument("--data-dir", type=Path, default=ROOT / "benchmarks")
    compare = commands.add_parser("compare", help="Compare fresh free energies with the stored paper results")
    compare.add_argument("--data-dir", type=Path, default=ROOT / "results/reproduced")
    args = parser.parse_args()
    sys.dont_write_bytecode = True
    os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
    if args.command == "setup":
        command = julia_command(args.julia, "scripts/setup.jl")
        if args.tnrkit_path:
            command += ["--tnrkit-path", str(args.tnrkit_path.resolve())]
        if args.offline:
            command.append("--offline")
        run(command)
    elif args.command == "check":
        if not args.julia_only:
            with tempfile.TemporaryDirectory(prefix="thermaltnr-check-") as cache:
                with environment(dict(MPLCONFIGDIR=cache, MPLBACKEND="Agg")):
                    run([sys.executable, "-m", "unittest", "discover", "-s", "test", "-p", "test_*.py", "-v"])
        if not args.python_only:
            run(julia_command(args.julia, "test/runtests.jl"))
    elif args.command == "figures":
        figures(args)
    elif args.command == "calculate":
        command = julia_command(args.julia, "benchmarks/reproduce.jl")
        command += ["--output-dir", str(args.output_dir.resolve()), "--tasks", *args.tasks]
        if args.dry_run:
            print(" ".join(command))
            print("Stages run sequentially with 8 Julia threads and 1 BLAS thread.")
        else:
            run(command)
    elif args.command in ("validate", "compare"):
        with tempfile.TemporaryDirectory(prefix="thermaltnr-validate-") as cache:
            with environment(dict(MPLCONFIGDIR=cache, MPLBACKEND="Agg")):
                result = (validator().validate_all(args.data_dir) if args.command == "validate"
                          else validator().compare_reference(args.data_dir / "free_energy_comparison.tsv"))
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
