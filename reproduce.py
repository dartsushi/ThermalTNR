#!/usr/bin/env python3
"""Compatibility launcher for older commands. The paper workflow is implemented in reproduce.jl."""
import os
from pathlib import Path
import sys


def main(args):
    julia = os.environ.get("JULIA", "julia")
    if args[:1] == ["--julia"] and len(args) >= 2:
        julia, args = args[1], args[2:]
    elif args and args[0].startswith("--julia="):
        julia, args = args[0].split("=", 1)[1], args[1:]
    aliases = {"--python-only": "--data-only", "--julia-only": "--numerics-only"}
    script = str(Path(__file__).resolve().with_name("reproduce.jl"))
    os.execvp(julia, [julia, script, *(aliases.get(arg, arg) for arg in args)])


if __name__ == "__main__":
    main(sys.argv[1:])
