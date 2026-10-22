#!/usr/bin/env python3
"""Copy a PDB, dropping ATOM/HETATM records below 0.10 without redistribution."""
import argparse
from pathlib import Path

def cull(source, destination, threshold=0.10):
    source, destination = Path(source), Path(destination)
    if source.resolve() == destination.resolve():
        raise ValueError("Output must differ from the original PDB")
    lines = source.read_text().splitlines(keepends=True)
    removed = {line[6:11] for line in lines if line.startswith(("ATOM  ", "HETATM")) and float(line[54:60]) < threshold}
    kept = [line for line in lines if not (line.startswith(("ATOM  ", "HETATM", "ANISOU", "SIGATM", "SIGUIJ")) and line[6:11] in removed)]
    with destination.open("x") as handle:
        handle.writelines(kept)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source")
    p.add_argument("destination")
    args = p.parse_args()
    cull(args.source, args.destination)
