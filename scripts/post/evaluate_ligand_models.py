#!/usr/bin/env python3
"""Evaluate classical, hybrid and SA models using one union RSCC mask."""
import argparse
import json
from pathlib import Path
from evaluate_ligand_pair import evaluate_models


def named_paths(items):
    result = {}
    for item in items:
        name, path = item.split('=', 1)
        if name not in {'classical', 'quantum', 'sa'} or name in result:
            raise ValueError('Use distinct classical=, quantum=, sa= model names')
        result[name] = path
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('map', 'selection', 'output'):
        p.add_argument('--'+name, required=True)
    p.add_argument('--model', action='append', required=True, metavar='NAME=PDB')
    p.add_argument('--strain', action='append', default=[], metavar='NAME=JSON')
    p.add_argument('--resolution', type=float)
    p.add_argument('--label', default='2FOFCWT,PH2FOFCWT')
    p.add_argument('--edia', action='store_true'); p.add_argument('--em', action='store_true')
    p.add_argument('--ignore-anisou', action='store_true')
    args = p.parse_args()
    if Path(args.output).exists():
        p.error('Use a new output path')
    models = named_paths(args.model)
    strain = named_paths(args.strain)
    result = evaluate_models(args.map, models, args.selection, args.label, args.edia,
                             args.resolution, args.ignore_anisou, args.em, strain)
    with open(args.output, 'x') as handle:
        json.dump(result, handle, indent=2, allow_nan=False)


if __name__ == '__main__':
    main()
