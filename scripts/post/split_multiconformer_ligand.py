#!/usr/bin/env python3
"""Split a selected PDB ligand into conformers, preserving atom records and occupancies."""
import argparse
from pathlib import Path


def split_ligand(source, selection, output_name, directory='.'):
    """Clear altloc labels only; include shared atoms in every conformer.

    Coordinates, occupancies (including shared-atom occupancies), B factors and
    matching ANISOU records are retained. No alignment or normalization occurs.
    """
    source, directory = Path(source), Path(directory)
    if not output_name or Path(output_name).name != output_name or output_name in {'.', '..'}:
        raise ValueError('output_name must be a filename prefix, not a path')
    chain, residue = selection.split(',', 1)
    number, _, icode = residue.partition(':')
    number = int(number)
    if len(chain) > 1 or len(icode) > 1:
        raise ValueError('Use PDB selection CHAIN,RESIDUE[:ICODE]')
    lines = source.read_text().splitlines(keepends=True)
    if sum(line.startswith('MODEL ') for line in lines) > 1:
        raise ValueError('Provide a single-model PDB')
    atoms = [line for line in lines if line.startswith(('ATOM  ', 'HETATM'))
             and line[21:22].strip() == chain and int(line[22:26]) == number
             and line[26:27].strip() == icode]
    if not atoms:
        raise ValueError(f'Empty ligand selection: {selection}')
    if len({line[17:20] for line in atoms}) != 1:
        raise ValueError('Selection contains different residue names')
    labels = sorted({line[16:17].strip() for line in atoms} - {''}) or ['']
    headers = [line for line in lines if line.startswith(('CRYST1', 'SCALE1', 'SCALE2', 'SCALE3'))]
    plans = []
    for alt in labels:
        chosen = [line for line in atoms if line[16:17].strip() in {'', alt}]
        if len({line[12:16] for line in chosen}) != len(chosen):
            raise ValueError(f'Duplicate atom names in conformer {alt or "blank"}')
        atom_keys = {line[6:27] for line in chosen}
        records = [line for line in lines
                   if line.startswith(('ATOM  ', 'HETATM', 'ANISOU')) and line[6:27] in atom_keys]
        content = ''.join(headers + [line[:16] + ' ' + line[17:] for line in records])
        if not content.endswith('\n'):
            content += '\n'
        destination = directory / f'{output_name}_ligand_{alt or "A"}.pdb'
        plans.append((destination, content + 'END\n'))
    # Preflight all outputs so a collision cannot leave a partially split ligand.
    for destination, _ in plans:
        if destination.exists():
            raise FileExistsError(destination)
    directory.mkdir(parents=True, exist_ok=True)
    created = []
    try:
        for destination, content in plans:
            with destination.open('x') as handle:
                created.append(destination)
                handle.write(content)
    except Exception:
        for destination in created:
            destination.unlink()
        raise
    return [destination for destination, _ in plans]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('structure', help='Single-model PDB file')
    parser.add_argument('--residue', required=True, help='CHAIN,RESIDUE[:ICODE]')
    parser.add_argument('--output_name', required=True, help='Output filename prefix')
    parser.add_argument('-d', '--directory', default='.', help='Output directory')
    args = parser.parse_args()
    for path in split_ligand(args.structure, args.residue, args.output_name, args.directory):
        print(path)


if __name__ == '__main__':
    main()
