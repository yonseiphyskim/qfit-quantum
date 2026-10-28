#!/usr/bin/env python3
"""Archived qFit residue culling (including ligands), with PDB rounding repair."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from qfit import Structure
from qfit.command_line.redistribute_cull_low_occupancies import redistribute_occupancies_by_residue
from qfit.occupancy_rounding import repair_values
from evaluate_ligand_pair import select_ligand


def process(source, output, selection, cutoff=0.09):
    source, output = Path(source), Path(output)
    if output.exists() or output.with_suffix('.json').exists():
        raise FileExistsError('Use a new output path')
    if not 0 < cutoff < 1:
        raise ValueError('Cutoff must be between zero and one')
    fingerprint = hashlib.sha256(source.read_bytes()).hexdigest()
    model = Structure.fromfile(str(source))
    target = select_ligand(model, selection)
    def occupancies(ligand):
        labels = sorted(set(ligand.altloc) - {''}) or ['']
        result = {}
        for label in labels:
            q = ligand.q[ligand.altloc == label]
            if not np.allclose(q, q[0], atol=1e-6, rtol=0):
                raise ValueError('Target conformer occupancy is nonuniform')
            result[label] = float(q[0])
        return result
    original_target = occupancies(target)
    water = model.extract('resn', 'HOH', '==')
    model = model.extract('resn', 'HOH', '!=')
    links = model.link_data
    # The archived algorithm decides the removal mask before redistribution.
    remove = model.q < cutoff
    for chain in model:
        for residue in chain:
            if not np.any(residue.q < cutoff):
                continue
            groups = {g.id[1]: g for g in residue.atom_groups if g.id[1] != ''}
            if any(not np.allclose(g.q, g.q[-1], atol=1e-6, rtol=0) for g in groups.values()):
                raise ValueError('Residue redistribution requires uniform conformer occupancy')
            redistribute_occupancies_by_residue(residue, cutoff)
    model = model.copy().get_selected_structure(~remove).reorder().combine(water)
    model.link_data = links
    target = select_ligand(model, selection)
    fixed, corrections = repair_values(original_target, occupancies(target), cutoff)
    for altloc, value in fixed.items():
        target.extract('altloc', altloc).q = float(value)
    model.tofile(str(output))
    if hashlib.sha256(source.read_bytes()).hexdigest() != fingerprint:
        raise RuntimeError('Source changed during postprocessing')
    receipt = dict(source=str(source.resolve()), source_sha256=fingerprint,
                   output=str(output.resolve()), output_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
                   cutoff=cutoff, atoms_removed=int(remove.sum()), rounding_corrections=corrections)
    output.with_suffix('.json').write_text(json.dumps(receipt, indent=2))
    return receipt


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source'); p.add_argument('output')
    p.add_argument('--selection', help='Target chain,residue (e.g. J,401)')
    p.add_argument('--ligand', help='Ligand-only PDB from which to read the target residue')
    p.add_argument('--cutoff', type=float, default=0.09)
    args = p.parse_args()
    selection = args.selection
    if not selection and args.ligand:
        ligand = Structure.fromfile(args.ligand)
        residues = set(zip(ligand.chain, ligand.resi, ligand.icode))
        if len(residues) != 1:
            p.error('Ligand PDB must contain exactly one residue')
        chain, residue, icode = next(iter(residues))
        selection = f'{chain},{residue}' + (f':{icode}' if icode else '')
    if not selection:
        p.error('Provide --selection or --ligand')
    process(args.source, args.output, selection, args.cutoff)


if __name__ == '__main__':
    main()
