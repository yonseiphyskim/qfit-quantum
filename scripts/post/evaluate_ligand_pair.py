#!/usr/bin/env python3
"""Evaluate two final ligands against one map; never average unrelated residues."""
import argparse
import hashlib
import json
import tempfile
from pathlib import Path

import numpy as np
from qfit import Structure, XMap
from qfit.validator import Validator
from qfit.xtal.scaler import MapScaler


def select_ligand(structure, selection):
    chain, residue = selection.split(',', 1)
    number, _, icode = residue.partition(':')
    ligand = structure.extract('chain', chain).extract('resi', int(number))
    if icode:
        ligand = ligand.extract('icode', icode)
    if not len(ligand.coor):
        raise ValueError(f'Empty ligand selection: {selection}')
    if len(set(ligand.resn)) != 1:
        raise ValueError(f'Ambiguous residue selection: {selection}')
    return ligand


def read_structure(path, ignore_anisou=False):
    if not ignore_anisou:
        return Structure.fromfile(str(path))
    # Legacy occupancy pruning left orphan ANISOU records. Evaluate an explicit
    # isotropic derivative, without altering a single ATOM/HETATM record.
    text = ''.join(line for line in Path(path).read_text().splitlines(keepends=True)
                   if not line.startswith(('ANISOU', 'SIGUIJ')))
    with tempfile.TemporaryDirectory(prefix='qfit-isotropic-') as directory:
        derived = Path(directory) / 'model.pdb'
        derived.write_text(text)
        return Structure.fromfile(str(derived))


def evaluate(mapfile, classical, quantum, selection, label='2FOFCWT,PH2FOFCWT', edia=False, resolution=None, ignore_anisou=False):
    structures = [read_structure(p, ignore_anisou) for p in (classical, quantum)]
    ligands = [select_ligand(s, selection) for s in structures]
    if set(ligands[0].resn) != set(ligands[1].resn):
        raise ValueError('Ligand identities differ')
    footprint = ligands[0].combine(ligands[1])
    xmap = XMap.fromfile(str(mapfile), label=label).canonical_unit_cell()
    MapScaler(xmap).scale(footprint, radius=1.5)
    local_map = xmap.extract(footprint.coor, padding=8)
    validator = Validator(local_map, local_map.resolution, '.')
    result = {'selection': selection, 'labels': label, 'ignore_anisou': ignore_anisou,
              'method': 'one common map, jointly scaled and extracted; both union and individual ligand masks recorded',
              'inputs': {key: {'path': str(Path(p).resolve()), 'sha256': hashlib.sha256(Path(p).read_bytes()).hexdigest()} for key,p in [('map',mapfile),('classical',classical),('quantum',quantum)]}}
    for name, structure, ligand in zip(['classical','quantum'], structures, ligands):
        result[name] = {'atom_count': len(ligand.coor), 'altlocs': sorted(set(str(x) for x in ligand.altloc)),
                        'RSCC_common_mask': float(validator.rscc(ligand, mask_structure=footprint)),
                        'RSCC_individual_mask': float(validator.rscc(ligand))}
        if edia:
            if resolution is None:
                raise ValueError('Explicit --resolution is required for EDIA')
            from qfit.command_line.edia import ediaOptions, ediaResidue
            options=ediaOptions(); options.resolution=resolution
            # Use an unwrapped local map around the ligand so coordinates outside
            # the canonical unit cell never index the full grid incorrectly.
            # Keep global-map normalization, independent of crop size.
            edia_map=xmap.extract(footprint.coor,padding=12)
            engine=ediaResidue(ligand,structure,edia_map,options)
            engine.mean=float(xmap.array.mean()); engine.sigma=float(xmap.array.std())
            result['ediam_map_strategy']='local periodic extraction, 12 A padding, full-map mean/std'
            engine()
            result[name]['EDIA'] = engine.residue_results
    result['delta_RSCC_common_mask'] = result['quantum']['RSCC_common_mask']-result['classical']['RSCC_common_mask']
    result['delta_RSCC_individual_mask'] = result['quantum']['RSCC_individual_mask']-result['classical']['RSCC_individual_mask']
    # Reject undefined scores rather than silently losing failed cases.
    json.dumps(result, allow_nan=False)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ['map','classical','quantum','selection','output']:
        parser.add_argument('--'+arg,required=True)
    parser.add_argument('--label',default='2FOFCWT,PH2FOFCWT')
    parser.add_argument('--edia',action='store_true')
    parser.add_argument('--ignore-anisou',action='store_true',help='Explicit isotropic derivative for legacy PDBs; preserve original files and atom records')
    parser.add_argument('--resolution',type=float)
    args=parser.parse_args()
    if Path(args.output).exists():
        parser.error('Output already exists; choose a new path')
    result=evaluate(args.map,args.classical,args.quantum,args.selection,args.label,args.edia,args.resolution,args.ignore_anisou)
    with open(args.output,'x') as handle:
        json.dump(result,handle,indent=2,allow_nan=False)

if __name__=='__main__':main()
