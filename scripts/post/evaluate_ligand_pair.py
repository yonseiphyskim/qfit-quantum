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


def occupancy_weighted_strain(ligand, energies):
    """Sum refined conformer occupancy times library strain; never take min."""
    labels = sorted(set(str(x) for x in ligand.altloc) - {''}) or ['']
    if set(energies) != set(labels):
        raise ValueError('Strain labels must exactly match final ligand conformers')
    records = []
    for altloc in labels:
        q = ligand.q[ligand.altloc == altloc]
        energy = float(energies[altloc])
        if not len(q) or not np.isfinite(q).all() or not np.allclose(q, q[0], atol=1e-6, rtol=0):
            raise ValueError('Conformer must have a single finite refined occupancy')
        if not 0 <= q[0] <= 1 or not np.isfinite(energy):
            raise ValueError('Invalid occupancy or strain energy')
        records.append({'altloc': altloc, 'occupancy': float(q[0]), 'strain': energy})
    return {'conformers': records,
            'occupancy_weighted_strain': sum(x['occupancy']*x['strain'] for x in records),
            'occupancy_sum': sum(x['occupancy'] for x in records),
            'aggregation': 'sum of refined occupancy times conformer strain; no renormalization'}


def evaluate_strains(sources, ligands, inputs, selection):
    """Bind each score to the original PDB and site before comparing models."""
    if set(sources) != set(ligands):
        raise ValueError('Provide strain inputs for every model')
    scores = {}
    signatures = set()
    for name, source in sources.items():
        path = Path(source)
        raw = path.read_bytes()
        payload = json.loads(raw)
        if payload.get('pdb_sha256') != inputs[name]['sha256']:
            raise ValueError(f'{name} strain file {path} has a missing or mismatched pdb_sha256')
        if payload.get('selection') != selection:
            raise ValueError(f'{name} strain file {path} must match selection {selection}')
        if payload.get('status', 'success') != 'success':
            raise ValueError(f'{name} strain file {path} reports unsuccessful scoring')
        metadata = {key: payload.get(key) for key in ('method', 'library_version', 'unit')}
        if not all(isinstance(v, str) and v.strip() for v in metadata.values()):
            raise ValueError(f'{name} strain input requires method, library_version and unit')
        signatures.add(tuple(metadata.values()))
        score = occupancy_weighted_strain(ligands[name], payload['energies'])
        score.update(metadata)
        score['provenance'] = {
            'path': str(path.resolve()), 'sha256': hashlib.sha256(raw).hexdigest(),
            'pdb_sha256': payload['pdb_sha256'], 'selection': selection, **metadata,
        }
        scores[name] = score
    if len(signatures) > 1:
        raise ValueError('Strain method, library and units must match across models')
    return scores


def evaluate_models(mapfile, models, selection, label='2FOFCWT,PH2FOFCWT', edia=False, resolution=None, ignore_anisou=False, em=False, strain_sources=None):
    if len(models) < 2:
        raise ValueError("Provide at least two named models")
    structures = [read_structure(p, ignore_anisou) for p in models.values()]
    ligands = [select_ligand(s, selection) for s in structures]
    if any(set(ligands[0].resn) != set(ligand.resn) for ligand in ligands[1:]):
        raise ValueError('Ligand identities differ')
    inputs = {name: {'path': str(Path(path).resolve()),
                     'sha256': hashlib.sha256(Path(path).read_bytes()).hexdigest()}
              for name, path in models.items()}
    strains = {}
    if strain_sources:
        strains = evaluate_strains(strain_sources, dict(zip(models, ligands)), inputs, selection)
    footprint = ligands[0]
    for ligand in ligands[1:]:
        footprint = footprint.combine(ligand)
    xmap = XMap.fromfile(str(mapfile), label=label, resolution=resolution).canonical_unit_cell()
    MapScaler(xmap, em=em).scale(footprint, radius=1.5)
    local_map = xmap.extract(footprint.coor, padding=8)
    validator = Validator(local_map, local_map.resolution, '.', em=em)
    inputs['map'] = {'path': str(Path(mapfile).resolve()),
                     'sha256': hashlib.sha256(Path(mapfile).read_bytes()).hexdigest()}
    result = {'map_modality': 'cryo-EM' if em else 'X-ray', 'selection': selection, 'labels': label, 'ignore_anisou': ignore_anisou,
              'method': 'one common map, jointly scaled and extracted; both union and individual ligand masks recorded',
              'inputs': inputs}
    for name, structure, ligand in zip(models, structures, ligands):
        result[name] = {'atom_count': len(ligand.coor), 'altlocs': sorted(set(str(x) for x in ligand.altloc)),
                        'RSCC_common_mask': float(validator.rscc(ligand, mask_structure=footprint)),
                        'RSCC_individual_mask': float(validator.rscc(ligand))}
        if strains:
            result[name]['strain'] = strains[name]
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
    # Reject undefined scores rather than silently losing failed cases.
    json.dumps(result, allow_nan=False)
    return result


def evaluate(mapfile, classical, quantum, selection, label='2FOFCWT,PH2FOFCWT', edia=False, resolution=None, ignore_anisou=False, em=False, strain_sources=None):
    result = evaluate_models(mapfile, dict(classical=classical, quantum=quantum),
                             selection, label, edia, resolution, ignore_anisou, em, strain_sources)
    result['delta_RSCC_common_mask'] = result['quantum']['RSCC_common_mask']-result['classical']['RSCC_common_mask']
    result['delta_RSCC_individual_mask'] = result['quantum']['RSCC_individual_mask']-result['classical']['RSCC_individual_mask']
    if strain_sources:
        result['delta_strain'] = (result['quantum']['strain']['occupancy_weighted_strain']
                                  - result['classical']['strain']['occupancy_weighted_strain'])
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ['map','classical','quantum','selection','output']:
        parser.add_argument('--'+arg,required=True)
    parser.add_argument('--label',default='2FOFCWT,PH2FOFCWT')
    parser.add_argument('--edia',action='store_true')
    parser.add_argument('--em', action='store_true', help='Use electron scattering for map scaling and RSCC')
    parser.add_argument('--ignore-anisou',action='store_true',help='Explicit isotropic derivative for legacy PDBs; preserve original files and atom records')
    parser.add_argument('--resolution',type=float)
    parser.add_argument('--classical-strain-json')
    parser.add_argument('--quantum-strain-json')
    args=parser.parse_args()
    if bool(args.classical_strain_json) != bool(args.quantum_strain_json):
        parser.error('Provide per-conformer strain inputs for both models')
    if Path(args.output).exists():
        parser.error('Output already exists; choose a new path')
    strain_sources = None
    if args.classical_strain_json:
        strain_sources = {'classical': args.classical_strain_json, 'quantum': args.quantum_strain_json}
    result = evaluate(args.map, args.classical, args.quantum, args.selection, args.label,
                      args.edia, args.resolution, args.ignore_anisou, args.em, strain_sources)
    with open(args.output,'x') as handle:
        json.dump(result,handle,indent=2,allow_nan=False)

if __name__=='__main__':main()
