#!/usr/bin/env python3
"""Compute exact-coordinate, final-occupancy weighted torsion strain in TEU."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import statistics

from rdkit import Chem
from chemistry import make_mol2
from upstream import ATTRIBUTION, MANIFEST, load_lookup


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def json_safe(value):
    """Keep upstream unbounded diagnostics explicit in standards-compliant JSON."""
    if isinstance(value, float) and not math.isfinite(value):
        return 'NaN' if math.isnan(value) else ('Infinity' if value > 0 else '-Infinity')
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    return value


def calculate(pdb, selection, ccd, upstream, output, allow_4m9_oxt=False):
    pdb, ccd, output = Path(pdb).resolve(), Path(ccd).resolve(), Path(output).resolve()
    if output.exists():
        raise FileExistsError('Use a new output directory; existing results are preserved')
    lookup = load_lookup(upstream)
    fingerprint = sha(pdb)
    chain, residue = selection.split(',', 1)
    number, _, icode = residue.partition(':')
    number = int(number)
    source = pdb.read_text().splitlines()
    if sum(line.startswith('MODEL ') for line in source) > 1:
        raise ValueError('Provide one structural model per PDB')
    lines = [l for l in source if l.startswith(('ATOM  ', 'HETATM'))
             and l[21].strip()==chain and int(l[22:26])==number and l[26].strip()==icode
             and l[76:78].strip().upper() not in ('H','D')]
    if not lines or len({l[17:20] for l in lines}) != 1:
        raise ValueError('Target ligand is missing or ambiguous')
    alts = sorted({l[16] for l in lines}-{' '}) or [' ']
    output.mkdir(parents=True, exist_ok=False)
    confs = []
    for alt in alts:
        selected = [l for l in lines if l[16] in (' ',alt)]
        atoms = {l[12:16].strip():l for l in selected}
        if len(atoms) != len(selected):
            raise ValueError('Duplicate atom names within conformer')
        specific = [l for l in selected if l[16]==alt] or selected
        occupancies = [float(l[54:60]) for l in specific]
        if max(occupancies)-min(occupancies)>0.011:
            raise ValueError('Nonuniform conformer occupancy')
        occ = statistics.mean(occupancies)
        if not 0 <= occ <= 1:
            raise ValueError('Invalid conformer occupancy')
        if occ <= 0:
            continue
        block, template, chemistry = make_mol2(atoms,selected[0][17:20].strip(),
                                              pdb.stem+'_'+(alt.strip() or 'A'),ccd,allow_4m9_oxt)
        mol = Chem.MolFromMol2Block(block,sanitize=False,removeHs=False)
        if mol is None:
            raise ValueError('RDKit MOL2 parse failed')
        mol.UpdatePropertyCache(strict=False)
        Chem.GetSymmSSSR(mol)
        xyz = mol.GetConformer()
        maxerr = 0
        for atom in mol.GetAtoms():
            name = atom.GetProp('_TriposAtomName')
            v = xyz.GetAtomPosition(atom.GetIdx())
            maxerr = max(maxerr, max(abs(v[j]-float(atoms[name][i:i+8]))
                                    for j,i in enumerate([30,38,46])))
        if maxerr>1e-6:
            raise ValueError('Coordinate preservation failed')
        mol2 = output/((alt.strip() or 'A')+'.mol2')
        mol2.write_text(block)
        result = lookup(mol)
        score, torsions = result.sum(0), result.get_TPs()
        confs.append(dict(altloc=alt.strip(),occupancy=occ,total_strain_TEU=float(score[0]),
                          valid=bool(math.isfinite(float(score[0])) and score[0]>=0 and len(torsions)>0),
                          ci=[float(v) for v in score[1:]],torsions=torsions,
                          mol2=str(mol2),mol2_sha256=sha(mol2),chemistry=chemistry,
                          max_coordinate_difference_A=maxerr))
    if not confs:
        raise ValueError('No positive occupancy conformers')
    valid = all(c['valid'] for c in confs)
    score = sum(c['occupancy']*c['total_strain_TEU'] for c in confs) if valid else None
    data = dict(status='success' if valid else 'flagged',unit='TEU',
                method='ChemInfTools strainfilter TL_lookup.sum(0)',
                library_version=MANIFEST['commit']+':TL_2.1_VERSION_6.xml',
                source_commit=MANIFEST['commit'],library_sha256=MANIFEST['files']['TL_2.1_VERSION_6.xml'],
                pdb_path=str(pdb),pdb_sha256=fingerprint,selection=selection,ccd_sha256=sha(ccd),
                conformers=confs,energies={c['altloc']:c['total_strain_TEU'] if c['valid'] else None for c in confs},
                occupancy_sum=sum(c['occupancy'] for c in confs),weighted_sum_TEU=score,
                aggregation='sum of final occupancy times conformer strain; no renormalization',
                allow_4m9_oxt=allow_4m9_oxt,
                scope='Internal ligand-residue torsions; cross-residue covalent-link torsions excluded')
    if sha(pdb)!=fingerprint:
        raise RuntimeError('Source PDB changed')
    data['nonfinite_diagnostics'] = 'Unbounded/nonfinite upstream diagnostics use Infinity, -Infinity or NaN strings'
    data = json_safe(data)
    encoded = json.dumps(data, indent=2, allow_nan=False)
    with (output/'strain.json').open('x') as handle:
        handle.write(encoded)
    return data


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('pdb','selection','ccd','upstream','output'):
        p.add_argument('--'+name,required=True)
    p.add_argument('--allow-4m9-oxt', action='store_true',
                   help='Audited 4ZBL/4M9 fragment: permit only missing CCD leaving atom OXT')
    args = p.parse_args()
    print(ATTRIBUTION)
    result = calculate(args.pdb,args.selection,args.ccd,args.upstream,args.output,args.allow_4m9_oxt)
    print(json.dumps(dict(status=result['status'],weighted_sum_TEU=result['weighted_sum_TEU'])))
