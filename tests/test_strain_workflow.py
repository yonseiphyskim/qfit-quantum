"""Offline tests for pinned strain dependencies and unchanged-coordinate input."""
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import sys
import pytest

ROOT = Path(__file__).parents[1]


def get_upstream():
    spec = importlib.util.spec_from_file_location('strain_upstream',ROOT/'scripts/strain/upstream.py')
    module = importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def test_attribution_matches_readme_and_manifest_is_fixed():
    module = get_upstream()
    assert module.ATTRIBUTION in (ROOT/'README.md').read_text()
    assert module.MANIFEST['commit']=='ffe3d0c9df04c7279e290f610135ca5ec8143e3c'
    assert len(module.MANIFEST['files'])==5
    assert all(len(value)==64 for value in module.MANIFEST['files'].values())


def test_dependency_checksum_failure_and_preserved_existing_file(tmp_path,monkeypatch):
    module=get_upstream()
    name=next(iter(module.MANIFEST['files']))
    file=tmp_path/name;file.write_text('different contents')
    monkeypatch.setattr(module.urllib.request,'urlopen',lambda *a,**k:pytest.fail('Unexpected network'))
    with pytest.raises(ValueError,match='checksum mismatch'):module.verify(tmp_path)
    with pytest.raises(ValueError,match='Refusing to overwrite'):module.install(tmp_path)
    assert file.read_text()=='different contents'


def test_ccd_conversion_preserves_coordinates_and_rejects_missing_atom(tmp_path,monkeypatch):
    pytest.importorskip('gemmi');pytest.importorskip('openbabel')
    from rdkit import Chem
    monkeypatch.syspath_prepend(str(ROOT/'scripts/strain'))
    import chemistry
    ccd=tmp_path/'BUT.cif'
    ccd.write_text('''data_BUT
_chem_comp.id BUT
loop_
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
C1 C 0
C2 C 0
C3 C 0
C4 C 0
loop_
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
C1 C2 SING
C2 C3 SING
C3 C4 SING
''')
    positions=[(0.,0.,0.),(1.5,0.,0.),(2.,1.4,0.),(3.,1.8,1.)]
    atoms={f'C{i}':f'HETATM{i:5d} {"C"+str(i):>4} BUT A   1    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{20.:6.2f}           C  '
           for i,(x,y,z) in enumerate(positions,1)}
    block,_,_=chemistry.make_mol2(atoms,'BUT','fixture',ccd)
    mol=Chem.MolFromMol2Block(block,sanitize=False,removeHs=False)
    assert mol.GetNumAtoms()==4
    for atom in mol.GetAtoms():
        i=int(atom.GetProp('_TriposAtomName')[1:])-1
        assert tuple(mol.GetConformer().GetAtomPosition(atom.GetIdx()))==positions[i]
    with pytest.raises(ValueError,match='atom names mismatch'):
        chemistry.make_mol2({k:v for k,v in atoms.items() if k!='C4'},'BUT','fixture',ccd)


def test_unbounded_confidence_interval_is_json_safe(monkeypatch):
    pytest.importorskip('gemmi');pytest.importorskip('openbabel')
    monkeypatch.syspath_prepend(str(ROOT/'scripts/strain'))
    from calculate_strain import json_safe
    raw=dict(weighted_sum_TEU=2.1,ci=[0.,float('inf')])
    safe=json_safe(raw)
    assert safe['weighted_sum_TEU']==2.1 and safe['ci']==[0.,'Infinity']
    assert json.loads(json.dumps(safe,allow_nan=False))==safe


@pytest.fixture
def strain_files(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / 'scripts/post'))
    models, sources = {}, {}
    for index, name in enumerate(('classical', 'quantum', 'sa'), 1):
        pdb = tmp_path / f'{name}.pdb'
        # All three models have the same residue and altloc labels.
        pdb.write_text(
            f'HETATM    1  C1 ALIG A 301       {index}.000   0.000   0.000  0.20 20.00           C\n'
            f'HETATM    2  C1 BLIG A 301       {index}.000   1.000   0.000  0.60 20.00           C\nEND\n'
        )
        source = tmp_path / f'{name}.json'
        source.write_text(json.dumps({
            'method': 'fixture', 'library_version': '1', 'unit': 'TEU',
            'pdb_sha256': hashlib.sha256(pdb.read_bytes()).hexdigest(),
            'selection': 'A,301', 'energies': {'A': index, 'B': 10},
        }))
        models[name], sources[name] = pdb, source
    return models, sources


@pytest.mark.parametrize('cli', ['pair', 'models'])
@pytest.mark.parametrize('problem, error', [
    ('swap', 'pdb_sha256'), ('missing_hash', 'pdb_sha256'),
    ('wrong_site', 'selection'), ('flagged', 'unsuccessful'),
    ('wrong_unit', 'units must match'),
])
def test_strain_cli_rejects_bad_inputs_before_map_evaluation(
        strain_files, tmp_path, monkeypatch, cli, problem, error):
    import evaluate_ligand_pair
    import evaluate_ligand_models

    models, sources = strain_files
    if problem == 'swap':
        sources['classical'], sources['quantum'] = sources['quantum'], sources['classical']
    else:
        payload = json.loads(sources['quantum'].read_bytes())
        if problem == 'missing_hash':
            del payload['pdb_sha256']
        elif problem == 'wrong_site':
            payload['selection'] = 'A,301:B'
        elif problem == 'flagged':
            payload['status'] = 'flagged'
        elif problem == 'wrong_unit':
            payload['unit'] = 'kcal/mol'
        sources['quantum'].write_text(json.dumps(payload))

    output = tmp_path / 'metrics.json'
    argv = [cli, '--map', str(tmp_path / 'unused.mtz'), '--selection', 'A,301',
            '--output', str(output)]
    if cli == 'pair':
        run = evaluate_ligand_pair.main
        for name in ('classical', 'quantum'):
            argv.extend([f'--{name}', str(models[name]), f'--{name}-strain-json', str(sources[name])])
    else:
        run = evaluate_ligand_models.main
        for name in models:
            argv.extend(['--model', f'{name}={models[name]}', '--strain', f'{name}={sources[name]}'])
    monkeypatch.setattr(sys, 'argv', argv)
    with pytest.raises(ValueError, match=error):
        run()
    assert not output.exists()


def test_strain_follows_pdb_content_and_preserves_weights(strain_files, tmp_path):
    import evaluate_ligand_pair as evaluator

    models, sources = strain_files
    models['sa'] = models['sa'].rename(tmp_path / 'relocated.pdb')
    inputs = {name: {'sha256': hashlib.sha256(pdb.read_bytes()).hexdigest()}
              for name, pdb in models.items()}
    ligands = {name: evaluator.select_ligand(evaluator.read_structure(pdb), 'A,301')
               for name, pdb in models.items()}
    scores = evaluator.evaluate_strains(sources, ligands, inputs, 'A,301')
    for index, name in enumerate(models, 1):
        assert scores[name]['occupancy_weighted_strain'] == pytest.approx(index * .2 + 6)
        assert scores[name]['provenance']['sha256'] == hashlib.sha256(sources[name].read_bytes()).hexdigest()
