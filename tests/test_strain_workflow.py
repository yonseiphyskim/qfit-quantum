"""Offline tests for pinned strain dependencies and unchanged-coordinate input."""
import importlib.util
import json
from pathlib import Path
import shutil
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
