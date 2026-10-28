"""Conformer extraction preserves deposited coordinates, q/B and shared atoms."""
import importlib.util
from pathlib import Path
import subprocess
import sys
import pytest

SCRIPT = Path(__file__).parents[1] / 'scripts/post/split_multiconformer_ligand.py'
spec = importlib.util.spec_from_file_location('ligand_splitter', SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def atom(serial, name, alt='', q=1., chain='J', icode=''):
    return (f'HETATM{serial:5d} {name:>4}{alt or " "}LIG {chain} 401{icode or " "}   '
            f'{float(serial):8.3f}{2.:8.3f}{3.:8.3f}{q:6.2f}{23.4:6.2f}           C  \n')


def test_shared_atoms_and_anisou_preserved(tmp_path):
    atoms = [atom(1,'C1'), atom(2,'C2','A',.7), atom(3,'C2','B',.3)]
    anisou = 'ANISOU' + atoms[2][6:28] + '   1234   2345   3456      0      0      0       C  \n'
    source = tmp_path/'source.pdb'; source.write_text(''.join(atoms)+anisou+'END\n')
    original = source.read_bytes()
    outputs = module.split_ligand(source,'J,401','model',tmp_path/'split')
    for path, alt in zip(outputs, ['A','B']):
        result = path.read_text().splitlines(keepends=True)
        expected = [line[:16]+' '+line[17:] for line in atoms if line[16] in (' ',alt)]
        assert [line for line in result if line.startswith('HETATM')] == expected
        assert any(line.startswith('ANISOU') for line in result) == (alt=='B')
    assert source.read_bytes()==original
    with pytest.raises(FileExistsError): module.split_ligand(source,'J,401','model',tmp_path/'split')


def test_single_conformer_insertion_code_and_cli(tmp_path):
    source=tmp_path/'source.pdb'; source.write_text(atom(1,'C1',q=.65,icode='B')+'END\n')
    subprocess.run([sys.executable,str(SCRIPT),str(source),'--residue','J,401:B',
                    '--output_name','single','-d',str(tmp_path/'out')],check=True,capture_output=True)
    assert (tmp_path/'out/single_ligand_A.pdb').read_text()==source.read_text()
    with pytest.raises(ValueError,match='Empty'): module.split_ligand(source,'J,401','empty',tmp_path/'empty')


def test_collision_preflight_and_ambiguous_atoms(tmp_path):
    source=tmp_path/'source.pdb'; source.write_text(atom(1,'C1','A',.7)+atom(2,'C1','B',.3))
    destination=tmp_path/'model_ligand_B.pdb';destination.write_text('keep')
    with pytest.raises(FileExistsError): module.split_ligand(source,'J,401','model',tmp_path)
    assert destination.read_text()=='keep' and not (tmp_path/'model_ligand_A.pdb').exists()
    source.write_text(atom(1,'C1')+atom(2,'C1','A',.7))
    with pytest.raises(ValueError,match='Duplicate'): module.split_ligand(source,'J,401','duplicate',tmp_path)
