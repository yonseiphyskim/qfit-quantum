"""Regression checks for scientific objective and non-destructive postprocessing."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import os
import subprocess
import sys

import numpy as np
import pytest
from qfit.solvers import CVXPYSolver
from qfit.validator import Validator

ROOT=Path(__file__).resolve().parents[1]

@pytest.mark.parametrize('n,kmax', [(1,1),(2,2),(3,3),(4,0)])
def test_qubo_energy_matches_independent_penalty_equations(n,kmax):
    rng=np.random.default_rng(62)
    models=rng.normal(size=(n,7));target=rng.normal(size=7)
    solver=CVXPYSolver(target,models)
    solver.compute_qubo_coeffs(cardinality=kmax)
    effective=kmax or n
    for _ in range(20):
        bits=rng.integers(0,2,size=31*n+10+effective)
        x,u,v,y,z,k=np.split(bits,[10*n,10*n+10,20*n+10,30*n+10,31*n+10])
        w=.1*x.reshape(n,10).sum(axis=1)
        expected=np.sum((w@models-target)**2)+100*((w.sum()+.1*u.sum()-1)**2+np.sum((w+.1*v.reshape(n,10).sum(axis=1)-z)**2)+np.sum((w-.1*y.reshape(n,10).sum(axis=1)-.2*z)**2)+(z.sum()+k.sum()-effective)**2)
        actual=bits@solver.qubo_obj@bits+solver.qubo_const
        assert actual==pytest.approx(expected,abs=1e-8)


def test_edia_like_rejects_whole_residue():
    validator=Validator.__new__(Validator)
    with pytest.raises(ValueError,match='exactly one atom'):
        validator.edia_like_for_atom(SimpleNamespace(coor=np.zeros((2,3))))


def test_culling_preserves_occupancy_and_original(tmp_path):
    spec=importlib.util.spec_from_file_location('cull',ROOT/'scripts/post/cull_low_occupancy.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    def atom(serial,occ):
        return f'HETATM{serial:5d}  C1  LIG A   1       0.000   0.000   0.000{occ:6.2f} 20.00           C\n'
    text=atom(1,.09)+atom(2,.10)+atom(3,.45)+'END\n'
    src=tmp_path/'input.pdb';dst=tmp_path/'output.pdb';src.write_text(text)
    module.cull(src,dst)
    assert src.read_text()==text
    assert dst.read_text()==atom(2,.10)+atom(3,.45)+'END\n'
    with pytest.raises(FileExistsError):module.cull(src,dst)
    with pytest.raises(ValueError):module.cull(src,src)

@pytest.mark.parametrize('failure', [False,True])
@pytest.mark.parametrize('modern', [False,True])
def test_refinement_parameters_custom_inputs_and_failure(tmp_path,failure,modern):
    bindir=tmp_path/'bin';bindir.mkdir()
    fake='''#!/usr/bin/env python3
import os,sys,pathlib,shutil
name=pathlib.Path(sys.argv[0]).name
p=pathlib.Path
if name=='phenix.mtz.dump': print('Resolution range: 30.00 1.80\\nFP amplitude\\nSIGFP sigma\\nFREE integer')
elif name=='remove_duplicates':shutil.copyfile(sys.argv[1],sys.argv[1]+'.fixed')
elif name=='phenix.pdbtools':
 source=sys.argv[-1];shutil.copyfile(source,source[:-6]+'.f_modified.pdb')
elif name=='phenix.ready_set':
 source=next(x.split('=',1)[1] for x in sys.argv[1:] if x.startswith('pdb_file_name='));p(source[:-4]+'.ligands.cif').write_text('data_ligand')
elif name=='phenix.refine':

 if '--show-defaults' in sys.argv:print('data_manager {' if os.environ.get('MODERN')=='1' else 'legacy');sys.exit(0)
 params=p(sys.argv[4]).read_text();p('seen.params').write_text(params)
 if os.environ.get('MODERN')=='1':
  assert 'user_selected_labels = \"FP,SIGFP\"' in params
  assert 'user_selected_labels = \"FREE\"' in params
 else:
  assert 'labels=FP,SIGFP' in params
  assert 'r_free_flags.label=FREE' in params
  assert 'r_free_flags.generate=False' in params
 assert sys.argv[1]=='custom.pdb.f_modified.pdb'
 if os.environ.get('FAIL_REFINE')=='1':sys.exit(9)
 for ext in ['pdb','mtz','log']:p('input_002.'+ext).write_text(p('custom.pdb').read_text() if ext=='pdb' else 'ok')
'''
    for name in ['phenix.mtz.dump','remove_duplicates','phenix.pdbtools','phenix.ready_set','phenix.refine']:
        p=bindir/name;p.write_text(fake.replace('#!/usr/bin/env python3',f'#!{sys.executable}'));p.chmod(0o755)
    (tmp_path/'custom.pdb').write_text('HETATM    1  C1  LIG A   1       0.000   0.000   0.000  0.45 20.00           C\nEND\n')
    (tmp_path/'ligand-custom.pdb').write_text('END\n');(tmp_path/'input.mtz').write_text('mock')
    env=dict(os.environ,PHENIX='mock',PATH=str(bindir)+os.pathsep+str(Path(sys.executable).parent)+os.pathsep+os.environ['PATH'],FAIL_REFINE=str(int(failure)),MODERN=str(int(modern)))
    cmd=['bash',str(ROOT/'scripts/post/qfit_final_refine_ligand.sh'),'input.mtz','custom.pdb','ligand-custom.pdb']
    result=subprocess.run(cmd,cwd=tmp_path,env=env,capture_output=True,text=True)
    assert (result.returncode!=0)==failure,result.stdout+result.stderr
    assert (tmp_path/'input_qFit_ligand.pdb').exists()==(not failure)
    if not failure:
        second=subprocess.run(cmd,cwd=tmp_path,env=env,capture_output=True,text=True)
        assert second.returncode!=0 and 'Refusing existing output' in second.stderr

@pytest.mark.parametrize('altlocs,occupancies,scores,expected', [
    ([''],[.7],[.8],.56),
    (['A','F'],[.4,.6],[.2,.8],.56),
    (['','A','F'],[1.,.4,.6],[.5,.2,.8],.4*((((.5+.1)**-2+(.2+.1)**-2)/2)**-.5-.1)+.6*((((.5+.1)**-2+(.8+.1)**-2)/2)**-.5-.1)),
])
def test_ediam_single_multiple_and_shared_atoms(altlocs,occupancies,scores,expected):
    from qfit.command_line.edia import _BaseEDIA
    n=len(altlocs)
    residue=SimpleNamespace(name=np.array([str(i) for i in range(n)]),e=np.array(['C']*n),charge=np.array(['']*n),coor=np.zeros((n,3)),q=np.array(occupancies),resi=np.ones(n,dtype=int),b=np.ones(n),altloc=np.array(altlocs),chain=np.array(['A']*n))
    engine=_BaseEDIA.__new__(_BaseEDIA)
    engine.calc_edia=lambda atom,*args:(0.,0.,scores[int(atom)])
    engine.calc_opia_residue=lambda *args:.7
    combined,_=engine.calc_edia_residue(residue)
    assert combined==pytest.approx(expected)
    assert len(engine.residue_results[0]['conformers'])==max(1,len(set(altlocs)-{''}))

@pytest.mark.parametrize('kwargs', [{'K':0},{'Delta':0},{'threshold':1.2},{'cardinality':1.5},{'cardinality':-1},{'lam0':float('nan')}])
def test_invalid_qubo_parameters_fail_before_submission(kwargs):
    with pytest.raises(ValueError):
        CVXPYSolver(np.ones(1),np.ones((1,1))).compute_qubo_coeffs(**kwargs)


def test_isotropic_derivative_does_not_modify_original_atoms(tmp_path):
    spec=importlib.util.spec_from_file_location('paired',ROOT/'scripts/post/evaluate_ligand_pair.py')
    paired=importlib.util.module_from_spec(spec);spec.loader.exec_module(paired)
    atom='HETATM    1  C1  LIG A   1       0.000   0.000   0.000  0.45 20.00           C\n'
    orphan='ANISOU    2  C2  LIG A   1     1000   1000   1000      0      0      0       C\n'
    source=tmp_path/'original.pdb';source.write_text(atom+orphan+'END\n')
    structure=paired.read_structure(source,ignore_anisou=True)
    ligand=paired.select_ligand(structure,'A,1')
    np.testing.assert_allclose(ligand.coor,[[0,0,0]])
    np.testing.assert_allclose(ligand.q,[.45])
    assert source.read_text()==atom+orphan+'END\n'
    with pytest.raises(ValueError,match='Empty ligand'):
        paired.select_ligand(structure,'B,1')


@pytest.mark.parametrize("limit", [1, 2, 3, 4])
def test_cardinality_penalty_is_zero_for_every_allowed_subset(limit):
    import itertools
    import dimod
    n=5
    solver=CVXPYSolver(np.zeros(n),np.eye(n))
    q,c=solver.compute_qubo_coeffs(lam0=0,lam1=0,lam2=0,lam3=100,cardinality=limit)
    bqm=dimod.BQM.from_qubo(q)
    start=30*n+10
    for selected in itertools.product([0,1], repeat=n):
        energies=[]
        for slack in itertools.product([0,1], repeat=limit):
            bits=np.zeros(len(q),dtype=int)
            bits[start:start+n]=selected
            bits[start+n:]=slack
            energy=bqm.energy(dict(enumerate(bits)))+c
            expected=100*(sum(selected)+sum(slack)-limit)**2
            assert energy==pytest.approx(expected,abs=1e-8)
            energies.append(energy)
        assert min(energies)==pytest.approx(100*max(0,sum(selected)-limit)**2)


def test_strain_uses_refined_weights_not_minimum_or_renormalization():
    spec=importlib.util.spec_from_file_location('paired',ROOT/'scripts/post/evaluate_ligand_pair.py')
    paired=importlib.util.module_from_spec(spec);spec.loader.exec_module(paired)
    ligand=SimpleNamespace(altloc=np.array(['','A','A','F','F']),q=np.array([1.,.2,.2,.6,.6]))
    result=paired.occupancy_weighted_strain(ligand,{'A':2.,'F':10.})
    assert result['occupancy_weighted_strain']==pytest.approx(6.4)
    assert result['occupancy_sum']==pytest.approx(.8)
    with pytest.raises(ValueError,match='exactly match'):
        paired.occupancy_weighted_strain(ligand,{'A':2.})
    with pytest.raises(ValueError,match='Invalid'):
        paired.occupancy_weighted_strain(ligand,{'A':2.,'F':float('nan')})
    ligand.q[2]=.3
    with pytest.raises(ValueError,match='single finite'):
        paired.occupancy_weighted_strain(ligand,{'A':2.,'F':10.})
