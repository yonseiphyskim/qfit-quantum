"""Regression tests for the revised single-seed and refinement workflow."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace
from decimal import Decimal
import dimod
import numpy as np
import pytest
from qfit.solvers import SASolver, CVXPYSolver, available_qubo_solvers
from qfit.occupancy_rounding import repair_values

ROOT = Path(__file__).parents[1]

def script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT/'scripts/post'/f'{name}.py')
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def test_sa_one_seed_same_bqm_and_decoding(monkeypatch):
    target, models = np.array([.6, .3]), np.eye(2)
    captured = []
    def sample(self, bqm, **kwargs):
        captured.append((bqm, kwargs))
        bits = {i: 0 for i in bqm.variables}
        for i in range(6): bits[i] = 1
        for i in range(10, 13): bits[i] = 1
        return dimod.SampleSet.from_samples_bqm(bits, bqm)
    from dwave.samplers import SimulatedAnnealingSampler
    monkeypatch.setattr(SimulatedAnnealingSampler, 'sample', sample)
    solver = SASolver(target, models)
    solver.solve_qubo(threshold=.2, cardinality=3)
    assert len(captured) == 1
    bqm, kwargs = captured[0]
    assert kwargs == dict(seed=1729, num_reads=128, num_sweeps=2000)
    Q, const = CVXPYSolver(target, models).compute_qubo_coeffs(cardinality=3)
    assert bqm.is_equal(dimod.BQM.from_qubo(Q/max(abs(Q).max(), 1)))
    np.testing.assert_allclose(solver.weights, [.6,.3])
    assert 'SASolver' in available_qubo_solvers


def test_sa_deterministic_real_sampler():
    bqm = dimod.BinaryQuadraticModel.from_ising({'a':1, 'b':-1}, {('a','b'):1})
    solver = SASolver(np.ones(2), np.eye(2))
    a, b = solver._sample_bqm(bqm), solver._sample_bqm(bqm)
    np.testing.assert_array_equal(a.record, b.record)


def test_actual_rounding_cases():
    q, changes = repair_values(dict(A=.60,D=.10,E=.24),dict(A=.64,D=.11,E=.26),.09)
    assert q == dict(A=Decimal('.64'),D=Decimal('.11'),E=Decimal('.25'))
    assert len(changes)==1
    q, _ = repair_values(dict(A=.27,B=.17,C=.23,D=.23,F=.11),dict(A=.27,B=.17,C=.23,D=.23,F=.11),.09)
    assert q['A']==Decimal('.26') and sum(q.values())==1


@pytest.mark.parametrize('q',[dict(A=.9),dict(A=.8,B=.4)])
def test_rounding_rejects_nonprecision_deviations(q):
    with pytest.raises(ValueError): repair_values(q,q,.09)


def test_auto_weight_recovery_preserves_search_and_coordinates():
    mod=script('real_space_refine_auto')
    class Sites(list):
        def deep_copy(self): return Sites(self)
    coords=Sites([(1,2,3)])
    obj=SimpleNamespace(xray_structure=SimpleNamespace(sites_cart=lambda:coords))
    calls=[]; events=[]
    def refine(self,optimize_weight=True,start_trial_weight_value=1):
        calls.append(start_trial_weight_value)
        if len(calls)<3: raise RuntimeError(mod.ERROR)
        self.weight_optimal=.023
        return 'done'
    assert mod.guarded(refine,events.append)(obj)=='done'
    assert calls==[1,.1,.01] and events[-1]['selected_weight']==.023


def test_auto_weight_rejects_coordinate_change():
    mod=script('real_space_refine_auto')
    class Sites(list):
        def deep_copy(self): return Sites(self)
    coords=Sites([(1,2,3)])
    obj=SimpleNamespace(xray_structure=SimpleNamespace(sites_cart=lambda:coords))
    def refine(self,optimize_weight=True,start_trial_weight_value=1):
        coords[0]=(9,9,9)
        raise RuntimeError(mod.ERROR)
    with pytest.raises(RuntimeError,match='changed starting coordinates'):
        mod.guarded(refine,lambda x:None)(obj)


def test_postprocess_ligand_rounding_and_original_preserved(tmp_path, monkeypatch):
    import sys
    monkeypatch.syspath_prepend(str(ROOT/'scripts/post'))
    mod=script('postprocess_cryoem_ligand')
    source=tmp_path/'source.pdb'; output=tmp_path/'final.pdb'
    lines=[]
    for i,(alt,q) in enumerate([('A',.60),('D',.10),('E',.24),('F',.06)],1):
        lines.append(f'HETATM{i:5d}  C1 {alt}LIG J 401    {float(i):8.3f}{2.:8.3f}{3.:8.3f}{q:6.2f}{20.:6.2f}           C  \n')
    source.write_text(''.join(lines)+'END\n'); original=source.read_bytes()
    result=mod.process(source,output,'J,401')
    atoms=[l for l in output.read_text().splitlines() if l.startswith('HETATM')]
    assert {l[16]:float(l[54:60]) for l in atoms}==dict(A=.64,D=.11,E=.25)
    assert result['atoms_removed']==1 and len(result['rounding_corrections'])==1
    assert source.read_bytes()==original
    assert {l[16]:l[30:54] for l in atoms}=={l[16]:l[30:54] for l in lines[:3]}
    with pytest.raises(FileExistsError):mod.process(source,output,'J,401')


def test_three_models_use_one_union_mask(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT/'scripts/post'))
    mod=script('evaluate_ligand_pair')
    class Ligand:
        resn=['LIG']; altloc=['A']
        def __init__(self,names):self.names=names;self.coor=np.zeros((len(names),3))
        def combine(self,other):return Ligand(self.names+other.names)
    paths={name:tmp_path/f'{name}.pdb' for name in ('classical','quantum','sa')}
    for p in paths.values():p.write_text('fixture')
    mapfile=tmp_path/'map';mapfile.write_text('map')
    monkeypatch.setattr(mod,'read_structure',lambda path,ignore:Ligand([Path(path).stem]))
    monkeypatch.setattr(mod,'select_ligand',lambda structure,selection:structure)
    class Map:
        resolution=2
        def canonical_unit_cell(self):return self
        def extract(self,coords,padding):return self
    monkeypatch.setattr(mod,'XMap',SimpleNamespace(fromfile=lambda *a,**k:Map()))
    scales=[]
    monkeypatch.setattr(mod,'MapScaler',lambda *a,**k:SimpleNamespace(scale=lambda ligand,**kw:scales.append(ligand.names)))
    masks=[]
    class Validator:
        def __init__(self,*a,**k):pass
        def rscc(self,ligand,mask_structure=None):
            if mask_structure is not None:masks.append(mask_structure)
            return .8
    monkeypatch.setattr(mod,'Validator',Validator)
    result=mod.evaluate_models(mapfile,paths,'J,401')
    assert scales==[['classical','quantum','sa']]
    assert len(masks)==3 and all(mask is masks[0] for mask in masks)
    assert all(result[name]['RSCC_common_mask']==.8 for name in paths)
