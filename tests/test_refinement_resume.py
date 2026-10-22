"""Refinement retry orchestration; scientific execution is validated separately."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import json
import pytest


def runner():
    path = Path(__file__).parents[1] / 'scripts/post/resume_ligand_refinement.py'
    spec = importlib.util.spec_from_file_location('refinement_resume', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_failed_attempt_preserved_success_not_rerun(tmp_path, monkeypatch):
    module = runner()
    source = tmp_path / 'source'; source.mkdir()
    for name in ('multiconformer_ligand_bound_with_protein.pdb', 'multiconformer_ligand_only.pdb'):
        (source / name).write_text('test input')
    reflections = tmp_path / 'input.mtz'; reflections.write_text('test reflections')
    env = tmp_path / 'env.sh'; env.write_text('test environment')
    root = tmp_path / 'output'; root.mkdir()
    args = SimpleNamespace(source=source, reflections=reflections, phenix_env=env, timeout_seconds=1)
    calls = []
    class Process:
        def __init__(self, command, cwd, **kwargs):
            self.cwd = cwd
            calls.append(cwd)
        def wait(self, **kwargs):
            if len(calls) == 1:
                (self.cwd / 'partial').write_text('failed attempt')
                return 1
            for ext in ('pdb', 'mtz', 'log'):
                (self.cwd / f'input_qFit_ligand.{ext}').write_text('mock completion')
            return 0
    monkeypatch.setattr(module.subprocess, 'Popen', Process)
    with pytest.raises(RuntimeError, match='code 1'):
        module.run(args, root)
    failed = (root / 'attempt_001/status.json').read_bytes()
    assert module.run(args, root) == 0
    assert module.run(args, root) == 0
    assert len(calls) == 2
    assert (root / 'attempt_001/status.json').read_bytes() == failed
    assert (root / 'attempt_001/partial').read_text() == 'failed attempt'
    assert json.loads((root / 'status.json').read_text())['status'] == 'success'
    (root / 'attempt_002/input_qFit_ligand.pdb').write_text('corrupted')
    with pytest.raises(ValueError, match='output checksum'):
        module.run(args, root)
    assert len(calls) == 2
    reflections.write_text('changed')
    with pytest.raises(ValueError, match='changed'):
        module.run(args, root)
