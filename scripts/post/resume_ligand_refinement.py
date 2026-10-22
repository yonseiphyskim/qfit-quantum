#!/usr/bin/env python3
"""Retry Phenix from immutable qFit output copies, without invoking any solver.

Each attempt has a fresh directory. Failed/partial attempts are preserved;
a completed attempt is verified and reused, never run again implicitly.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import tempfile
import time


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, data):
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix=".pending-")
    try:
        with os.fdopen(fd, "w") as stream:
            json.dump(data, stream, indent=2)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--reflections", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--phenix-env", type=Path, required=True)
    p.add_argument("--timeout-seconds", type=float, default=14400)
    args = p.parse_args()
    if args.timeout_seconds <= 0:
        p.error("timeout must be positive")
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".lock").open("w") as lock:
        # Lock held by the parent process; concurrent attempts cannot collide.
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return run(args, root)


def run(args, root):
    script = Path(__file__).with_name("qfit_final_refine_ligand.sh").resolve()
    sources = {"input.mtz": args.reflections.resolve()}
    for name in ("multiconformer_ligand_bound_with_protein.pdb", "multiconformer_ligand_only.pdb"):
        sources[name] = (args.source / name).resolve()
    identity = {name: sha(path) for name, path in sources.items()}
    identity["refinement_script"] = sha(script)
    identity["resume_script"] = sha(__file__)
    identity["phenix_env"] = sha(args.phenix_env)
    manifest = root / "inputs" / "manifest.json"
    if manifest.exists():
        if json.loads(manifest.read_text())["sha256"] != identity:
            raise ValueError("Refinement inputs/script/environment changed; use a new output root")
    else:
        bundle = Path(tempfile.mkdtemp(dir=root, prefix=".pending-inputs-"))
        try:
            for name, path in sources.items():
                shutil.copyfile(path, bundle / name)
                if sha(bundle / name) != identity[name]:
                    raise ValueError("Input changed while copying")
            save(bundle / "manifest.json", {"sha256": identity,
                 "sources": {k: str(v) for k, v in sources.items()}})
            os.rename(bundle, root / "inputs")
        finally:
            if bundle.exists():
                shutil.rmtree(bundle)
    for name in sources:
        if sha(root / "inputs" / name) != identity[name]:
            raise ValueError("Refinement input copy checksum mismatch")
    status_path = root / "status.json"
    if status_path.exists():
        status = json.loads(status_path.read_text())
        if status["status"] == "success":
            for name, expected in status["outputs_sha256"].items():
                if sha(root / status["attempt"] / name) != expected:
                    raise ValueError("Completed refinement output checksum mismatch")
            print(json.dumps(status))
            return 0
    number = 1
    while (root / f"attempt_{number:03d}").exists():
        number += 1
    attempt = root / f"attempt_{number:03d}"
    attempt.mkdir()
    for name in sources:
        shutil.copyfile(root / "inputs" / name, attempt / name)
    command = ["/bin/bash", "-c",
               'source "$1"; bash "$2" input.mtz multiconformer_ligand_bound_with_protein.pdb multiconformer_ligand_only.pdb',
               "refinement", str(args.phenix_env.resolve()), str(script)]
    state = {"status": "running", "attempt": attempt.name,
             "started_unix": time.time(), "command": command, "cloud_calls": 0}
    save(status_path, state)
    try:
        with (attempt / "stdout.log").open("w") as log:
            process = subprocess.Popen(command, cwd=attempt, stdout=log,
                                       stderr=subprocess.STDOUT, start_new_session=True)
            try:
                returncode = process.wait(timeout=args.timeout_seconds)
            except BaseException:
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                process.wait()
                raise
        if returncode:
            raise RuntimeError(f"Refinement exited with code {returncode}")
        outputs = ["input_qFit_ligand.pdb", "input_qFit_ligand.mtz", "input_qFit_ligand.log"]
        for name in outputs:
            if not (attempt / name).stat().st_size:
                raise ValueError(f"Empty refinement output: {name}")
        state.update(status="success", outputs_sha256={n: sha(attempt / n) for n in outputs})
        return 0
    except BaseException as exc:
        state.update(status="failed", error_type=type(exc).__name__, error=str(exc))
        raise
    finally:
        state["elapsed_seconds"] = time.time() - state["started_unix"]
        save(attempt / "status.json", state)
        save(status_path, state)


if __name__ == "__main__":
    def interrupted(signum, frame):
        raise KeyboardInterrupt(f"Signal {signum}")
    signal.signal(signal.SIGTERM, interrupted)
    raise SystemExit(main())
