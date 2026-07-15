#!/usr/bin/env python3
"""Run qFit-Quantum QUBO penalty-weight sensitivity on selected ligand cases.

This script intentionally stops at qfit_ligand output. It does not run Phenix
refinement, RSCC, or EDIAm post-processing. For each (PDB, lambda), qfit_ligand
is executed in an isolated output directory and the ligand-only PDB occupancy
summary is parsed directly from the generated PDB file.
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shlex
import subprocess
import time
from pathlib import Path

DEFAULT_PDBS = ["5DPX", "7GRX", "4YWR", "4G95", "2ABS", "5NT0"]
DEFAULT_LAMBDAS = [1, 3, 10, 30, 100, 300]
DEFAULT_BASE = Path("/Users/khs/Desktop/desktop/qfit-quantum")
DEFAULT_QFIT_LIGAND = Path("/Users/khs/miniconda3/envs/qfit-quantum-test/bin/qfit_ligand")
DEFAULT_SOURCE = Path("/Users/khs/qfit-quantum/src")
FIELDNAMES = [
    "PDB",
    "lambda",
    "status",
    "elapsed_s",
    "selection",
    "objective",
    "conformer_count",
    "occupancy_sum",
    "occupancy_summary",
    "constant_occupancy",
    "run_dir",
    "log",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-dir", type=Path, default=DEFAULT_BASE)
    parser.add_argument("--qfit-ligand", type=Path, default=DEFAULT_QFIT_LIGAND)
    parser.add_argument("--source-dir", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--pdb", nargs="+", default=DEFAULT_PDBS)
    parser.add_argument("--lambda-values", nargs="+", type=float, default=DEFAULT_LAMBDAS)
    parser.add_argument("--labels", default="2FOFCWT,PH2FOFCWT")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--num-conf", type=int, default=10000)
    parser.add_argument(
        "--time-limit",
        type=float,
        default=5.0,
        help="D-Wave hybrid BQM time limit in seconds",
    )
    parser.add_argument("--resume", action="store_true", help="skip completed run directories with a ligand-only PDB")
    parser.add_argument("--dry-run", action="store_true", help="print commands without executing")
    return parser.parse_args()


def read_case_from_log(case_dir: Path) -> dict[str, str]:
    log = case_dir / "qfit_ligand.log"
    if not log.exists():
        raise FileNotFoundError(f"missing qfit_ligand.log for {case_dir.name}: {log}")
    command_lines = []
    for line in log.read_text(errors="ignore").splitlines():
        payload = line.split(" : ", 1)[-1].strip()
        if "/qfit_ligand " in payload or payload.startswith("qfit_ligand "):
            command_lines.append(payload)
    if not command_lines:
        raise RuntimeError(f"could not find qfit_ligand command in {log}")
    # Use the last command if the log contains multiple runs.
    parts = shlex.split(command_lines[-1])
    selection = None
    smiles = None
    for i, part in enumerate(parts):
        if part == "-sm" and i + 1 < len(parts):
            smiles = parts[i + 1]
    # Positional args are command, map, maybe -l pair, structure, selection.
    # The existing logs always contain the selection as the token immediately
    # before -sm.
    if "-sm" in parts:
        idx = parts.index("-sm")
        if idx >= 1:
            selection = parts[idx - 1]
    if not selection or not smiles:
        raise RuntimeError(f"could not parse selection/smiles from {log}")
    return {"selection": selection, "smiles": smiles}


def pdb_inputs(base: Path, pdb: str) -> tuple[Path, Path]:
    pdb_upper = pdb.upper()
    pdb_lower = pdb.lower()
    case_dir = base / pdb_upper
    map_file = case_dir / f"composite_omit_map_{pdb_lower}.mtz"
    structure = case_dir / f"{pdb_lower}.pdb"
    if not map_file.exists():
        raise FileNotFoundError(map_file)
    if not structure.exists():
        raise FileNotFoundError(structure)
    return map_file, structure


def parse_ligand_occupancies(pdb_path: Path) -> dict[str, object]:
    occ_by_alt: dict[str, list[float]] = {}
    if not pdb_path.exists():
        return {
            "conformer_count": "",
            "occupancy_sum": "",
            "occupancy_summary": "",
            "constant_occupancy": "",
        }
    for line in pdb_path.read_text(errors="ignore").splitlines():
        if not line.startswith("HETATM"):
            continue
        alt = line[16:17].strip() or "."
        try:
            occ = float(line[54:60])
        except ValueError:
            continue
        occ_by_alt.setdefault(alt, []).append(occ)
    means = {alt: sum(vals) / len(vals) for alt, vals in occ_by_alt.items() if vals}
    constant = all(len({round(v, 6) for v in vals}) <= 1 for vals in occ_by_alt.values())
    ordered = sorted(means)
    return {
        "conformer_count": len(means),
        "occupancy_sum": sum(means.values()) if means else "",
        "occupancy_summary": ", ".join(f"{alt}:{means[alt]:.2f}" for alt in ordered),
        "constant_occupancy": constant,
    }


def parse_objective(log_path: Path) -> str:
    if not log_path.exists():
        return ""
    text = log_path.read_text(errors="ignore")
    vals = re.findall(r"D-Wave hybrid solved QUBO: Objective=([0-9.eE+-]+)", text)
    return vals[-1] if vals else ""


def lambda_label(value: float) -> str:
    return (f"{value:g}").replace(".", "p").replace("-", "m")


def row_key(row: dict[str, object]) -> tuple[str, str]:
    return str(row["PDB"]).upper(), f"{float(row['lambda']):g}"


def load_summary(path: Path) -> dict[tuple[str, str], dict[str, object]]:
    if not path.exists():
        return {}
    with path.open(newline="") as fh:
        return {row_key(row): row for row in csv.DictReader(fh)}


def write_summary(path: Path, rows_by_key: dict[tuple[str, str], dict[str, object]]) -> None:
    ordered = sorted(rows_by_key.values(), key=lambda row: (str(row["PDB"]), float(row["lambda"])))
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(ordered)


def main() -> int:
    args = parse_args()
    base = args.base_dir
    out = args.output_dir or (base / "analysis_outputs" / "lambda_sensitivity")
    runs = out / "runs"
    summary_path = out / "lambda_sensitivity_summary.csv"

    rows_by_key = {} if args.dry_run else load_summary(summary_path)
    for pdb in args.pdb:
        pdb = pdb.upper()
        case_dir = base / pdb
        case = read_case_from_log(case_dir)
        map_file, structure = pdb_inputs(base, pdb)
        for lam in args.lambda_values:
            lstr = lambda_label(lam)
            run_dir = runs / pdb / f"lambda_{lstr}"
            run_log = run_dir / "qfit_ligand_lambda.log"
            ligand_only = run_dir / "multiconformer_ligand_only.pdb"
            cmd = [
                str(args.qfit_ligand),
                str(map_file),
                "-l",
                args.labels,
                str(structure),
                case["selection"],
                "-sm",
                case["smiles"],
                "-p",
                str(args.threads),
                "-nc",
                str(args.num_conf),
            ]
            env = os.environ.copy()
            env["PYTHONPATH"] = str(args.source_dir) + os.pathsep + env.get("PYTHONPATH", "")
            env["QFIT_QUBO_LAMBDA"] = str(lam)
            env["QFIT_DWAVE_TIME_LIMIT"] = str(args.time_limit)
            status = "skipped"
            elapsed = 0.0
            if args.dry_run:
                print("cd", run_dir)
                print("QFIT_QUBO_LAMBDA=", lam, "PYTHONPATH=", env["PYTHONPATH"], shlex.join(cmd))
                continue
            out.mkdir(parents=True, exist_ok=True)
            runs.mkdir(parents=True, exist_ok=True)
            run_dir.mkdir(parents=True, exist_ok=True)
            current_key = (pdb, f"{lam:g}")
            previous = rows_by_key.get(current_key, {})
            if args.resume and ligand_only.exists():
                status = str(previous.get("status") or "exists")
                elapsed = previous.get("elapsed_s", elapsed)
            else:
                start = time.time()
                with run_log.open("w") as fh:
                    fh.write(f"# lambda={lam}\n# cwd={run_dir}\n# command={shlex.join(cmd)}\n\n")
                    fh.flush()
                    proc = subprocess.run(cmd, cwd=run_dir, env=env, stdout=fh, stderr=subprocess.STDOUT, check=False)
                elapsed = time.time() - start
                status = "ok" if proc.returncode == 0 else f"failed:{proc.returncode}"
            occ = parse_ligand_occupancies(ligand_only)
            objective = parse_objective(run_log) or parse_objective(run_dir / "qfit_ligand.log")
            row = {
                "PDB": pdb,
                "lambda": lam,
                "status": status,
                "elapsed_s": elapsed,
                "selection": case["selection"],
                "objective": objective,
                **occ,
                "run_dir": str(run_dir),
                "log": str(run_log),
            }
            rows_by_key[row_key(row)] = row
            write_summary(summary_path, rows_by_key)
            print(pdb, lam, status, occ.get("occupancy_summary", ""))
    if args.dry_run:
        print("dry run complete")
    else:
        print("wrote", summary_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
