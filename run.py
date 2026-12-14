"""Run a small CO2-water ORCA DFT example and summarize the energies."""

from __future__ import annotations

import csv
import os
import re
import shutil
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "inputs"
RUNS = ROOT / "runs"
RESULTS = ROOT / "results"
SYSTEMS = ("water", "co2", "water_co2")
HARTREE_TO_KJ_MOL = 2625.499638
ENERGY_PATTERN = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")


def find_orca() -> Path:
    override = os.environ.get("ORCA_BIN")
    if override:
        path = Path(override).expanduser().resolve()
    elif os.name == "nt":
        path = Path(os.environ["LOCALAPPDATA"]) / "Programs" / "ORCA_7.0" / "orca.exe"
    else:
        raise SystemExit("Set ORCA_BIN to the full path of the quantum-chemistry ORCA executable.")
    if not path.is_file():
        raise SystemExit(f"Quantum-chemistry ORCA was not found: {path}")
    return path


def run_system(orca: Path, name: str) -> float:
    workdir = RUNS / name
    workdir.mkdir(parents=True, exist_ok=True)
    input_path = workdir / f"{name}.inp"
    shutil.copyfile(INPUTS / f"{name}.inp", input_path)
    output_path = workdir / f"{name}.out"

    print(f"Running {name} ...", flush=True)
    with output_path.open("w", encoding="utf-8") as output:
        completed = subprocess.run(
            [str(orca), input_path.name],
            cwd=workdir,
            stdout=output,
            stderr=subprocess.STDOUT,
            check=False,
        )
    text = output_path.read_text(encoding="utf-8", errors="replace")
    if completed.returncode != 0 or "ORCA TERMINATED NORMALLY" not in text:
        raise SystemExit(f"ORCA failed for {name}. Read {output_path}")
    if "THE OPTIMIZATION HAS CONVERGED" not in text:
        raise SystemExit(f"Geometry optimization did not converge for {name}. Read {output_path}")
    matches = ENERGY_PATTERN.findall(text)
    if not matches:
        raise SystemExit(f"No final energy found for {name}. Read {output_path}")
    return float(matches[-1])


def main() -> None:
    orca = find_orca()
    energies = {name: run_system(orca, name) for name in SYSTEMS}
    delta_hartree = energies["water_co2"] - energies["water"] - energies["co2"]
    delta_kj_mol = delta_hartree * HARTREE_TO_KJ_MOL

    RESULTS.mkdir(exist_ok=True)
    csv_path = RESULTS / "energies.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("system", "energy_hartree"))
        for name in SYSTEMS:
            writer.writerow((name, f"{energies[name]:.12f}"))
        writer.writerow(("association_energy_hartree", f"{delta_hartree:.12f}"))
        writer.writerow(("association_energy_kj_mol", f"{delta_kj_mol:.3f}"))

    print(f"Association energy: {delta_kj_mol:.3f} kJ/mol")
    print(f"Summary saved to {csv_path}")


if __name__ == "__main__":
    main()
