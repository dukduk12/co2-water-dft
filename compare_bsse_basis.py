"""Boys--Bernardi counterpoise at one fixed T-shaped H2O--CO2 geometry."""

from __future__ import annotations

import csv
import re
import subprocess
from pathlib import Path

from run import HARTREE_TO_KJ_MOL, find_orca
from scan_distance import read_xyz


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
RUNS = ROOT / "runs" / "bsse_basis"
BASIS_SETS = ("def2-SVP", "def2-TZVP", "def2-TZVPD")
R_A = 2.7  # Water O to CO2 C, in the T-shaped orientation.
ENERGY_RE = re.compile(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", re.M)
D4_RE = re.compile(r"^Dispersion correction\s+(-?\d+\.\d+)", re.M)


def fixed_geometry():
    water_raw = read_xyz(RESULTS / "water_opt.xyz")
    co2_raw = read_xyz(RESULTS / "co2_opt.xyz")
    water = [(s, x - water_raw[0][1], y - water_raw[0][2], -(z - water_raw[0][3]))
             for s, x, y, z in water_raw]
    co2 = [(s, z - co2_raw[1][3], y - co2_raw[1][2], R_A)
           for s, x, y, z in co2_raw]
    return water, co2


def calculate(basis: str, job: str, atoms, ghost_indices: set[int] = frozenset()):
    workdir = RUNS / basis / job
    workdir.mkdir(parents=True, exist_ok=True)
    input_path = workdir / f"{job}.inp"
    method = f"! B3LYP D4 {basis} TightSCF SP"
    lines = [method, "", "* xyz 0 1"]
    for index, (symbol, x, y, z) in enumerate(atoms):
        if index in ghost_indices:
            symbol += ":"
        lines.append(f"{symbol:<2} {x: .12f} {y: .12f} {z: .12f}")
    input_text = "\n".join([*lines, "*", ""])
    output_path = workdir / f"{job}.out"
    cached = input_path.is_file() and output_path.is_file() and input_path.read_text(encoding="utf-8") == input_text
    if cached:
        old_output = output_path.read_text(encoding="utf-8", errors="replace")
        cached = ("ORCA TERMINATED NORMALLY" in old_output
                  and bool(ENERGY_RE.search(old_output)) and bool(D4_RE.search(old_output)))
    if not cached:
        input_path.write_text(input_text, encoding="utf-8")
        with output_path.open("w", encoding="utf-8") as output:
            completed = subprocess.run(
                [str(find_orca()), input_path.name], cwd=workdir,
                stdout=output, stderr=subprocess.STDOUT, check=False,
            )
        if completed.returncode:
            raise RuntimeError(f"ORCA failed: {output_path}")
    body = output_path.read_text(encoding="utf-8", errors="replace")
    if "ORCA TERMINATED NORMALLY" not in body:
        raise RuntimeError(f"ORCA did not terminate normally: {output_path}")
    return float(ENERGY_RE.findall(body)[-1]), float(D4_RE.findall(body)[-1])


def main() -> None:
    water, co2 = fixed_geometry()
    combined = water + co2
    rows = []
    evidence = ["ORCA 7.0.0 Boys--Bernardi counterpoise comparison",
                f"Fixed geometry: T-shaped, water O--CO2 C R={R_A} A.",
                "All jobs: B3LYP D4 TightSCF SP; only the basis set changes.",
                "Ghost symbol ':' keeps basis functions but removes that atom's nucleus/electrons.", ""]
    for basis in BASIS_SETS:
        print(f"Computing {basis} ...", flush=True)
        jobs = {
            "complex": (combined, frozenset()),
            "water_own": (water, frozenset()),
            "co2_own": (co2, frozenset()),
            "water_ghost_co2": (combined, frozenset(range(3, 6))),
            "co2_ghost_water": (combined, frozenset(range(0, 3))),
        }
        energies = {}
        d4_terms = {}
        for job, (atoms, ghosts) in jobs.items():
            print(f"  {job}", flush=True)
            energies[job], d4_terms[job] = calculate(basis, job, atoms, ghosts)
            evidence.extend((f"[{basis} / {job}]",
                             f"Dispersion correction {d4_terms[job]:.9f}",
                             f"FINAL SINGLE POINT ENERGY {energies[job]:.12f}",
                             "ORCA TERMINATED NORMALLY", ""))
        raw = energies["complex"] - energies["water_own"] - energies["co2_own"]
        cp = energies["complex"] - energies["water_ghost_co2"] - energies["co2_ghost_water"]
        rows.append((basis, *[energies[j] for j in jobs], raw, cp, cp - raw))
        print(f"  raw={raw * HARTREE_TO_KJ_MOL:.3f}, CP={cp * HARTREE_TO_KJ_MOL:.3f} kJ/mol")

    with (RESULTS / "bsse_basis.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("basis", "E_complex_Eh", "E_water_own_Eh", "E_co2_own_Eh",
                         "E_water_ghost_co2_Eh", "E_co2_ghost_water_Eh",
                         "uncorrected_kJ_mol", "CP_corrected_kJ_mol", "BSSE_shift_kJ_mol"))
        for basis, *values in rows:
            energies = values[:5]
            raw, cp, shift = values[5:]
            writer.writerow((basis, *[f"{value:.12f}" for value in energies],
                             f"{raw * HARTREE_TO_KJ_MOL:.3f}",
                             f"{cp * HARTREE_TO_KJ_MOL:.3f}",
                             f"{shift * HARTREE_TO_KJ_MOL:.3f}"))
    (RESULTS / "bsse_basis_output_excerpts.txt").write_text("\n".join(evidence), encoding="utf-8")


if __name__ == "__main__":
    main()
