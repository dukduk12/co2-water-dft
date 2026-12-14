"""Rigid H2O--CO2 distance scan with ORCA single-point DFT-D4 energies."""

from __future__ import annotations

import csv
import re
import subprocess
from pathlib import Path

from run import HARTREE_TO_KJ_MOL, find_orca


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
RUNS = ROOT / "runs" / "distance_scan"
DISTANCES_A = (2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.5, 4.0, 5.0, 6.0, 8.0)
METHOD = "! B3LYP D4 def2-SVP TightSCF SP"
ENERGY_RE = re.compile(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", re.M)
D4_RE = re.compile(r"^Dispersion correction\s+(-?\d+\.\d+)", re.M)


def read_xyz(path: Path) -> list[tuple[str, float, float, float]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    count = int(lines[0])
    atoms = []
    for line in lines[2 : 2 + count]:
        symbol, x, y, z = line.split()
        atoms.append((symbol, float(x), float(y), float(z)))
    if len(atoms) != count:
        raise ValueError(f"Bad XYZ atom count in {path}")
    return atoms


def shift_z(atoms: list[tuple[str, float, float, float]], dz: float):
    return [(s, x, y, z + dz) for s, x, y, z in atoms]


def single_point(name: str, atoms: list[tuple[str, float, float, float]]):
    workdir = RUNS / name
    workdir.mkdir(parents=True, exist_ok=True)
    input_path = workdir / f"{name}.inp"
    lines = [METHOD, "", "* xyz 0 1"]
    lines.extend(f"{s:<2} {x: .12f} {y: .12f} {z: .12f}" for s, x, y, z in atoms)
    input_path.write_text("\n".join([*lines, "*", ""]), encoding="utf-8")
    output_path = workdir / f"{name}.out"
    with output_path.open("w", encoding="utf-8") as output:
        completed = subprocess.run(
            [str(find_orca()), input_path.name],
            cwd=workdir,
            stdout=output,
            stderr=subprocess.STDOUT,
            check=False,
        )
    body = output_path.read_text(encoding="utf-8", errors="replace")
    energies = ENERGY_RE.findall(body)
    dispersions = D4_RE.findall(body)
    if completed.returncode or "ORCA TERMINATED NORMALLY" not in body or not energies or not dispersions:
        raise RuntimeError(f"ORCA did not finish correctly: {output_path}")
    return float(energies[-1]), float(dispersions[-1])


def main() -> None:
    water = read_xyz(RESULTS / "water_opt.xyz")
    co2 = read_xyz(RESULTS / "co2_opt.xyz")
    if [a[0] for a in water] != ["O", "H", "H"] or [a[0] for a in co2] != ["O", "C", "O"]:
        raise ValueError("Unexpected atom order in monomer XYZ files")

    # Water O is at z=0; the near CO2 O is at z=R. All internal coordinates stay fixed.
    water = shift_z(water, -water[0][3])
    co2 = shift_z(co2, -co2[0][3])
    print("Computing isolated-monomer reference energies ...", flush=True)
    water_e, water_d4 = single_point("water_ref", water)
    co2_e, co2_d4 = single_point("co2_ref", co2)
    rows = []
    for distance in DISTANCES_A:
        name = f"r_{distance:.1f}".replace(".", "p")
        print(f"Computing R = {distance:.1f} A ...", flush=True)
        energy, d4 = single_point(name, water + shift_z(co2, distance))
        delta = energy - water_e - co2_e
        d4_delta = d4 - water_d4 - co2_d4
        rows.append((distance, energy, delta, delta * HARTREE_TO_KJ_MOL, d4_delta * HARTREE_TO_KJ_MOL))

    RESULTS.mkdir(exist_ok=True)
    with (RESULTS / "distance_scan_references.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("system", "energy_Eh", "D4_correction_Eh"))
        writer.writerow(("water", f"{water_e:.12f}", f"{water_d4:.9f}"))
        writer.writerow(("co2", f"{co2_e:.12f}", f"{co2_d4:.9f}"))
    with (RESULTS / "distance_scan.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("water_O_to_near_CO2_O_A", "complex_energy_Eh", "interaction_Eh", "interaction_kJ_mol", "D4_difference_kJ_mol"))
        for distance, energy, delta, kj, d4_kj in rows:
            writer.writerow((f"{distance:.1f}", f"{energy:.12f}", f"{delta:.12f}", f"{kj:.3f}", f"{d4_kj:.3f}"))

    best = min(rows, key=lambda row: row[3])
    print(f"Lowest sampled point: R={best[0]:.1f} A, {best[3]:.3f} kJ/mol")
    print(f"Saved {RESULTS / 'distance_scan.csv'}")


if __name__ == "__main__":
    main()
