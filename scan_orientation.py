"""Compare end-on and T-shaped rigid H2O--CO2 approach curves in ORCA."""

from __future__ import annotations

import csv
import re
import subprocess
from pathlib import Path

from run import HARTREE_TO_KJ_MOL, find_orca
from scan_distance import read_xyz


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
RUNS = ROOT / "runs" / "orientation_scan"
DISTANCES_A = (2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.2, 4.5, 5.0, 6.0, 8.0)
T_EXTRA_DISTANCES_A = (2.0, 2.2, 2.4, 2.5, 2.65, 2.7, 2.75)
METHOD = "! B3LYP D4 def2-SVP TightSCF SP"
ENERGY_RE = re.compile(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", re.M)
D4_RE = re.compile(r"^Dispersion correction\s+(-?\d+\.\d+)", re.M)


def single_point(name: str, atoms: list[tuple[str, float, float, float]]):
    workdir = RUNS / name
    workdir.mkdir(parents=True, exist_ok=True)
    input_path = workdir / f"{name}.inp"
    lines = [METHOD, "", "* xyz 0 1"]
    lines.extend(f"{s:<2} {x: .12f} {y: .12f} {z: .12f}" for s, x, y, z in atoms)
    input_text = "\n".join([*lines, "*", ""])
    output_path = workdir / f"{name}.out"
    cached = input_path.is_file() and output_path.is_file() and input_path.read_text(encoding="utf-8") == input_text
    if cached:
        old_output = output_path.read_text(encoding="utf-8", errors="replace")
        cached = ("ORCA TERMINATED NORMALLY" in old_output
                  and bool(ENERGY_RE.search(old_output)) and bool(D4_RE.search(old_output)))
    if not cached:
        input_path.write_text(input_text, encoding="utf-8")
        with output_path.open("w", encoding="utf-8") as output:
            completed = subprocess.run(
                [str(find_orca()), input_path.name],
                cwd=workdir,
                stdout=output,
                stderr=subprocess.STDOUT,
                check=False,
            )
        if completed.returncode:
            raise RuntimeError(f"ORCA failed: {output_path}")
    body = output_path.read_text(encoding="utf-8", errors="replace")
    energies = ENERGY_RE.findall(body)
    dispersions = D4_RE.findall(body)
    if "ORCA TERMINATED NORMALLY" not in body or not energies or not dispersions:
        raise RuntimeError(f"ORCA did not finish correctly: {output_path}")
    return float(energies[-1]), float(dispersions[-1])


def main() -> None:
    water_raw = read_xyz(RESULTS / "water_opt.xyz")
    co2_raw = read_xyz(RESULTS / "co2_opt.xyz")
    if [a[0] for a in water_raw] != ["O", "H", "H"] or [a[0] for a in co2_raw] != ["O", "C", "O"]:
        raise ValueError("Unexpected atom order in monomer XYZ files")

    # Water O at origin. Rotate water 180 degrees so its H atoms point away from CO2.
    water = [(s, x - water_raw[0][1], y - water_raw[0][2], -(z - water_raw[0][3]))
             for s, x, y, z in water_raw]
    # Center CO2 on C and use its optimized C--O length.
    co2_centered = [(s, x - co2_raw[1][1], y - co2_raw[1][2], z - co2_raw[1][3])
                    for s, x, y, z in co2_raw]

    print("Computing isolated-monomer references ...", flush=True)
    water_e, water_d4 = single_point("water_ref", water)
    co2_e, co2_d4 = single_point("co2_ref", co2_centered)
    job_names = ["water_ref", "co2_ref"]
    rows = []
    for orientation in ("end_on", "t_shaped"):
        distances = DISTANCES_A if orientation == "end_on" else tuple(sorted((*T_EXTRA_DISTANCES_A, *DISTANCES_A)))
        for distance in distances:
            # Both curves use the SAME R = water O to CO2 C distance.
            if orientation == "end_on":
                co2 = [(s, x, y, z + distance) for s, x, y, z in co2_centered]
            else:
                co2 = [(s, z, y, distance) for s, x, y, z in co2_centered]
            distance_text = f"{distance:g}"
            name = f"{orientation}_r_{distance_text}".replace(".", "p")
            job_names.append(name)
            print(f"Computing {orientation}, R={distance_text} A ...", flush=True)
            energy, d4 = single_point(name, water + co2)
            delta = energy - water_e - co2_e
            d4_delta = d4 - water_d4 - co2_d4
            rows.append((orientation, distance, energy, delta, delta * HARTREE_TO_KJ_MOL,
                         d4_delta * HARTREE_TO_KJ_MOL))

    with (RESULTS / "orientation_scan_references.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("system", "energy_Eh", "D4_correction_Eh"))
        writer.writerow(("water", f"{water_e:.12f}", f"{water_d4:.9f}"))
        writer.writerow(("co2", f"{co2_e:.12f}", f"{co2_d4:.9f}"))
    with (RESULTS / "orientation_scan.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("orientation", "water_O_to_CO2_C_A", "complex_energy_Eh",
                         "interaction_Eh", "interaction_kJ_mol", "D4_difference_kJ_mol"))
        for orientation, distance, energy, delta, kj, d4_kj in rows:
            writer.writerow((orientation, f"{distance:g}", f"{energy:.12f}",
                             f"{delta:.12f}", f"{kj:.3f}", f"{d4_kj:.3f}"))
    excerpts = ["ORCA 7.0.0 local single-point output excerpts",
                "Source: runs/orientation_scan/<job>/<job>.out; raw files excluded from Git.",
                f"All jobs used {METHOD} and terminated normally.", ""]
    for name in job_names:
        body = (RUNS / name / f"{name}.out").read_text(encoding="utf-8", errors="replace")
        excerpts.extend((f"[{name}]",
                         f"Dispersion correction {D4_RE.findall(body)[-1]}",
                         f"FINAL SINGLE POINT ENERGY {ENERGY_RE.findall(body)[-1]}",
                         "ORCA TERMINATED NORMALLY", ""))
    (RESULTS / "orientation_scan_output_excerpts.txt").write_text("\n".join(excerpts), encoding="utf-8")
    for orientation in ("end_on", "t_shaped"):
        best = min((row for row in rows if row[0] == orientation), key=lambda row: row[4])
        print(f"{orientation}: lowest sampled R={best[1]:g} A, {best[4]:.3f} kJ/mol")


if __name__ == "__main__":
    main()
