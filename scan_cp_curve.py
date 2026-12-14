"""Counterpoise-corrected T-shaped H2O--CO2 distance curve at def2-TZVPD."""

from __future__ import annotations

import csv
import re
from pathlib import Path

from compare_bsse_basis import RESULTS, RUNS, calculate, fixed_geometry
from run import HARTREE_TO_KJ_MOL


BASIS = "def2-TZVPD"
DISTANCES_A = (2.0, 2.2, 2.4, 2.7, 2.8, 2.9, 3.2, 4.0, 8.0)
ENERGY_RE = re.compile(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", re.M)


def main() -> None:
    water, co2_at_2p7 = fixed_geometry()
    water_e, _ = calculate(BASIS, "water_own", water)
    co2_e, _ = calculate(BASIS, "co2_own", co2_at_2p7)
    rows = []
    job_names = ["water_own", "co2_own"]

    for distance in DISTANCES_A:
        co2 = [(s, x, y, z + distance - 2.7) for s, x, y, z in co2_at_2p7]
        atoms = water + co2
        prefix = f"r_{distance:g}".replace(".", "p")
        complex_job = f"{prefix}_complex"
        water_ghost_job = f"{prefix}_water_ghost_co2"
        co2_ghost_job = f"{prefix}_co2_ghost_water"
        print(f"Computing CP curve at R={distance:g} A ...", flush=True)
        complex_e, _ = calculate(BASIS, complex_job, atoms)
        water_ghost_e, _ = calculate(BASIS, water_ghost_job, atoms, frozenset(range(3, 6)))
        co2_ghost_e, _ = calculate(BASIS, co2_ghost_job, atoms, frozenset(range(0, 3)))
        job_names.extend((complex_job, water_ghost_job, co2_ghost_job))
        raw = (complex_e - water_e - co2_e) * HARTREE_TO_KJ_MOL
        corrected = (complex_e - water_ghost_e - co2_ghost_e) * HARTREE_TO_KJ_MOL
        rows.append((distance, complex_e, water_ghost_e, co2_ghost_e, raw, corrected,
                     corrected - raw))

    with (RESULTS / "cp_curve.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("water_O_to_CO2_C_A", "basis", "E_complex_Eh",
                         "E_water_ghost_co2_Eh", "E_co2_ghost_water_Eh",
                         "uncorrected_kJ_mol", "CP_corrected_kJ_mol", "BSSE_shift_kJ_mol"))
        for distance, complex_e, water_ghost_e, co2_ghost_e, raw, corrected, shift in rows:
            writer.writerow((f"{distance:g}", BASIS, f"{complex_e:.12f}",
                             f"{water_ghost_e:.12f}", f"{co2_ghost_e:.12f}",
                             f"{raw:.3f}", f"{corrected:.3f}", f"{shift:.3f}"))

    evidence = ["ORCA 7.0.0 T-shaped counterpoise distance scan",
                f"Method: B3LYP D4 {BASIS} TightSCF SP; water and CO2 internally rigid.",
                "R = water O to CO2 C distance in Angstrom.",
                "Ghost atoms retain basis functions but have no nuclei or electrons.", ""]
    for name in job_names:
        path = RUNS / BASIS / name / f"{name}.out"
        body = path.read_text(encoding="utf-8", errors="replace")
        if "ORCA TERMINATED NORMALLY" not in body:
            raise RuntimeError(f"Incomplete ORCA output: {path}")
        evidence.extend((f"[{name}]", f"FINAL SINGLE POINT ENERGY {ENERGY_RE.findall(body)[-1]}",
                         "ORCA TERMINATED NORMALLY", ""))
    (RESULTS / "cp_curve_output_excerpts.txt").write_text("\n".join(evidence), encoding="utf-8")
    best = min(rows, key=lambda row: row[5])
    print(f"Lowest sampled CP point: R={best[0]:g} A, {best[5]:.3f} kJ/mol")


if __name__ == "__main__":
    main()
