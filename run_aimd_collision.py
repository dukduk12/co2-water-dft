"""Directed H2O/CO2 collision via velocity-Verlet and fresh ORCA DFT forces.

All atoms move. Each force is an ORCA B3LYP-D4/def2-SVP EnGrad calculation.
The run is NVE (no thermostat). A local checkpoint makes long runs resumable.
"""

from __future__ import annotations

import csv
import json
import re
import subprocess
from pathlib import Path

import numpy as np

from compare_bsse_basis import fixed_geometry
from run import HARTREE_TO_KJ_MOL, find_orca


ROOT = Path(__file__).resolve().parent
WORK = ROOT / "runs" / "aimd_collision"
RESULTS = ROOT / "results"
DT_FS = 0.5
STEPS = 120
START_R_A = 3.2
RELATIVE_SPEED_A_PER_FS = 0.04
METHOD = "B3LYP D4 def2-SVP TightSCF EnGrad"
BOHR_M = 5.29177210903e-11
HARTREE_J = 4.3597447222071e-18
AMU_KG = 1.66053906660e-27
ACCEL_FACTOR = HARTREE_J / BOHR_M / AMU_KG * 1e-20
KINETIC_FACTOR = AMU_KG * 1e10 * 6.02214076e23 / 1000
MASSES = np.array([15.999, 1.008, 1.008, 15.999, 12.011, 15.999])
SYMBOLS = ("O", "H", "H", "O", "C", "O")
ENERGY_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")


def starting_state():
    water, co2_at_2p7 = fixed_geometry()
    atoms = water + [(s, x, y, z + START_R_A - 2.7) for s, x, y, z in co2_at_2p7]
    positions = np.array([[x, y, z] for _, x, y, z in atoms], dtype=float)
    velocities = np.zeros_like(positions)
    water_mass = MASSES[:3].sum()
    co2_mass = MASSES[3:].sum()
    # Relative CO2-minus-water speed is negative; total linear momentum is zero.
    velocities[:3, 2] = RELATIVE_SPEED_A_PER_FS * co2_mass / (water_mass + co2_mass)
    velocities[3:, 2] = -RELATIVE_SPEED_A_PER_FS * water_mass / (water_mass + co2_mass)
    return positions, velocities


def force_at(step: int, positions: np.ndarray):
    directory = WORK / f"step_{step:03d}"
    directory.mkdir(parents=True, exist_ok=True)
    inp = directory / "force.inp"
    out = directory / "force.out"
    engrad = directory / "force.engrad"
    content = "\n".join([
        f"! {METHOD}", "", "* xyz 0 1",
        *(f"{symbol} {x:.12f} {y:.12f} {z:.12f}"
          for symbol, (x, y, z) in zip(SYMBOLS, positions)),
        "*", "",
    ])
    cached = (inp.is_file() and out.is_file() and engrad.is_file()
              and inp.read_text(encoding="utf-8") == content
              and "ORCA TERMINATED NORMALLY" in out.read_text(encoding="utf-8", errors="replace"))
    if not cached:
        inp.write_text(content, encoding="utf-8")
        with out.open("w", encoding="utf-8") as stream:
            completed = subprocess.run([str(find_orca()), inp.name], cwd=directory,
                                       stdout=stream, stderr=subprocess.STDOUT, check=False)
        if completed.returncode:
            raise RuntimeError(f"ORCA failed at step {step}: {out}")
    output = out.read_text(encoding="utf-8", errors="replace")
    if "ORCA TERMINATED NORMALLY" not in output or not ENERGY_RE.search(output):
        raise RuntimeError(f"Incomplete ORCA calculation: {out}")
    lines = engrad.read_text(encoding="utf-8").splitlines()
    marker = lines.index("# The current gradient in Eh/bohr")
    numbers = []
    for line in lines[marker + 1:]:
        if line.strip() and not line.startswith("#"):
            numbers.append(float(line))
            if len(numbers) == 18:
                break
    if len(numbers) != 18:
        raise RuntimeError(f"Incomplete gradient: {engrad}")
    gradient = np.array(numbers).reshape(6, 3)
    if gradient.shape != (6, 3) or not np.isfinite(gradient).all():
        raise RuntimeError(f"Invalid gradient: {engrad}")
    acceleration = -ACCEL_FACTOR * gradient / MASSES[:, None]
    return float(ENERGY_RE.findall(output)[-1]), acceleration


def record(step, positions, velocities, potential):
    kinetic = 0.5 * KINETIC_FACTOR * np.sum(MASSES[:, None] * velocities**2)
    distance = np.linalg.norm(positions[0] - positions[4])
    return {"step": step, "time_fs": step * DT_FS, "positions_A": positions.tolist(),
            "velocities_A_per_fs": velocities.tolist(), "potential_Eh": potential,
            "kinetic_kJ_mol": float(kinetic), "water_O_to_CO2_C_A": float(distance)}


def save_checkpoint(records, acceleration):
    WORK.mkdir(parents=True, exist_ok=True)
    state = {"settings": [DT_FS, START_R_A, RELATIVE_SPEED_A_PER_FS, METHOD],
             "records": records, "last_acceleration_A_per_fs2": acceleration.tolist()}
    path = WORK / "checkpoint.json"
    temporary = WORK / "checkpoint.tmp"
    temporary.write_text(json.dumps(state), encoding="utf-8")
    temporary.replace(path)


def load_or_start():
    checkpoint = WORK / "checkpoint.json"
    settings = [DT_FS, START_R_A, RELATIVE_SPEED_A_PER_FS, METHOD]
    if checkpoint.is_file():
        state = json.loads(checkpoint.read_text(encoding="utf-8"))
        if state["settings"] != settings:
            raise RuntimeError("Existing checkpoint uses different settings. Move it before a new run.")
        records = state["records"]
        return records, np.array(state["last_acceleration_A_per_fs2"])
    positions, velocities = starting_state()
    potential, acceleration = force_at(0, positions)
    records = [record(0, positions, velocities, potential)]
    save_checkpoint(records, acceleration)
    return records, acceleration


def export(records):
    RESULTS.mkdir(exist_ok=True)
    xyz = RESULTS / "aimd_collision.xyz"
    with xyz.open("w", encoding="utf-8") as stream:
        for item in records:
            stream.write(f"6\nstep={item['step']} time_fs={item['time_fs']:.3f} "
                         f"potential_Eh={item['potential_Eh']:.12f}\n")
            for symbol, position in zip(SYMBOLS, item["positions_A"]):
                stream.write(f"{symbol} {position[0]:.9f} {position[1]:.9f} {position[2]:.9f}\n")
    csv_path = RESULTS / "aimd_collision.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("step", "time_fs", "water_O_to_CO2_C_A", "potential_Eh",
                         "potential_change_kJ_mol", "kinetic_kJ_mol", "total_change_kJ_mol"))
        initial_potential = records[0]["potential_Eh"]
        initial_total = initial_potential * HARTREE_TO_KJ_MOL + records[0]["kinetic_kJ_mol"]
        for item in records:
            potential_change = (item["potential_Eh"] - initial_potential) * HARTREE_TO_KJ_MOL
            total_change = (item["potential_Eh"] * HARTREE_TO_KJ_MOL
                            + item["kinetic_kJ_mol"] - initial_total)
            writer.writerow((item["step"], f"{item['time_fs']:.3f}",
                             f"{item['water_O_to_CO2_C_A']:.6f}",
                             f"{item['potential_Eh']:.12f}", f"{potential_change:.3f}",
                             f"{item['kinetic_kJ_mol']:.3f}", f"{total_change:.3f}"))
    print(f"Saved {xyz} and {csv_path}", flush=True)


def main():
    records, acceleration = load_or_start()
    for step in range(len(records), STEPS + 1):
        previous = records[-1]
        positions = np.array(previous["positions_A"])
        velocities = np.array(previous["velocities_A_per_fs"])
        new_positions = positions + velocities * DT_FS + 0.5 * acceleration * DT_FS**2
        potential, new_acceleration = force_at(step, new_positions)
        new_velocities = velocities + 0.5 * (acceleration + new_acceleration) * DT_FS
        records.append(record(step, new_positions, new_velocities, potential))
        acceleration = new_acceleration
        save_checkpoint(records, acceleration)
        print(f"step {step:3d}/{STEPS}  t={step * DT_FS:5.1f} fs  "
              f"R={records[-1]['water_O_to_CO2_C_A']:.3f} A", flush=True)
    export(records)


if __name__ == "__main__":
    main()
