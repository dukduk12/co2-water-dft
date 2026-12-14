"""Render the actual ORCA-force molecular-dynamics trajectory, not a distance scan."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
with (RESULTS / "aimd_collision.csv").open(encoding="utf-8", newline="") as stream:
    rows = list(csv.DictReader(stream))


def read_xyz(path: Path):
    frames = []
    lines = path.read_text(encoding="utf-8").splitlines()
    for offset in range(0, len(lines), 8):
        if int(lines[offset]) != 6:
            raise ValueError(f"Expected six atoms at line {offset + 1}")
        frames.append(np.array([[float(x) for x in lines[offset + i].split()[1:4]]
                                for i in range(2, 8)]))
    return np.array(frames)


frames = read_xyz(RESULTS / "aimd_collision.xyz")
if len(frames) != len(rows):
    raise ValueError("Trajectory and CSV have different frame counts")
times = np.array([float(row["time_fs"]) for row in rows])
distances = np.array([float(row["water_O_to_CO2_C_A"]) for row in rows])
potential = np.array([float(row["potential_change_kJ_mol"]) for row in rows])
total = np.array([float(row["total_change_kJ_mol"]) for row in rows])
nearest = int(np.argmin(distances))

fig = plt.figure(figsize=(10.5, 6.2))
grid = fig.add_gridspec(2, 2, width_ratios=[1.1, 1], left=0.08, right=0.96,
                        top=0.86, bottom=0.13, wspace=0.28, hspace=0.4)
mol_ax = fig.add_subplot(grid[:, 0])
distance_ax = fig.add_subplot(grid[0, 1])
energy_ax = fig.add_subplot(grid[1, 1])
fig.suptitle("H₂O + CO₂: DFT-force molecular-dynamics collision", fontsize=15)
fig.text(0.5, 0.035, "ORCA B3LYP-D4/def2-SVP forces; velocity-Verlet, 0.5 fs/step; NVE; x–z projection",
         ha="center", fontsize=9, color="#555555")

all_x = frames[:, :, 0]
all_z = frames[:, :, 2]
mol_ax.set(xlim=(all_x.min() - 0.8, all_x.max() + 0.8),
           ylim=(all_z.min() - 0.8, all_z.max() + 0.8),
           xlabel="x (Å)", ylabel="z, approach axis (Å)")
mol_ax.set_aspect("equal", adjustable="box")
mol_ax.grid(alpha=0.12)
mol_ax.set_title("Atoms move under calculated forces")
bond_pairs = ((0, 1), (0, 2), (3, 4), (4, 5))
bonds = [mol_ax.plot([], [], color="#777777", linewidth=3, zorder=1)[0]
         for _ in bond_pairs]
oxygen = mol_ax.scatter([], [], s=300, color="#d95847", edgecolor="white", zorder=3)
hydrogen = mol_ax.scatter([], [], s=160, color="#f2f2ef", edgecolor="#888888", zorder=3)
carbon = mol_ax.scatter([], [], s=250, color="#555d63", edgecolor="white", zorder=4)
label = mol_ax.text(0.03, 0.97, "", transform=mol_ax.transAxes, va="top", fontsize=11,
                    bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "alpha": 0.9})

distance_ax.plot(times, distances, color="#28758e", linewidth=2)
distance_ax.scatter([times[nearest]], [distances[nearest]], color="#a54b28", s=40, zorder=3)
distance_ax.set(xlim=(times[0], times[-1]), xlabel="Physical time (fs)",
                ylabel="Water O–CO₂ C (Å)", title="Separation over time")
distance_ax.grid(alpha=0.2)
distance_marker, = distance_ax.plot([], [], "o", color="#d17a45", markersize=10)

energy_ax.plot(times, potential, color="#527a50", linewidth=2, label="Potential change")
energy_ax.plot(times, total, color="#777777", linewidth=1.4, linestyle="--",
               label="Total-energy drift")
energy_ax.set(xlim=(times[0], times[-1]), xlabel="Physical time (fs)",
              ylabel="Change from start (kJ/mol)", title="Energy during MD")
energy_ax.grid(alpha=0.2)
energy_ax.legend(frameon=False, fontsize=8)
energy_marker, = energy_ax.plot([], [], "o", color="#d17a45", markersize=9)


def update(index):
    points = frames[index]
    for bond, (i, j) in zip(bonds, bond_pairs):
        bond.set_data(points[[i, j], 0], points[[i, j], 2])
    oxygen.set_offsets(points[[0, 3, 5]][:, [0, 2]])
    hydrogen.set_offsets(points[[1, 2]][:, [0, 2]])
    carbon.set_offsets(points[[4]][:, [0, 2]])
    distance_marker.set_data([times[index]], [distances[index]])
    energy_marker.set_data([times[index]], [potential[index]])
    label.set_text(f"t = {times[index]:.1f} fs\nR = {distances[index]:.2f} Å")
    return (*bonds, oxygen, hydrogen, carbon, distance_marker, energy_marker, label)


update(nearest)
fig.savefig(RESULTS / "aimd_collision_plot.png", dpi=170)
animation = FuncAnimation(fig, update, frames=range(len(frames)), interval=100, blit=False)
animation.save(RESULTS / "aimd_collision.gif", writer=PillowWriter(fps=10), dpi=85)
print(RESULTS / "aimd_collision.gif")

import imageio_ffmpeg

plt.rcParams["animation.ffmpeg_path"] = imageio_ffmpeg.get_ffmpeg_exe()
animation.save(RESULTS / "aimd_collision.mp4", writer=FFMpegWriter(fps=10, bitrate=1800), dpi=115)
print(RESULTS / "aimd_collision.mp4")
plt.close(fig)
