"""Animate the sampled T-shaped approach; this is not molecular dynamics."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
with (RESULTS / "cp_curve.csv").open(encoding="utf-8", newline="") as handle:
    rows = list(csv.DictReader(handle))
distances = [float(row["water_O_to_CO2_C_A"]) for row in rows]
energies = [float(row["CP_corrected_kJ_mol"]) for row in rows]
order = list(range(len(rows) - 1, -1, -1)) + list(range(1, len(rows)))

fig, (molecule_ax, energy_ax) = plt.subplots(
    2, 1, figsize=(9, 6), gridspec_kw={"height_ratios": [1, 1.1]},
)
fig.subplots_adjust(left=0.09, right=0.98, top=0.86, bottom=0.16, hspace=0.18)
fig.suptitle("T-shaped H₂O···CO₂ approach: separate static calculations", fontsize=15)

# The schematic projects the actual fixed monomer coordinates onto the approach plane.
# Horizontal = z (water O to CO2 C); vertical = the CO2 bond axis.
molecule_ax.set(xlim=(-1.2, 8.8), ylim=(-1.8, 1.8))
molecule_ax.set_aspect("equal", adjustable="box")
molecule_ax.axis("off")
water_h_x = -0.60149459
water_h_y = 0.75714794
molecule_ax.plot([0, water_h_x], [0, water_h_y], color="#777777", linewidth=3)
molecule_ax.plot([0, water_h_x], [0, -water_h_y], color="#777777", linewidth=3)
molecule_ax.scatter([0], [0], s=460, color="#d95847", edgecolor="white", zorder=3)
molecule_ax.scatter([water_h_x, water_h_x], [water_h_y, -water_h_y],
                    s=260, color="#f2f2ef", edgecolor="#888888", zorder=3)
molecule_ax.text(-0.35, 1.42, "H₂O fixed", ha="left", fontsize=12)
co2_bond, = molecule_ax.plot([], [], color="#777777", linewidth=3)
co2_oxygen = molecule_ax.scatter([], [], s=460, color="#d95847", edgecolor="white", zorder=3)
co2_carbon = molecule_ax.scatter([], [], s=380, color="#555d63", edgecolor="white", zorder=4)
distance_text = molecule_ax.text(3.5, -1.55, "", fontsize=12, ha="center")

energy_ax.plot(distances, energies, "o-", color="#28758e", linewidth=2, markersize=5)
energy_ax.axhline(0, color="#777777", linewidth=1, linestyle="--")
energy_ax.set(xlim=(1.8, 8.2), xlabel="Water O to CO₂ C distance, R (Å)",
              ylabel="CP-corrected interaction energy (kJ/mol)")
energy_ax.grid(alpha=0.18)
marker, = energy_ax.plot([], [], "o", markersize=12, color="#d17a45", zorder=4)
energy_text = energy_ax.text(0.98, 0.95, "", transform=energy_ax.transAxes,
                             ha="right", va="top", fontsize=11,
                             bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "alpha": 0.85})
fig.text(0.5, 0.035, "Frames are independent ORCA single points, not a real-time collision or molecular dynamics.",
         ha="center", fontsize=9, color="#555555")


def update(index: int):
    r = distances[index]
    energy = energies[index]
    bond_half_length = 1.16327808
    co2_bond.set_data([r, r], [-bond_half_length, bond_half_length])
    co2_oxygen.set_offsets([(r, -bond_half_length), (r, bond_half_length)])
    co2_carbon.set_offsets([(r, 0)])
    marker.set_data([r], [energy])
    distance_text.set_text(f"R = {r:g} Å")
    energy_text.set_text(f"R = {r:g} Å\nV_CP = {energy:+.3f} kJ/mol")
    return co2_bond, co2_oxygen, co2_carbon, marker, distance_text, energy_text


animation = FuncAnimation(fig, update, frames=order, interval=500, blit=False, repeat=True)
gif_path = RESULTS / "approach_static_scan.gif"
animation.save(gif_path, writer=PillowWriter(fps=2), dpi=90)
print(gif_path)

try:
    import imageio_ffmpeg

    plt.rcParams["animation.ffmpeg_path"] = imageio_ffmpeg.get_ffmpeg_exe()
    mp4_path = RESULTS / "approach_static_scan.mp4"
    animation.save(mp4_path, writer=FFMpegWriter(fps=2, bitrate=1800), dpi=120)
    print(mp4_path)
except ImportError:
    print("MP4 skipped: install imageio-ffmpeg with requirements-animation.txt")

plt.close(fig)
