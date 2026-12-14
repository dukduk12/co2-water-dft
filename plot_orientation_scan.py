"""Plot the two fixed-orientation H2O--CO2 approach curves."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
with (RESULTS / "orientation_scan.csv").open(encoding="utf-8", newline="") as handle:
    rows = list(csv.DictReader(handle))

series = {
    key: [row for row in rows if row["orientation"] == key]
    for key in ("end_on", "t_shaped")
}
styles = {
    "end_on": ("End-on: CO₂ O faces water O", "#26738d"),
    "t_shaped": ("T-shaped: CO₂ C faces water O", "#ca6b36"),
}
fig, (full_ax, well_ax) = plt.subplots(
    2, 1, figsize=(9, 7.5), sharex=True,
    gridspec_kw={"height_ratios": [1, 1.3]}, constrained_layout=True,
)
for key, data in series.items():
    label, color = styles[key]
    x = [float(row["water_O_to_CO2_C_A"]) for row in data]
    y = [float(row["interaction_kJ_mol"]) for row in data]
    for ax in (full_ax, well_ax):
        ax.plot(x, y, "o-", color=color, label=label, linewidth=2, markersize=4)

for ax in (full_ax, well_ax):
    ax.axhline(0, color="#777777", linestyle="--", linewidth=1)
    ax.grid(alpha=0.18)
    ax.set_ylabel("Interaction energy (kJ/mol)")
full_ax.set_title("Full energy range")
full_ax.legend(frameon=False, loc="upper right")
well_ax.set_title("Attractive region (expanded scale)")
well_ax.set_ylim(-26, 30)
well_ax.set_xlabel("Water O to CO₂ C distance, R (Å)")

t_min = min(series["t_shaped"], key=lambda row: float(row["interaction_kJ_mol"]))
min_r = float(t_min["water_O_to_CO2_C_A"])
min_e = float(t_min["interaction_kJ_mol"])
well_ax.scatter([min_r], [min_e], color="#a64224", s=85, zorder=4)
well_ax.annotate(
    f"Lowest sampled T-shaped point: {min_r:g} Å, {min_e:.1f} kJ/mol",
    (min_r, min_e), xytext=(3.35, -23.5), textcoords="data",
    arrowprops={"arrowstyle": "->", "color": "#555555"},
)
fig.suptitle("H₂O···CO₂: orientation changes the energy curve", fontsize=16)
for extension in ("png", "svg"):
    path = RESULTS / f"orientation_scan.{extension}"
    fig.savefig(path, dpi=180)
    print(path)
