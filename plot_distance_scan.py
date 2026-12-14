"""Plot the rigid ORCA H2O--CO2 distance scan saved in CSV."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
with (RESULTS / "distance_scan.csv").open(encoding="utf-8", newline="") as handle:
    rows = list(csv.DictReader(handle))

distance = [float(row["water_O_to_near_CO2_O_A"]) for row in rows]
interaction = [float(row["interaction_kJ_mol"]) for row in rows]
best = min(range(len(rows)), key=lambda i: interaction[i])

fig, (repulsion_ax, well_ax) = plt.subplots(
    2, 1, figsize=(8.5, 7), sharex=True,
    gridspec_kw={"height_ratios": [1, 1.3]}, constrained_layout=True,
)
for ax in (repulsion_ax, well_ax):
    ax.plot(distance, interaction, "o-", color="#256f85", linewidth=2, markersize=5)
    ax.axhline(0, color="#777777", linewidth=1, linestyle="--")
    ax.grid(alpha=0.18)
repulsion_ax.set_ylim(-5, 165)
repulsion_ax.set_ylabel("Energy (kJ/mol)")
repulsion_ax.set_title("Short-range repulsion")
well_ax.set_ylim(-16, 6)
well_ax.set_ylabel("Energy (kJ/mol)")
well_ax.set_xlabel("Water O to nearest CO₂ O distance, R (Å)")
well_ax.set_title("Attractive region (expanded scale)")
well_ax.scatter([distance[best]], [interaction[best]], color="#d16b36", s=80, zorder=3)
well_ax.annotate(
    f"Lowest sampled point: {distance[best]:.1f} Å, {interaction[best]:.1f} kJ/mol",
    (distance[best], interaction[best]),
    xytext=(3.55, -13.4), textcoords="data",
    arrowprops={"arrowstyle": "->", "color": "#555555"},
)
fig.suptitle("H₂O···CO₂ fixed-orientation distance scan", fontsize=16)
for extension in ("png", "svg"):
    path = RESULTS / f"distance_scan.{extension}"
    fig.savefig(path, dpi=180)
    print(path)
