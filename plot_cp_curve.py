"""Plot the CP-corrected T-shaped approach and earlier uncorrected curves."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt


RESULTS = Path(__file__).resolve().parent / "results"
with (RESULTS / "cp_curve.csv").open(encoding="utf-8", newline="") as handle:
    rows = list(csv.DictReader(handle))
with (RESULTS / "orientation_scan.csv").open(encoding="utf-8", newline="") as handle:
    old_rows = [row for row in csv.DictReader(handle) if row["orientation"] == "t_shaped"]

distances = [float(row["water_O_to_CO2_C_A"]) for row in rows]
raw = [float(row["uncorrected_kJ_mol"]) for row in rows]
corrected = [float(row["CP_corrected_kJ_mol"]) for row in rows]
old_distances = [float(row["water_O_to_CO2_C_A"]) for row in old_rows]
old_energies = [float(row["interaction_kJ_mol"]) for row in old_rows]
best = min(range(len(rows)), key=lambda i: corrected[i])

fig, (full_ax, well_ax) = plt.subplots(
    2, 1, figsize=(8.8, 7.2), sharex=True,
    gridspec_kw={"height_ratios": [1, 1.25]}, constrained_layout=True,
)
for ax in (full_ax, well_ax):
    ax.plot(old_distances, old_energies, "o--", color="#89979d", linewidth=1.4,
            markersize=3, label="def2-SVP, no CP")
    ax.plot(distances, raw, "o-", color="#28758e", linewidth=2,
            markersize=4, label="def2-TZVPD, no CP")
    ax.plot(distances, corrected, "o-", color="#d17a45", linewidth=2.2,
            markersize=5, label="def2-TZVPD, CP corrected")
    ax.axhline(0, color="#777777", linewidth=1, linestyle=":")
    ax.grid(alpha=0.18)
    ax.set_ylabel("Interaction energy (kJ/mol)")

full_ax.set_title("Full energy range")
full_ax.legend(frameon=False, loc="upper right")
well_ax.set_title("Energy well (expanded scale)")
well_ax.set_ylim(-25, 8)
well_ax.set_xlabel("Water O to CO₂ C distance, R (Å)")
well_ax.scatter([distances[best]], [corrected[best]], s=85, color="#a54b28", zorder=4)
well_ax.annotate(
    f"Lowest sampled CP point: {distances[best]:g} Å, {corrected[best]:.2f} kJ/mol",
    (distances[best], corrected[best]), xytext=(3.25, -22.5), textcoords="data",
    arrowprops={"arrowstyle": "->", "color": "#555555"},
)
fig.suptitle("T-shaped H₂O···CO₂: basis and CP correction reshape the well", fontsize=15)
for extension in ("png", "svg"):
    path = RESULTS / f"cp_curve.{extension}"
    fig.savefig(path, dpi=180)
    print(path)
