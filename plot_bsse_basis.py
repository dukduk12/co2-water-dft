"""Visualize fixed-geometry interaction energies before and after CP correction."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt


RESULTS = Path(__file__).resolve().parent / "results"
with (RESULTS / "bsse_basis.csv").open(encoding="utf-8", newline="") as handle:
    rows = list(csv.DictReader(handle))

bases = [row["basis"] for row in rows]
raw = [float(row["uncorrected_kJ_mol"]) for row in rows]
corrected = [float(row["CP_corrected_kJ_mol"]) for row in rows]
shifts = [float(row["BSSE_shift_kJ_mol"]) for row in rows]
x = list(range(len(bases)))

fig, (energy_ax, shift_ax) = plt.subplots(
    1, 2, figsize=(10.5, 4.8), gridspec_kw={"width_ratios": [1.5, 1]},
    constrained_layout=True,
)
width = 0.35
raw_bars = energy_ax.bar([i - width / 2 for i in x], raw, width, label="Before CP", color="#28758e")
cp_bars = energy_ax.bar([i + width / 2 for i in x], corrected, width, label="After CP", color="#d17a45")
energy_ax.axhline(0, color="#666666", linewidth=1)
energy_ax.set_ylim(-24, 1)
energy_ax.set_xticks(x, bases)
energy_ax.set_ylabel("Interaction energy (kJ/mol)")
energy_ax.set_title("Same T-shaped geometry, R = 2.70 Å")
energy_ax.legend(frameon=False, loc="lower right")
energy_ax.grid(axis="y", alpha=0.17)
energy_ax.set_axisbelow(True)
for bar in (*raw_bars, *cp_bars):
    energy_ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() - 0.5,
                   f"{bar.get_height():.2f}", ha="center", va="top", fontsize=9, color="#333333")

shift_ax.bar(x, shifts, color="#82949b", width=0.55)
shift_ax.set_xticks(x, bases)
shift_ax.set_ylabel("CP shift (kJ/mol)")
shift_ax.set_title("Estimated BSSE")
shift_ax.set_ylim(0, 9.5)
shift_ax.grid(axis="y", alpha=0.17)
shift_ax.set_axisbelow(True)
for i, value in enumerate(shifts):
    shift_ax.text(i, value + 0.18, f"+{value:.2f}", ha="center", va="bottom", fontsize=9)

fig.suptitle("How basis size and counterpoise change the T-shaped H₂O···CO₂ energy", fontsize=14)
for extension in ("png", "svg"):
    path = RESULTS / f"bsse_basis.{extension}"
    fig.savefig(path, dpi=180)
    print(path)
