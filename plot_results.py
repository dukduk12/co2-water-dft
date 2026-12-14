"""Plot the association energy calculated by run.py."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


def read_association_energy() -> float:
    with (RESULTS / "energies.csv").open(newline="", encoding="utf-8") as handle:
        rows = dict(csv.reader(handle))
    return float(rows["association_energy_kj_mol"])


def main() -> None:
    delta = read_association_energy()
    fig, ax = plt.subplots(figsize=(6.5, 4.5), layout="constrained")
    ax.bar([0, 1], [0.0, delta], width=0.55, color=["#7D8CA0", "#1976A3"])
    ax.axhline(0, color="#2F3540", linewidth=1)
    ax.set_xticks([0, 1], ["Separate\nH₂O + CO₂", "Optimized\nH₂O···CO₂"])
    ax.set_ylabel("Energy relative to separate molecules (kJ/mol)")
    ax.set_title("Exploratory CO₂–H₂O association energy")
    ax.set_ylim(min(-14.5, delta - 2), 2.5)
    ax.text(1, delta - 0.55, f"{delta:+.3f} kJ/mol", ha="center", va="top")
    ax.spines[["top", "right"]].set_visible(False)
    for extension in ("png", "svg"):
        path = RESULTS / f"association_energy.{extension}"
        fig.savefig(path, dpi=200, bbox_inches="tight")
        print(path)
    plt.close(fig)


if __name__ == "__main__":
    main()
