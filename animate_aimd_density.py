"""Make an x-z electron-density movie from selected ORCA MD snapshots.

Each displayed frame is a fresh DFT density calculation at an existing MD
geometry. The sparse frames are not interpolated or a real-time electron movie.
"""

from __future__ import annotations

import concurrent.futures
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter

from run import find_orca


ROOT = Path(__file__).resolve().parent
TRAJECTORY = ROOT / "results" / "aimd_collision.xyz"
WORK = ROOT / "runs" / "aimd_collision" / "density_frames"
RESULTS = ROOT / "results"
STEPS = (0, 10, 20, 30, 40, 50, 60, 70, 80, 86, 90, 100, 110, 120)
BOHR_TO_ANGSTROM = 0.529177210903
SYMBOLS = ("O", "H", "H", "O", "C", "O")
TRUE_BONDS = ((0, 1), (0, 2), (3, 4), (4, 5))


def read_trajectory():
    lines = TRAJECTORY.read_text(encoding="utf-8").splitlines()
    frames = []
    for offset in range(0, len(lines), 8):
        if int(lines[offset]) != 6:
            raise ValueError(f"Unexpected XYZ frame at line {offset + 1}")
        atoms = [line.split() for line in lines[offset + 2:offset + 8]]
        if tuple(atom[0] for atom in atoms) != SYMBOLS:
            raise ValueError(f"Unexpected atom order at line {offset + 3}")
        frames.append(np.array([[float(x) for x in atom[1:4]] for atom in atoms]))
    return frames


def calculate_cube(step, positions):
    if step == 86:
        existing = ROOT / "runs" / "aimd_collision" / "visualization_43fs" / "md43_density.cube"
        if existing.is_file():
            return existing
    directory = WORK / f"step_{step:03d}"
    directory.mkdir(parents=True, exist_ok=True)
    cube = directory / "density.cube"
    output = directory / "density.out"
    if cube.is_file() and output.is_file() and "ORCA TERMINATED NORMALLY" in output.read_text(
        encoding="utf-8", errors="replace"
    ):
        return cube
    lines = [
        "! B3LYP D4 def2-SVP TightSCF EnGrad",
        "%plots",
        "  Format Gaussian_Cube",
        "  dim1 50",
        "  dim2 50",
        "  dim3 50",
        '  ElDens("density.cube");',
        "end",
        "* xyz 0 1",
    ]
    lines += [f"{s} {x:.9f} {y:.9f} {z:.9f}" for s, (x, y, z) in zip(SYMBOLS, positions)]
    lines += ["*", ""]
    (directory / "density.inp").write_text("\n".join(lines), encoding="utf-8")
    with output.open("w", encoding="utf-8") as stream:
        run = subprocess.run([str(find_orca()), "density.inp"], cwd=directory,
                             stdout=stream, stderr=subprocess.STDOUT, check=False)
    if run.returncode or not cube.is_file() or "ORCA TERMINATED NORMALLY" not in output.read_text(
        encoding="utf-8", errors="replace"
    ):
        raise RuntimeError(f"ORCA density calculation failed at step {step}: {output}")
    return cube


def read_slice(path):
    with path.open(encoding="utf-8") as stream:
        stream.readline()
        stream.readline()
        atom_count, *origin = stream.readline().split()
        shape = []
        vectors = []
        for _ in range(3):
            n, *axis = stream.readline().split()
            shape.append(abs(int(n)))
            vectors.append([float(x) for x in axis])
        atoms = []
        for _ in range(abs(int(atom_count))):
            atom = stream.readline().split()
            atoms.append([float(x) for x in atom[2:5]])
        values = np.fromstring(stream.read(), sep=" ")
    if values.size != int(np.prod(shape)):
        raise ValueError(f"Incomplete cube grid: {path}")
    density = values.reshape(shape)
    y_index = int(np.argmin(abs(float(origin[1]) + np.arange(shape[1]) * vectors[1][1])))
    x = (float(origin[0]) + np.arange(shape[0]) * vectors[0][0]) * BOHR_TO_ANGSTROM
    z = (float(origin[2]) + np.arange(shape[2]) * vectors[2][2]) * BOHR_TO_ANGSTROM
    return x, z, density[:, y_index, :].T, np.array(atoms) * BOHR_TO_ANGSTROM


def main():
    trajectory = read_trajectory()
    if len(trajectory) <= max(STEPS):
        raise ValueError("MD trajectory is incomplete")
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        cubes = list(pool.map(lambda step: calculate_cube(step, trajectory[step]), STEPS))
    slices = [read_slice(cube) for cube in cubes]

    fig, ax = plt.subplots(figsize=(7.6, 6.6), facecolor="#11151d")
    fig.subplots_adjust(left=0.10, right=0.96, bottom=0.12, top=0.87)
    fig.suptitle("H₂O + CO₂ | DFT electron-density slice", color="white", fontsize=17)

    def draw(frame):
        step = STEPS[frame]
        x, z, density, atoms = slices[frame]
        ax.clear()
        ax.set_facecolor("#11151d")
        ax.imshow(np.log10(np.maximum(density, 1e-5)), origin="lower",
                  extent=(x[0], x[-1], z[0], z[-1]), cmap="magma", vmin=-4, vmax=0.6,
                  interpolation="bilinear", aspect="equal")
        for i, j in TRUE_BONDS:
            ax.plot(atoms[[i, j], 0], atoms[[i, j], 2], color="#c8d0dd",
                    linewidth=2.1, alpha=0.8, zorder=3)
        colors = ["#e85247", "#f5f4ed", "#f5f4ed", "#e85247", "#65737e", "#e85247"]
        sizes = [135, 62, 62, 135, 115, 135]
        ax.scatter(atoms[:, 0], atoms[:, 2], s=sizes, c=colors,
                   edgecolors="#11151d", linewidths=0.8, zorder=4)
        separation = np.linalg.norm(atoms[0] - atoms[4])
        ax.set(xlim=(-4.0, 4.0), ylim=(-1.7, 5.1), xlabel="x (Å)", ylabel="z (Å)")
        ax.set_title(f"t = {step * 0.5:.1f} fs    O(water)–C(CO₂) = {separation:.2f} Å",
                     color="white", fontsize=12, pad=12)
        ax.tick_params(colors="#b6bdc8")
        ax.xaxis.label.set_color("#b6bdc8")
        ax.yaxis.label.set_color("#b6bdc8")
        for spine in ax.spines.values():
            spine.set_color("#555b69")
        fig.texts[1:] = []
        fig.text(0.5, 0.035, "Each frame: ORCA B3LYP-D4/def2-SVP density at an MD geometry · x–z plane",
                 ha="center", color="#c2c9d3", fontsize=9)
        return ()

    animation = FuncAnimation(fig, draw, frames=len(STEPS), interval=650, blit=False)
    gif = RESULTS / "aimd_electron_density_slice.gif"
    animation.save(gif, writer=PillowWriter(fps=2), dpi=100)
    print(gif)
    try:
        import imageio_ffmpeg
        plt.rcParams["animation.ffmpeg_path"] = imageio_ffmpeg.get_ffmpeg_exe()
        mp4 = RESULTS / "aimd_electron_density_slice.mp4"
        animation.save(mp4, writer=FFMpegWriter(fps=2, bitrate=1600), dpi=120)
        print(mp4)
    except ImportError:
        print("MP4 skipped: install imageio-ffmpeg to enable it")
    plt.close(fig)


if __name__ == "__main__":
    main()
