<a id="top"></a>

# H₂O···CO₂ interaction calculations

This project calculates how the energy of one water molecule and one CO₂ molecule changes with **distance and orientation**, then compares that static picture with a **DFT molecular-dynamics collision**. ORCA provides electronic energies and forces; Python runs the scans, integration, and visualizations.

[한국어](README.md) · [Foundations](theory/README.en.md) · [Collision video](results/aimd_collision.mp4) · [Calculation data](results/)

![ORCA](https://img.shields.io/badge/ORCA-7.0.0-34495E) ![DFT](https://img.shields.io/badge/DFT-B3LYP--D4-4B67A1) ![Python](https://img.shields.io/badge/Python-analysis%20%26%20MD-3776AB?logo=python&logoColor=white) ![BSSE](https://img.shields.io/badge/BSSE-Counterpoise-7A5C9E)

**Lowest sampled fixed T-shaped point `2.8 Å · −10.886 kJ/mol` · Closest collision point `43 fs · 1.749 Å`**

[Question](#1-what-we-tested) · [Actual settings](#2-calculation-settings-and-rationale) · [Workflow](#3-cumulative-calculation-record) · [Results](#4-observations) · [Videos](#5-what-the-approach-animation-shows) · [Conclusions](#7-conclusion-and-open-questions) · [Reproduce](#8-reproduction-and-sources)

> **How to read these numbers** · `−10.886 kJ/mol` is a CP-corrected fixed-geometry energy; `1.749 Å` is the turning point of a separate trajectory with initial velocity. They describe different measurements.

![T-shaped water–CO₂ energy versus distance before and after BSSE correction](results/cp_curve.png)

## 1. What we tested

We examine the **noncovalent interaction** between one H₂O and one CO₂ molecule in a small model. The work goes beyond checking that ORCA runs by testing four connected questions:

1. **Distance:** Does the approach show an attractive region and short-range repulsion?
2. **Orientation:** At the same distance, does it matter whether a CO₂ O or its C faces the water O?
3. **Reliability:** How much does a small basis and basis-set superposition error (BSSE) exaggerate the T-shaped well, and how does its counterpoise-corrected curve change?
4. **Actual motion:** Given an initial approach speed, how close do the molecules get over time, and do they move apart again?

All experiments contain **one molecule of each kind**, in vacuum, neutral and singlet. The energy curves are **static electronic-structure calculations** at specified geometries and orientations; the final collision experiment is **time-dependent DFT-MD** of the same six atoms. The model does not include a Cu-BTC crystal, many molecules in a real gas or solution, or adsorption uptake as a function of temperature and pressure.

## 2. Calculation settings and rationale

These are the **actual settings** in the [inputs](inputs/) and [MD source](run_aimd_collision.py). The [separate theory guide](theory/README.en.md) explains general MD concepts such as force fields, ensembles, boundary conditions, and integration.

**Common system** · One H₂O and one CO₂, six atoms, vacuum, total charge `0`, spin multiplicity `1`. Solvent and many-molecule averages are outside this model.

### Fixed-geometry energy calculations

| Condition | Setting used | What it tests |
| --- | --- | --- |
| Starting geometry | Optimize water and CO₂ separately with `B3LYP D4 def2-SVP Opt TightSCF` | Prepare monomer coordinates; the complex is not reoptimized at each distance |
| CP distance curve | Rigid monomers in T-shaped orientation, `def2-TZVPD`, nine water O–CO₂ C distances from `2.0–8.0 Å` | Change distance at fixed geometry and correct BSSE |
| Basis comparison | Same T-shaped geometry at `R = 2.70 Å`, `def2-SVP/TZVP/TZVPD` | Isolate basis and BSSE effects from geometry differences |

### DFT-MD collision

| Condition | Setting used | What it tests |
| --- | --- | --- |
| Starting geometry | Water O–CO₂ C `3.2 Å`, prescribed T-shaped approach | Motion from one direction, not a search over orientations |
| Initial velocity | Relative speed `0.04 Å/fs` = `4,000 m/s`, zero total linear momentum | One fast collision, not a thermal velocity sample |
| Energy and force | `B3LYP D4 def2-SVP TightSCF EnGrad` at every step | Negate ORCA's energy gradient to obtain force |
| Integration and length | Velocity-Verlet, `0.5 fs` per step, `120` steps = `60 fs` | Follow coordinates and velocities; check energy conservation |
| Motion conditions | Isolated system, no thermostat or barostat, NVE | No periodic cell, pressure or equilibrium experimental temperature |

The T-shaped scan and MD use **water O–CO₂ C distance**. The earliest distance scan instead used water O–near CO₂ O, so read axis labels before comparing numbers. These settings support an exploratory comparison; sensitivity to the functional, basis, and initial speed has not yet been measured.

The static curve uses `ΔE = E(water+CO₂) − E(water) − E(CO₂)`; the CP curve evaluates isolated monomers with partner ghost basis functions. **These curves are differences in total interaction energy, not isolated dispersion contributions.** Equations and BSSE derivations are in the [theory guide](theory/README.en.md).

## 3. Cumulative calculation record

1. **Geometry optimization** · Optimize water, CO₂, and one complex separately. [Energy CSV](results/energies.csv) · [Complex XYZ](results/water_co2.xyz)
2. **First distance scan** · Calculate 12 water O–near CO₂ O distances with water H atoms toward CO₂. [Curve](results/distance_scan.png) · [CSV](results/distance_scan.csv)
3. **Orientation comparison** · Hold water H away and compare end-on and T-shaped CO₂. Both curves use **water O–CO₂ C** distance. [Curves](results/orientation_scan.png) · [CSV](results/orientation_scan.csv)
4. **Basis and BSSE** · Compare three basis sets before and after CP at the same T-shaped `R = 2.70 Å` geometry. [Figure](results/bsse_basis.png) · [CSV](results/bsse_basis.csv)
5. **Distance-dependent CP** · Apply `def2-TZVPD` and CP to the fixed T-shaped orientation. [Curve](results/cp_curve.png) · [CSV](results/cp_curve.csv) · [Approach video](results/approach_static_scan.mp4)
6. **DFT-MD collision** · Give the molecules an initial speed and propagate every atom with ORCA forces. [Video](results/aimd_collision.mp4) · [XYZ trajectory](results/aimd_collision.xyz) · [Time-series CSV](results/aimd_collision.csv)

Before comparing numbers across rows, check whether the **distance definition, water orientation, basis set, and static-versus-MD calculation** are the same. Compare the basis and CP effects at **identical fixed T-shaped coordinates**; read MD as a separate time-dependent motion.

## 4. Observations

### Basis set and BSSE

At the **identical T-shaped coordinates with `R = 2.70 Å`**, we calculated five energies per basis: the complex, two ordinary monomers, and two monomers with the partner replaced by ghost atoms.

| Basis set | Before CP | After CP | BSSE shift |
| --- | ---: | ---: | ---: |
| `def2-SVP` | −20.780 | −12.580 | +8.200 kJ/mol |
| `def2-TZVP` | −12.975 | −11.904 | +1.071 kJ/mol |
| `def2-TZVPD` | −10.546 | −10.315 | +0.231 kJ/mol |

The small basis gives the complex a large numerical advantage from borrowing functions centered on the other molecule. The CP shift decreases with larger bases. Yet the corrected energies still differ, so removing BSSE alone does not establish the exact energy. [Underlying ORCA output excerpts](results/bsse_basis_output_excerpts.txt) are saved.

### CP-corrected distance curve

| Water O–CO₂ C distance `R` | Before CP | After CP | Interpretation |
| ---: | ---: | ---: | --- |
| 2.0 Å | +61.254 | +61.629 | Strong short-range repulsion |
| 2.4 Å | −1.247 | −0.958 | Transition toward attraction |
| 2.7 Å | −10.546 | −10.315 | Geometry used in the basis comparison |
| **2.8 Å** | **−11.102** | **−10.886** | Lowest sampled energy |
| 2.9 Å | −11.056 | −10.852 | Broad region near the well bottom |
| 4.0 Å | −4.080 | −3.982 | Attraction is weakening |
| 8.0 Å | −0.298 | −0.298 | Approaching zero on separation |

Energies are in `kJ/mol`. With the **same `def2-TZVPD` basis**, the CP shift at `R = 2.8 Å` is `+0.216 kJ/mol`. The difference between the deep `def2-SVP` curve and the shallower `def2-TZVPD` curve **cannot be assigned solely to CP**: the basis also changed. Compare the two `def2-TZVPD` curves to isolate the CP effect at this basis.

Dots are **calculated ORCA points**; lines merely connect them for reading. The bottom is the lowest **sampled** distance, not an exact continuous minimum. It is also not a vibration-corrected dissociation energy `D₀` or a temperature- and entropy-dependent free energy `ΔG`.

### Orientation changes the interaction

At the same water O–CO₂ C distance of `4.0 Å`, end-on was `+2.952` and T-shaped was `−5.501 kJ/mol`. In the T-shaped arrangement, the water O faces CO₂ C; end-on puts the nearer CO₂ O toward water O. This is **qualitatively consistent** with the orientation dependence in [water–CO₂ dimer research](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf). That paper's roughly `−11.8 kJ/mol` comes from other geometries and methods and is not an exact answer line for our calculation.

## 5. What the approach animation shows

[Open MP4 video](results/approach_static_scan.mp4) · [Animation source](animate_approach.py)

<details>
<summary>Preview the static-approach GIF</summary>

![Water–CO₂ approach through independent distance calculations](results/approach_static_scan.gif)

</details>

The apparent motion of CO₂ toward water **plays the sampled geometries in sequence** as an explanation. It is **not** a real-time collision or a molecular-dynamics (MD) trajectory with velocities. Each frame corresponds to an independent ORCA single-point calculation; the dot below shows that frame's CP-corrected energy. The animation connects the picture of approaching molecules with attraction and short-range repulsion on the graph.

Each frame follows the same recipe: **fix the water coordinates → translate all of CO₂ to distance `R` → calculate the complex, water with ghost CO₂, and CO₂ with ghost water → plot the CP energy**. We repeat this for several distances and play those geometries in order. No atoms are launched and no post-collision trajectory is predicted. [Time integration in actual MD](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html) is a separate calculation.

## 6. Actual molecular dynamics: what happens after impact?

![Water–CO₂ trajectory propagated with ORCA DFT forces](results/aimd_collision.gif)

[Open MP4 video](results/aimd_collision.mp4) · [Time-series plot](results/aimd_collision_plot.png) · [MD source](run_aimd_collision.py) · [Animation source](animate_aimd_collision.py)

Unlike the static distance scan above, this video shows **atomic positions obtained by physical time integration**. The initial water O–CO₂ C distance is `3.2 Å`, the relative approach speed is `0.04 Å/fs` (`4,000 m/s`), and the total initial momentum is zero. Every `0.5 fs`, ORCA calculates a fresh `B3LYP-D4/def2-SVP` energy **gradient**. Python takes its negative as the **force** and advances all six atomic positions and velocities using velocity-Verlet. This is a vacuum `NVE` run without a thermostat. The displayed atoms are an `x–z` projection of the calculated coordinates; the time axis is in computed femtoseconds regardless of video playback speed. [ORCA on MD and time integration](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html)

**Observation** · Across `121` frames (`0–60 fs`), the water O–CO₂ C distance changed as `3.200 Å → 1.749 Å (43.0 fs) → 2.132 Å (60.0 fs)`. With this initial speed, the molecules approached, repelled, and separated. At closest approach, potential energy was `+98.460 kJ/mol` above its initial value, while kinetic energy fell from `102.260` to `3.723 kJ/mol`. The approach halted as kinetic energy was converted into potential energy. The **largest absolute total-energy change was `0.090 kJ/mol`** over the trajectory, about `0.09%` of the initial kinetic energy, which checks numerical energy conservation for this time step.

MD potential energy is the **uncorrected DFT energy at moving atomic coordinates**. Do not directly overlay its numerical values with the fixed-geometry, `def2-TZVPD`, CP-corrected curve above. This short trajectory with one initial orientation and velocity is not a collision probability or an equilibrium adsorption calculation.

### Can the electron density be viewed as a movie?

[Electron-density MP4](results/aimd_electron_density_slice.mp4) · [Rendering source](animate_aimd_density.py) · [Atomic-trajectory MP4](results/aimd_collision.mp4)

<details>
<summary>Preview the electron-density slice GIF</summary>

![ORCA DFT electron-density x–z slice in MD time order](results/aimd_electron_density_slice.gif)

</details>

Yes. We selected **14 snapshots** from `0–60 fs` and recalculated the `B3LYP-D4/def2-SVP` electron density with ORCA at each MD geometry. The movie displays an **x–z plane slice** of that density in time order; brighter colors indicate higher density. No frames are interpolated. Frame labels give physical MD time, while playback speed is for viewing. This is neither a movie of classical electron particles nor a real-time electron-dynamics calculation.

There is no bond line between water and CO₂ in this rendering. Avogadro may generate one automatically from nearby atomic coordinates in a CUBE file; that line is not an ORCA bond assignment. At `43 fs`, the water O–CO₂ C separation is `1.749 Å`, the potential energy is `98.460 kJ/mol` above the starting value, and the molecules subsequently separate. **A connected-looking bright density region alone does not establish a new chemical bond.**

## 7. Conclusion and open questions

**Conclusion** · Short-range repulsion and an intermediate-distance energy well remain after CP correction for this fixed T-shaped arrangement. The lowest `def2-TZVPD` sampled point is `R = 2.8 Å`, `−10.886 kJ/mol`; CP makes binding `0.216 kJ/mol` less favorable there. In actual DFT-MD, two molecules approaching quickly reached `1.749 Å` and then repelled. The **well bottom** is the lowest energy along a fixed-geometry coordinate; the **collision turning point** depends on initial kinetic energy and time-dependent forces. They need not coincide. Neither result predicts Cu-BTC uptake.

**Limitations** · The static scans fix monomer geometries and the T-shaped orientation. The three-basis comparison was done at one `R = 2.70 Å` point; the CP curve uses only `def2-TZVPD`. MD allows all atoms to move, but represents one fast initial collision at `def2-SVP` without CP correction. We did not scan all angles, calculate equilibrium vibrations or zero-point energy, include temperature and entropy or solvent, test other functionals, or statistically sample many collisions. These numbers are neither experimental adsorption heats nor Cu-BTC CO₂ uptake predictions.

**Next steps** · Optimize the T-shaped region and calculate frequencies to confirm a local minimum, then apply CP to other CO₂ angles to expand the energy surface. Density-difference and electrostatic-potential calculations could probe electronic contributions, but the current density movie alone cannot establish charge transfer or a new bond. Modeling Cu-BTC needs a separate crystal model including copper binding sites. A possible connection to toxicity prediction and its validation design appears in the [theory guide's future-work note](theory/README.en.md#connecting-to-cheminformatics-and-toxicity-prediction).

## 8. Reproduction and sources

On Windows PowerShell with quantum-chemistry ORCA 7.0 installed, run the following. On another PC, set `ORCA_BIN` to the executable's full path.

```powershell
py -3 -m pip install -r requirements-plot.txt
py -3 scan_cp_curve.py
py -3 plot_cp_curve.py
py -3 -m pip install -r requirements-animation.txt
py -3 animate_approach.py
py -3 run_aimd_collision.py
py -3 animate_aimd_collision.py
py -3 animate_aimd_density.py
```

- **Data provenance:** Initial coordinates were chosen in this repository's [`inputs/`](inputs/). Optimized [water](results/water_opt.xyz) and [CO₂](results/co2_opt.xyz) coordinates support later calculations. Every complex and ghost-monomer energy in the CP curve can be traced through the [CSV](results/cp_curve.csv) and [ORCA output excerpts](results/cp_curve_output_excerpts.txt). No literature numbers were copied into the CSV. Large raw ORCA outputs remain under local `runs/` and are excluded from Git.
- **MD record:** The [time-stamped XYZ coordinates](results/aimd_collision.xyz) come from normally terminated ORCA force calculations at each step. The [CSV](results/aimd_collision.csv) records distance, potential and kinetic energy, and total-energy change. Initial velocities, masses, and the integration equations are in the [run code](run_aimd_collision.py); individual ORCA inputs and outputs and the restart checkpoint remain locally under `runs/aimd_collision/`.
- **Theory:** [DFT, basis sets, and BSSE from the beginning](theory/README.en.md), [ORCA 7.0 counterpoise](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html), [ORCA D4](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html).
- **Comparison paper:** [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) — water–CO₂ potential-energy surface across orientations.

---

**H₂O···CO₂ interaction calculations**

[Back to top](#top) · [Foundations](theory/README.en.md) · [Result data](results/) · [한국어](README.md)
