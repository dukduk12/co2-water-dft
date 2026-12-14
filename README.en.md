<a id="top"></a>

# CO₂–H₂O DFT research note

> **Research question:** When one water molecule and one CO₂ molecule are placed in the chosen arrangement in vacuum, is their DFT-D4 calculated energy lower than the sum of the separately optimized molecules at the same computational level?

**Status:** calculation and plot verified · **Calculation date:** 2026-12-14 · **Documentation updated:** 2026-12-15

`ORCA 7.0.0` · `B3LYP-D4/def2-SVP` · `Python 3.13.1` · `Matplotlib 3.10.3` · `Git/GitHub`

**Quick links:** [한국어](README.md) · [Inputs](inputs/) · [Results CSV](results/energies.csv) · [Energy plot](results/association_energy.png) · [Optimized coordinates](results/water_co2.xyz)

## What this project does

ORCA 7.0.0 calculates three systems separately: one water molecule (H₂O), one carbon dioxide molecule (CO₂), and a structure containing both molecules (H₂O···CO₂). It compares their energies to estimate the **energy difference when the two molecules are together in the chosen starting arrangement**. These are real calculations, but they do not model a Cu-BTC crystal or a gas adsorption experiment.

![Energy relative to separate molecules](results/association_energy.png)

## Research design: what did we test?

| Item | Choice in this project |
| --- | --- |
| Claim under examination | For **this one starting arrangement**, optimized H₂O···CO₂ has lower energy than the sum of separately optimized H₂O and CO₂ (`ΔE < 0`). |
| Comparison | The sum of the separate-molecule energies versus the energy of a complex containing both molecules. |
| Held constant | `B3LYP D4 def2-SVP Opt TightSCF` in all three jobs; neutral charge, singlet spin state, isolated gas-phase atom sets. |
| Observables | Geometry-optimization convergence, final DFT-D4 energies (Eh), association-energy difference `ΔE` (kJ/mol), and final atomic coordinates. |
| Scope of the conclusion | Only the **sign and magnitude of the calculated-energy difference** for these settings and this starting arrangement. No adsorption, solubility, reaction, or experimental equilibrium is established. |

## The organic-chemistry idea

[OpenStax *Organic Chemistry* §2.12](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules) introduces noncovalent interactions through electrostatic orientation, dispersion forces, and hydrogen bonding. This project asks about **intermolecular association**, not a reaction forming a new covalent bond. It does **not** calculate the reaction `CO₂ + H₂O → H₂CO₃` to form carbonic acid.

Water has a bent shape and a permanent dipole. As the [MIT molecular-polarity notes](https://live.ocw.mit.edu/courses/3-091-introduction-to-solid-state-chemistry-fall-2018/c8f459cf1366e48d0638df989419d11d_MIT3_091F18_REC9.pdf) explain, the bond dipoles cancel in linear CO₂. Relative position and orientation can still change electrostatic and dispersion interactions between the molecules. An O–H···O contact may be considered, yet **one total-energy value cannot identify hydrogen bonding as the cause**. No energy-decomposition calculation was performed.

**Zero net dipole** does not mean CO₂ lacks an internal charge distribution. CO₂ has a quadrupole, and water can also polarize it. [Wheatley and Harvey](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) emphasize electrostatic attraction between the water O and CO₂ C near their preferred T-shaped geometry. Calling this a “dispersion-only experiment” would miss that physics.

### Does this calculation measure dispersion?

**It does not isolate dispersion.** Dispersion is an attraction associated with instantaneous fluctuations of the electron density. The `D4` correction adds an estimate of this effect to `B3LYP` energies and geometry optimization. The reported `ΔE`, however, is a **total calculated-energy difference** that also reflects electrostatics, polarization, exchange repulsion, electronic correlation, geometry changes, and the D4 term. This calculation cannot assign a percentage to each mechanism. The [ORCA D4 manual](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html) confirms that the correction is included in the final energy.

## Physical and computational basis

For a given arrangement of atomic nuclei, the electronic-structure method approximates the energy. Moving atoms toward lower energy is a **geometry optimization on a potential-energy surface**. In ORCA, `B3LYP` is a Kohn–Sham DFT functional, `D4` adds a dispersion-energy correction, and `def2-SVP` is the basis set used to represent the electronic state. This setup follows the [ORCA optimization tutorial](https://www.faccts.de/docs/orca/7.0/tutorials/prop/geoopt.html) and [D4 documentation](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html).

The energies of three systems are calculated **with the same method** and subtracted so the atom counts balance. The result is a difference between **DFT energies plus the empirical D4 correction** for isolated molecules in vacuum. It is not a Gibbs free energy `ΔG` including temperature and entropy, or an experimental adsorption enthalpy.

### What was calculated, and what was not?

Yes: **ORCA performed the quantum-chemistry calculation, while Python launched the jobs and summarized their outputs.** We supplied starting coordinates for H₂O and CO₂. ORCA optimized water alone, CO₂ alone, and the combined system, then we computed `E(complex) − E(water) − E(CO₂)`. Distances and orientations can change during `Opt`, but **we did not scan a series of fixed separations to obtain an approach-energy curve**. Thus this is not a full study of how energy changes as the molecules approach.

Real gases, liquids, and porous materials contain many molecules at varied positions and orientations. Predicting average uptake or thermodynamics requires a different model and sampling of configurations, temperatures, pressures, and, for adsorption, the Cu-BTC framework. This note is a much smaller **six-atom pilot calculation**.

## What is a “system”?

A system is **all the atoms included in one calculation**. It also needs initial 3D coordinates, a total charge, and a spin multiplicity. This project uses three systems.

| System | Atoms included | Input | Purpose |
| --- | --- | --- | --- |
| Water | 1 O + 2 H | [`water.inp`](inputs/water.inp) | Energy of water alone |
| CO₂ | 1 C + 2 O | [`co2.inp`](inputs/co2.inp) | Energy of CO₂ alone |
| Water + CO₂ | All 6 atoms above | [`water_co2.inp`](inputs/water_co2.inp) | Energy when both molecules are present |

Water is **explicitly included** as three atoms in the complex input. It is not added automatically from air or a solvent. The same applies to CO₂. There are no other molecules, temperature, pressure, liquid water, or Cu-BTC atoms in the model. The coordinates are a human-selected starting guess; `Opt` searches for a lower-energy structure near that guess.

## What each program and file does

### Toolchain · inline labels

`ORCA 7.0.0` **calculation engine** — DFT-D4 geometry optimization and energies for the three systems.

`Python 3.13.1` **automation** — [`run.py`](run.py) launches ORCA, checks outputs, and writes the CSV. Python does not perform DFT itself.

`Matplotlib 3.10.3` **visualization** — [`plot_results.py`](plot_results.py) creates PNG and SVG figures from the CSV.

`Git` · `GitHub` **version control** — code, inputs, small results, and documentation. The repository is private.

`Avogadro 2.1.0` **optional 3D viewer** — installed, but not used for the numerical calculation.

### Data flow

```mermaid
flowchart LR
  A["Three .inp inputs"] --> B["run.py: launch"] --> C["ORCA: DFT-D4 calculation"] --> D["runs/: raw outputs"] --> E["run.py: parse energies"] --> F["results/energies.csv"] --> G["plot_results.py"] --> H["Energy figure"]
```

| Item | Role |
| --- | --- |
| ORCA | The **quantum-chemistry engine** that calculates electronic structure and energy. Install it separately; its binaries are not in this repository. |
| `.inp` | A **plain-text input** describing the method and atomic coordinates for ORCA. |
| [`run.py`](run.py) | **Automation** that runs ORCA three times, reads the energies, and writes a CSV. Python does not perform the DFT calculation itself. |
| `runs/` | ORCA output and temporary files, excluded from GitHub because they can be large. |
| [`energies.csv`](results/energies.csv) | Extracted final energies and their difference. |
| [`water_co2.xyz`](results/water_co2.xyz) | Optimized coordinates of the six-atom complex; open it with Avogadro 2 or another XYZ viewer. |
| [`plot_results.py`](plot_results.py) | Recreates the [energy plot](results/association_energy.png) from the CSV. |

## Reading an ORCA input line by line

All three inputs begin in the same way:

```text
! B3LYP D4 def2-SVP Opt TightSCF

* xyz 0 1
O   0.0000   0.0000   0.0000
...
*
```

- `!` begins the ORCA keyword line.
- `B3LYP` is the DFT functional used to approximate the electronic energy. This is the key choice that makes the calculation DFT.
- `D4` adds a dispersion correction important for intermolecular interactions.
- `def2-SVP` is the finite **basis set** used to represent the electronic wave function. It is convenient for a starter calculation; a larger basis set should be compared before making accuracy claims.
- `Opt` moves the atoms from the starting coordinates to optimize the geometry. The initial coordinates are not the final answer.
- `TightSCF` tightens the convergence criterion for the electronic calculation.
- `* xyz 0 1` introduces Cartesian coordinates, with total charge `0` and spin multiplicity `1` (singlet). Coordinates are in Ångström. The final `*` closes the coordinate block.

## Reproduce the calculation and plot

Open PowerShell in this folder on a computer with ORCA installed. The run automation needs only Python's standard library.

```powershell
py -3 run.py
```

On this PC, `run.py` uses the full path of the installed quantum-chemistry ORCA 7.0 executable. On another computer, set `ORCA_BIN` to the full path of that executable. Do not rely on a bare `orca` command: an unrelated app with the same name may be installed.

To recreate the figure, install Matplotlib and run:

```powershell
py -3 -m pip install -r requirements-plot.txt
py -3 plot_results.py
```

Each calculation runs in its own directory under `runs/`. The script checks for `THE OPTIMIZATION HAS CONVERGED` and `ORCA TERMINATED NORMALLY`, then reads the last `FINAL SINGLE POINT ENERGY` value.

## How to read the result

Running these inputs with ORCA 7.0.0 gave the following energies in Hartree (Eh):

| System | Final energy (Eh) |
| --- | ---: |
| H₂O | −76.321576977919 |
| CO₂ | −188.362038957014 |
| H₂O···CO₂ | −264.687785055865 |

**Absolute energies of systems with different numbers of atoms cannot be compared directly.** Instead, subtract the energies of the separate water and CO₂ molecules; their atoms together match the complex.

```text
ΔE = E(H₂O···CO₂) − E(H₂O) − E(CO₂)
   = −0.004169120932 Eh
   = −10.946 kJ/mol
```

The plot sets the **sum of the separate H₂O and CO₂ energies to zero** and shows only the complex relative to that reference. The negative value says that this particular optimized arrangement has a lower calculated energy than the separated molecules.

### Where did the numbers come from?

| Data | Provenance |
| --- | --- |
| Starting coordinates | [`inputs/*.inp`](inputs/) in this repository. They were chosen directly for this example, not copied from a paper or experimental database. |
| Three final energies | Last `FINAL SINGLE POINT ENERGY` in each local `runs/<system>/<system>.out` from ORCA 7.0.0. The convergence and termination markers plus the numbers are preserved in [small output excerpts](results/orca-output-excerpts.txt). |
| `−10.946 kJ/mol` | [`run.py`](run.py) subtracts those energies and converts using `1 Eh = 2625.499638 kJ/mol`. The value is saved in [`energies.csv`](results/energies.csv). |
| Plot and final coordinates | The [plot](results/association_energy.png) is produced from the CSV by [`plot_results.py`](plot_results.py); [`water_co2.xyz`](results/water_co2.xyz) stores the optimized coordinates. |

The large raw ORCA outputs are excluded from GitHub. Running `py -3 run.py` with the same ORCA version and inputs regenerates the local `runs/` and CSV. **The CSV does not contain values copied from the literature.** For future starting structures, [NIST CCCBDB molecular geometries](https://cccbdb.nist.gov/geometries.asp) and [PubChem 3D downloads](https://pubchem.ncbi.nlm.nih.gov/docs/3d-structure-viewer) are possible sources. They were not used for these inputs.

### Reading the D4 term separately

The final `Dispersion correction` values in the ORCA outputs are H₂O `−0.000312121 Eh`, CO₂ `−0.001593114 Eh`, and complex `−0.002861292 Eh`. Subtracting the isolated-molecule terms from the complex term gives **`−0.000956057 Eh = −2.510 kJ/mol`**. This is a diagnostic *difference between D4 corrections*. Because the optimized monomer and complex geometries differ and other interactions change too, it is not a clean intermolecular dispersion energy or a fixed percentage of binding. The total `−10.946 kJ/mol` **already includes** D4; do not add `−2.510` to it again.

In the optimized coordinates, the closest water H to CO₂ O distance is approximately **2.50 Å**. A distance or negative `ΔE` alone does not establish a particular bond type. A more extensive [water–CO₂ dimer study by Wheatley and Harvey](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) found its most negative interaction energy for a near T-shaped arrangement with the water O close to the CO₂ C. This repository did not search those alternative arrangements.

### Comparing with a published theoretical value

[Wheatley and Harvey (2011)](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) calculated a water–CO₂ potential-energy surface across many orientations and separations. They reported an interaction energy near **`−4500 μEh ≈ −11.8 kJ/mol`** for a near T-shaped arrangement. This is neither one universal “correct” number nor a directly measured adsorption enthalpy. Their treatment primarily used rigid monomers, BSSE correction, MP2/CCSD(T), and larger basis sets; ours is a relaxed one-starting-geometry `B3LYP-D4/def2-SVP` difference. Only the **order of magnitude** is a useful comparison; similar numbers do not validate this calculation. Their key result is that relative orientation matters, and the lowest-energy arrangement places the water O near the CO₂ C.

## What this result cannot establish

This is an **uncorrected association energy from one starting geometry**. It does not prove that the lowest-energy arrangement was found. No frequency calculation was used to confirm a local minimum. The calculation does not account for basis-set superposition error (BSSE), zero-point energy, temperature and entropy, solvent, or method and basis-set convergence. It must not be presented as an experimental heat of adsorption or as CO₂ adsorption in Cu-BTC.

A useful next step is to vary the starting orientation and distance of CO₂, then compare optimized structures. Larger basis sets and frequency calculations would strengthen the result. Studying Cu-BTC itself requires a separate model of the copper binding site and crystal structure.

## References

- [OpenStax *Organic Chemistry*, §2.12: Noncovalent interactions between molecules](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules)
- [MIT OpenCourseWare: VSEPR and molecular polarity](https://live.ocw.mit.edu/courses/3-091-introduction-to-solid-state-chemistry-fall-2018/c8f459cf1366e48d0638df989419d11d_MIT3_091F18_REC9.pdf)
- [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI: 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)
- [Kieninger & Ventura, computational study of the equilibrium structure and binding of the water–CO₂ complex](https://www.sciencedirect.com/science/article/pii/S0166128096047707) — useful when comparing structures and energies across DFT methods.
- [NIST CCCBDB molecular geometries](https://cccbdb.nist.gov/geometries.asp) · [PubChem 3D downloads](https://pubchem.ncbi.nlm.nih.gov/docs/3d-structure-viewer) — possible sources for future starting structures; not used here.
- [ORCA 7.0 input and output](https://www.faccts.de/docs/orca/7.0/tutorials/first_steps/input_output.html)
- [ORCA 7.0 DFT single-point energies](https://www.faccts.de/docs/orca/7.0/tutorials/prop/single_point.html)
- [ORCA 7.0 geometry optimization](https://www.faccts.de/docs/orca/7.0/tutorials/prop/geoopt.html)
- [ORCA 7.0 dispersion corrections](https://www.faccts.de/docs/orca/7.0/tutorials/prop/disp.html)

---

**Project footer · CO₂–H₂O DFT research note**

Data provenance: [`inputs/`](inputs/), [output excerpts](results/orca-output-excerpts.txt) from local ORCA 7.0.0 runs, and [`results/`](results/). Large raw outputs and the ORCA binaries are excluded.

Scope: educational, one-arrangement pilot · [한국어](README.md) · [Back to top](#top)
