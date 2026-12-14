<a id="top"></a>

# CO₂–H₂O DFT research note

> **Research question:** When one water molecule and one CO₂ molecule are placed in the chosen arrangement in vacuum, is their DFT-D4 calculated energy lower than the sum of the separately optimized molecules at the same computational level?

**Status:** calculation and plot verified · **Calculation date:** 2026-12-14 · **Documentation updated:** 2026-12-15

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

## Physical and computational basis

For a given arrangement of atomic nuclei, the electronic-structure method approximates the energy. Moving atoms toward lower energy is a **geometry optimization on a potential-energy surface**. In ORCA, `B3LYP` is a Kohn–Sham DFT functional, `D4` adds a dispersion-energy correction, and `def2-SVP` is the basis set used to represent the electronic state. This setup follows the [ORCA optimization tutorial](https://www.faccts.de/docs/orca/7.0/tutorials/prop/geoopt.html) and [D4 documentation](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html).

The energies of three systems are calculated **with the same method** and subtracted so the atom counts balance. The result is a difference between **DFT energies plus the empirical D4 correction** for isolated molecules in vacuum. It is not a Gibbs free energy `ΔG` including temperature and entropy, or an experimental adsorption enthalpy.

## What is a “system”?

A system is **all the atoms included in one calculation**. It also needs initial 3D coordinates, a total charge, and a spin multiplicity. This project uses three systems.

| System | Atoms included | Input | Purpose |
| --- | --- | --- | --- |
| Water | 1 O + 2 H | [`water.inp`](inputs/water.inp) | Energy of water alone |
| CO₂ | 1 C + 2 O | [`co2.inp`](inputs/co2.inp) | Energy of CO₂ alone |
| Water + CO₂ | All 6 atoms above | [`water_co2.inp`](inputs/water_co2.inp) | Energy when both molecules are present |

Water is **explicitly included** as three atoms in the complex input. It is not added automatically from air or a solvent. The same applies to CO₂. There are no other molecules, temperature, pressure, liquid water, or Cu-BTC atoms in the model. The coordinates are a human-selected starting guess; `Opt` searches for a lower-energy structure near that guess.

## What each program and file does

### Toolchain · inline cards

<table>
  <tr>
    <td width="50%" valign="top"><strong>🧮 ORCA</strong><br><sub>7.0.0 · calculation engine</sub><br><br>Performs DFT-D4 geometry optimization and energy calculations for the three systems. It reads <code>.inp</code> files and produces raw output.</td>
    <td width="50%" valign="top"><strong>🐍 Python</strong><br><sub>3.13.1 · automation</sub><br><br><a href="run.py">run.py</a> launches ORCA, checks convergence and energies, and writes the CSV. Python does not perform the DFT calculation itself.</td>
  </tr>
  <tr>
    <td valign="top"><strong>📊 Matplotlib</strong><br><sub>3.10.3 · visualization</sub><br><br><a href="plot_results.py">plot_results.py</a> turns the CSV energy difference into PNG and SVG figures.</td>
    <td valign="top"><strong>🔀 Git · GitHub</strong><br><sub>Private main repository · version control</sub><br><br>Tracks changes to the code, inputs, small results, and documentation.</td>
  </tr>
  <tr>
    <td colspan="2" valign="top"><strong>🧬 Avogadro 2</strong><br><sub>2.1.0 installed · optional structure viewer</sub><br><br>Can display the optimized <code>.xyz</code> coordinates in 3D. It was not used in the numerical calculation.</td>
  </tr>
</table>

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

In the optimized coordinates, the closest water H to CO₂ O distance is approximately **2.50 Å**. A distance or negative `ΔE` alone does not establish a particular bond type. A more extensive [water–CO₂ dimer study by Wheatley and Harvey](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) found its most negative interaction energy for a near T-shaped arrangement with the water O close to the CO₂ C. This repository did not search those alternative arrangements.

## What this result cannot establish

This is an **uncorrected association energy from one starting geometry**. It does not prove that the lowest-energy arrangement was found. No frequency calculation was used to confirm a local minimum. The calculation does not account for basis-set superposition error (BSSE), zero-point energy, temperature and entropy, solvent, or method and basis-set convergence. It must not be presented as an experimental heat of adsorption or as CO₂ adsorption in Cu-BTC.

A useful next step is to vary the starting orientation and distance of CO₂, then compare optimized structures. Larger basis sets and frequency calculations would strengthen the result. Studying Cu-BTC itself requires a separate model of the copper binding site and crystal structure.

## References

- [OpenStax *Organic Chemistry*, §2.12: Noncovalent interactions between molecules](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules)
- [MIT OpenCourseWare: VSEPR and molecular polarity](https://live.ocw.mit.edu/courses/3-091-introduction-to-solid-state-chemistry-fall-2018/c8f459cf1366e48d0638df989419d11d_MIT3_091F18_REC9.pdf)
- [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI: 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)
- [ORCA 7.0 input and output](https://www.faccts.de/docs/orca/7.0/tutorials/first_steps/input_output.html)
- [ORCA 7.0 DFT single-point energies](https://www.faccts.de/docs/orca/7.0/tutorials/prop/single_point.html)
- [ORCA 7.0 geometry optimization](https://www.faccts.de/docs/orca/7.0/tutorials/prop/geoopt.html)
- [ORCA 7.0 dispersion corrections](https://www.faccts.de/docs/orca/7.0/tutorials/prop/disp.html)

---

**Project footer · CO₂–H₂O DFT research note**

Data provenance: this repository's [`inputs/`](inputs/) and ORCA 7.0.0 calculations summarized in [`results/`](results/). Large raw outputs and the ORCA binaries are excluded.

Scope: educational, one-arrangement pilot · [한국어](README.md) · [Back to top](#top)
