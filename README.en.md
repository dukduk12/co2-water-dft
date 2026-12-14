# CO₂–H₂O DFT starter

This is the **English guide**. [한국어로 읽기](README.md).

## What this project does

ORCA 7.0.0 calculates three systems separately: one water molecule (H₂O), one carbon dioxide molecule (CO₂), and a structure containing both molecules (H₂O···CO₂). It compares their energies to estimate the **energy difference when the two molecules are together in the chosen starting arrangement**. These are real calculations, but they do not model a Cu-BTC crystal or a gas adsorption experiment.

![Energy relative to separate molecules](results/association_energy.png)

## What is a “system”?

A system is **all the atoms included in one calculation**. It also needs initial 3D coordinates, a total charge, and a spin multiplicity. This project uses three systems.

| System | Atoms included | Input | Purpose |
| --- | --- | --- | --- |
| Water | 1 O + 2 H | [`water.inp`](inputs/water.inp) | Energy of water alone |
| CO₂ | 1 C + 2 O | [`co2.inp`](inputs/co2.inp) | Energy of CO₂ alone |
| Water + CO₂ | All 6 atoms above | [`water_co2.inp`](inputs/water_co2.inp) | Energy when both molecules are present |

Water is **explicitly included** as three atoms in the complex input. It is not added automatically from air or a solvent. The same applies to CO₂. There are no other molecules, temperature, pressure, liquid water, or Cu-BTC atoms in the model. The coordinates are a human-selected starting guess; `Opt` searches for a lower-energy structure near that guess.

## What each program and file does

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

## What this result cannot establish

This is an **uncorrected association energy from one starting geometry**. It does not prove that the lowest-energy arrangement was found. No frequency calculation was used to confirm a local minimum. The calculation does not account for basis-set superposition error (BSSE), zero-point energy, temperature and entropy, solvent, or method and basis-set convergence. It must not be presented as an experimental heat of adsorption or as CO₂ adsorption in Cu-BTC.

A useful next step is to vary the starting orientation and distance of CO₂, then compare optimized structures. Larger basis sets and frequency calculations would strengthen the result. Studying Cu-BTC itself requires a separate model of the copper binding site and crystal structure.

## References

- [ORCA 7.0 input and output](https://www.faccts.de/docs/orca/7.0/tutorials/first_steps/input_output.html)
- [ORCA 7.0 DFT single-point energies](https://www.faccts.de/docs/orca/7.0/tutorials/prop/single_point.html)
- [ORCA 7.0 geometry optimization](https://www.faccts.de/docs/orca/7.0/tutorials/prop/geoopt.html)
- [ORCA 7.0 dispersion corrections](https://www.faccts.de/docs/orca/7.0/tutorials/prop/disp.html)
