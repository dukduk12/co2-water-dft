# Theory from the beginning: DFT, basis sets, and BSSE

[Back to the research note](../README.en.md) · [한국어](README.md)

This guide introduces the ideas needed to read the H₂O···CO₂ results **one step at a time**. Follow what is held constant and what is compared before worrying about equations.

## 0. A short glossary

| Term | Meaning here |
| --- | --- |
| Atom and molecule | An atom has a nucleus and electrons. H₂O contains one O and two H atoms; CO₂ has one C and two O atoms. |
| Coordinates and distance | Each atom is placed at a 3D `(x, y, z)` point. We use Ångström (Å); `1 Å = 0.1 nm`. |
| System | All atoms in one ORCA job. Water alone, CO₂ alone, and the combined structure are separate systems. |
| Energy units | ORCA reports Hartree (`Eh`). This repository converts using `1 Eh = 2625.499638 kJ/mol`. |
| `SP` and `Opt` | `SP` calculates energy **at the supplied coordinates**. `Opt` moves coordinates to find a lower-energy structure. The present BSSE comparison uses `SP` throughout. |

Each job is a **static** calculation at chosen coordinates. It does not directly simulate molecules moving over time as molecular dynamics would.

## 1. Why calculate an intermolecular energy?

We ask whether one water and one CO₂ molecule have lower energy when placed together than when far apart. Electron and nuclear arrangements determine energy. Given atom types and 3D coordinates, ORCA approximates the electronic state and energy. Python only launches the ORCA jobs and organizes the numbers.

An **absolute energy** changes enormously with atom count, so we compare systems containing the same atoms by subtracting the isolated-molecule energies:

```text
Interaction energy = E(water + CO₂) − E(water) − E(CO₂)
```

A negative value means the combined arrangement has lower calculated energy **for the chosen geometry and method**. It does not tell us the abundance of the complex in a real solution or its temperature dependence.

## 2. An energy well and a “stable distance”

At great separation, the interaction approaches zero. On approach, electrostatics, dispersion, and polarization can lower the energy. At very short range, electron-cloud overlap and nuclear repulsion raise it sharply. The low region of the curve is an **energy well**.

If `V(R)` is energy versus distance, the radial force is `F_R = −dV/dR`. At the well bottom, force along **that constrained direction** balances. Rotating the molecules or changing their internal structure may yield another, lower arrangement. The curves in this project are **cuts through a potential-energy surface** with fixed internal structures and orientations. Their shape resembles a familiar Lennard–Jones curve, but no Lennard–Jones formula was fitted.

## 3. What are DFT and D4?

With nuclear positions fixed, we need an electronic energy, but the exact quantum solution is hard to obtain. **Density functional theory (DFT)** approximates energy using the electron density. This project uses the `B3LYP` functional; ORCA performs the calculation.

**Dispersion** is attraction associated with instantaneous fluctuations in electron density. `D4` adds a correction for this effect. According to the [ORCA manual](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html), D4 is **already included** in `FINAL SINGLE POINT ENERGY`. Adding it to the result again would double-count it. Total interaction energy is not dispersion energy alone.

## 4. Why use a basis set?

A computer represents the continuous electron distribution using a finite set of mathematical functions: a **basis set**. Roughly, more suitable functions offer more flexibility to describe the distribution, like using more shapes to draw a complicated picture. This analogy has a limit: even if total energies improve, their **difference** does not have to change monotonically.

| Name | Meaning in this comparison |
| --- | --- |
| `def2-SVP` | Relatively small basis; used in the first distance and orientation scans |
| `def2-TZVP` | More functions for the electronic distribution |
| `def2-TZVPD` | TZVP plus **diffuse functions** that describe spread-out electron density |

All three calculations use the **same T-shaped coordinates** and `B3LYP D4 TightSCF SP`; only the basis set changes. This isolates the basis-set effect on **single-point energy**. The coordinates came from monomers optimized with `def2-SVP`; we did not reoptimize the structure separately for each new basis. [ORCA basis-set guide](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/basisset.html)

## 5. BSSE: why can a small basis exaggerate binding?

When water A is calculated **alone**, its electrons use only basis functions on water. CO₂ B uses only its own functions. In the **complex**, electrons on A can also use functions centered on B, partly compensating for a basis that is too small. The complex gets an unfair numerical advantage and binding may appear **too negative**. This is **basis-set superposition error (BSSE)**. [ORCA counterpoise documentation](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html)

```text
Water alone:  water basis functions
CO₂ alone:    CO₂ basis functions
Together:     both sets of functions  ← unequal comparison
```

## 6. Counterpoise correction and ghost atoms

The **Boys–Bernardi counterpoise (CP)** procedure gives an isolated monomer access to the same basis functions available in the complex. When calculating water, CO₂ positions are kept as **ghost atoms**. A ghost supplies basis functions but no nuclear charge or electrons. To calculate CO₂, water becomes the ghost fragment. In ORCA, `O:` denotes a ghost oxygen. [Official ORCA example](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html)

| Symbol | Calculation |
| --- | --- |
| `E_AB` | Full water+CO₂ complex, all atoms real |
| `E_A^A`, `E_B^B` | Each monomer alone, in its own basis |
| `E_A^AB` | Real water, ghost CO₂ |
| `E_B^AB` | Real CO₂, ghost water |

```text
Before correction: ΔE = E_AB − E_A^A − E_B^B
After CP: ΔE_CP = E_AB − E_A^AB − E_B^AB
BSSE shift = ΔE_CP − ΔE
```

A positive shift means the uncorrected calculation made binding appear stronger by that amount. Here the **nuclear coordinates stay identical** in the complex and every monomer calculation. CP addresses one finite-basis error; it does not fix the DFT functional itself, temperature, entropy, or vibrational energy.

## 7. Read this project's result

| Basis set | Before CP | After CP | BSSE shift |
| --- | ---: | ---: | ---: |
| `def2-SVP` | −20.780 | −12.580 | +8.200 kJ/mol |
| `def2-TZVP` | −12.975 | −11.904 | +1.071 kJ/mol |
| `def2-TZVPD` | −10.546 | −10.315 | +0.231 kJ/mol |

With the small `def2-SVP` basis, CP makes binding appear **8.200 kJ/mol less strong**. With larger bases, the shift falls to 1.071 and 0.231 kJ/mol. This directly demonstrates **basis-size sensitivity of BSSE** in our calculation. Yet the three CP-corrected values still differ, so BSSE is not the only source of uncertainty. The `−10.315 kJ/mol` value is **not declared the true answer**.

In the ORCA outputs, each monomer's D4 term was the same with or without its partner represented by ghosts. The CP shift here comes from the **monomer-energy change when partner basis functions are available**, not from adding D4 twice.

![Basis-set and CP comparison](../results/bsse_basis.png)

The five underlying energies per basis set are in the [CSV](../results/bsse_basis.csv); normal termination and final ORCA energy lines are in [output excerpts](../results/bsse_basis_output_excerpts.txt). [`compare_bsse_basis.py`](../compare_bsse_basis.py) reproduces the calculations.

All numbers refer to a **fixed T-shaped geometry with water O–CO₂ C distance 2.70 Å**. They are neither separately optimized geometries for each basis nor experimental binding enthalpies. See the [research note and plots](../README.en.md).

## 8. Is the approach video a real collision?

The [research-note GIF](../results/approach_static_scan.gif) plays the sampled coordinates **in order from far to near**. Each frame is an independent `SP` calculation. A real collision calculation needs initial **velocities and time steps**, then propagates atomic positions through **molecular dynamics (MD)**. See the [ORCA MD documentation](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html). The video's playback speed is not a physical molecular speed or elapsed time.

The [actual DFT-MD video in this repository](../results/aimd_collision.mp4) takes that next step. The key relations are `force = −position gradient of energy` and `force = mass × acceleration`. After setting initial velocities, ORCA calculates forces at the current atomic geometry every `0.5 fs`, and Python updates positions and velocities from those forces. The approach and subsequent motion are thus **outcomes of the initial conditions and calculated forces**, not a prescribed path. Read the [time series of distance and energy](../results/aimd_collision_plot.png) to see speed and potential energy change together. This remains one short vacuum collision, not an average over a thermal ensemble.

## Sources

- [ORCA 7.0: Boys–Bernardi counterpoise and ghost atoms](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html)
- [ORCA 7.0: basis sets](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/basisset.html)
- [ORCA 7.0: D4 dispersion correction](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html)
- [Wheatley & Harvey, water–CO₂ potential-energy surface, *J. Chem. Phys.* **134**, 134309 (2011)](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)

---

[Back to the research note](../README.en.md) · [한국어](README.md)
