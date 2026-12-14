<a id="top"></a>

# H₂O···CO₂ | DFT research notebook on intermolecular interactions

> **Research question** · Where is the water–CO₂ energy well along an approach, and how do orientation, basis set, and BSSE correction change that conclusion?

`ORCA 7.0.0` · `B3LYP-D4` · `def2-SVP / TZVP / TZVPD` · `Boys–Bernardi CP` · `Python` · `Matplotlib`

**Current conclusion** · For the fixed T-shaped geometry with `def2-TZVPD`, the lowest sampled CP-corrected point is `R = 2.8 Å`, `−10.886 kJ/mol`. Pushing the molecules closer is repulsive; their interaction energy approaches zero as they separate.

[Theory from the beginning](theory/README.en.md) · [한국어](README.md) · [Corrected curve CSV](results/cp_curve.csv) · [Approach video MP4](results/approach_static_scan.mp4) · [Calculation code](scan_cp_curve.py)

![T-shaped water–CO₂ energy versus distance before and after BSSE correction](results/cp_curve.png)

## 1. What we tested

We examine the **noncovalent interaction** between one H₂O and one CO₂ molecule in a small model. The work goes beyond checking that ORCA runs by testing three connected questions:

1. **Distance:** Does the approach show an attractive region and short-range repulsion?
2. **Orientation:** At the same distance, does it matter whether a CO₂ O or its C faces the water O?
3. **Reliability:** How much does a small basis and basis-set superposition error (BSSE) exaggerate the T-shaped well, and how does its counterpoise-corrected curve change?

The model contains **one molecule of each kind**, in vacuum, neutral and singlet, with specified internal geometries and orientations. These are **static electronic-structure calculations**. The model does not include a Cu-BTC crystal, many molecules in a real gas or solution, or adsorption uptake as a function of temperature and pressure.

## 2. Theory and energy definitions

[Organic-chemistry intermolecular forces](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules) include electrostatics, dispersion, and hydrogen bonding. Linear CO₂ has zero net dipole, but still has an internal charge distribution and a quadrupole, so orientation matters. ORCA approximates electronic energy at each geometry with `B3LYP` DFT and adds a `D4` dispersion correction. **The curves are differences between total calculated energies, not dispersion-only curves.** [ORCA D4 documentation](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html)

```text
Before correction: V(R) = E(water+CO₂; R) − E(water) − E(CO₂)
After CP: V_CP(R) = E(water+CO₂; R) − E(water | ghost CO₂) − E(CO₂ | ghost water)
```

We hold the monomers' internal geometries fixed, vary the water O–CO₂ C distance `R`, and run a **separate single-point (SP) calculation at each sample**. `V < 0` means the combined arrangement has lower calculated energy than the isolated monomers under those settings. The low region produced by attraction and short-range repulsion is an **energy well**. Its minimum balances radial force **at that fixed orientation**; it does not mean a molecule sits motionless there at finite temperature. The [beginner's theory guide](theory/README.en.md) explains basis sets, BSSE, ghost atoms, and CP from the start.

## 3. Cumulative calculation record

| Record | Controlled change | Saved result |
| --- | --- | --- |
| Geometry optimization | Optimize water, CO₂, and one complex separately | [`energies.csv`](results/energies.csv), [complex XYZ](results/water_co2.xyz) |
| One-orientation distance scan | 12 water O–near CO₂ O distances, with water H atoms toward CO₂ | [Curve](results/distance_scan.png), [CSV](results/distance_scan.csv) |
| Orientation comparison | Hold water H away; rotate CO₂ between end-on and T-shaped. Both curves use **water O–CO₂ C** distance | [Two curves](results/orientation_scan.png), [CSV](results/orientation_scan.csv) |
| Basis and BSSE | At one T-shaped geometry, `R = 2.70 Å`, compare `def2-SVP`, `def2-TZVP`, and `def2-TZVPD` before and after CP | [Comparison figure](results/bsse_basis.png), [CSV](results/bsse_basis.csv) |
| **T-shaped CP curve** | Apply `def2-TZVPD` and CP across several distances in that orientation | [Curve above](results/cp_curve.png), [CSV](results/cp_curve.csv), [approach video](results/approach_static_scan.mp4) |

Before comparing numbers across rows, check whether the **distance definition, water orientation, and basis set** are the same. The main conclusion uses the **same T-shaped arrangement** in the last two records.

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

![Water–CO₂ approach through independent distance calculations](results/approach_static_scan.gif)

[Open MP4 video](results/approach_static_scan.mp4) · [Animation source](animate_approach.py)

The apparent motion of CO₂ toward water **plays the sampled geometries in sequence** as an explanation. It is **not** a real-time collision or a molecular-dynamics (MD) trajectory with velocities. Each frame corresponds to an independent ORCA single-point calculation; the dot below shows that frame's CP-corrected energy. The animation connects the picture of approaching molecules with attraction and short-range repulsion on the graph.

Each frame follows the same recipe: **fix the water coordinates → translate all of CO₂ to distance `R` → calculate the complex, water with ghost CO₂, and CO₂ with ghost water → plot the CP energy**. We repeat this for several distances and play those geometries in order. No atoms are launched and no post-collision trajectory is predicted. [Time integration in actual MD](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html) is a separate calculation.

## 6. Conclusion and open questions

**Conclusion** · Short-range repulsion and an intermediate-distance energy well remain after CP correction for this fixed T-shaped arrangement. The lowest `def2-TZVPD` sampled point is `R = 2.8 Å`, `−10.886 kJ/mol`; CP makes binding `0.216 kJ/mol` less favorable there. This is a conclusion about an **electronic-energy curve under the stated conditions**, not evidence that two molecules collide and stop at that distance or that Cu-BTC adsorbs CO₂ with this energy.

**Limitations** · Internal monomer geometries and the T-shaped orientation are fixed. The three-basis comparison was done at one `R = 2.70 Å` point; the CP curve uses only `def2-TZVPD`. We did not scan all rotation angles, reoptimize geometry, calculate vibrations or zero-point energy, include temperature and entropy or solvent, test other functionals, or statistically sample many molecules. These numbers are neither experimental adsorption heats nor Cu-BTC CO₂ uptake predictions.

**Next steps** · Optimize the T-shaped region and calculate frequencies to confirm a local minimum, then apply CP to other CO₂ angles to expand the energy surface. Modeling Cu-BTC needs a separate crystal model including copper binding sites.

## 7. Reproduction and sources

On Windows PowerShell with quantum-chemistry ORCA 7.0 installed, run the following. On another PC, set `ORCA_BIN` to the executable's full path.

```powershell
py -3 -m pip install -r requirements-plot.txt
py -3 scan_cp_curve.py
py -3 plot_cp_curve.py
py -3 -m pip install -r requirements-animation.txt
py -3 animate_approach.py
```

- **Data provenance:** Initial coordinates were chosen in this repository's [`inputs/`](inputs/). Optimized [water](results/water_opt.xyz) and [CO₂](results/co2_opt.xyz) coordinates support later calculations. Every complex and ghost-monomer energy in the CP curve can be traced through the [CSV](results/cp_curve.csv) and [ORCA output excerpts](results/cp_curve_output_excerpts.txt). No literature numbers were copied into the CSV. Large raw ORCA outputs remain under local `runs/` and are excluded from Git.
- **Theory:** [DFT, basis sets, and BSSE from the beginning](theory/README.en.md), [ORCA 7.0 counterpoise](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html), [ORCA D4](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html).
- **Comparison paper:** [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) — water–CO₂ potential-energy surface across orientations.

---

**H₂O···CO₂ DFT research notebook** · Current calculations, figures, and interpretation accumulate in one document · [한국어](README.md) · [Back to top](#top)
