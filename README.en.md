<a id="top"></a>

# H₂O···CO₂ | DFT research note

> **Research question** · How much of the previous T-shaped H₂O···CO₂ energy of `−20.780 kJ/mol` reflects a small basis set? How does counterpoise correction and a larger basis change it?

`ORCA 7.0.0` · `B3LYP-D4/def2-SVP` · `Python 3.13.1` · `Matplotlib 3.10.3` · `Git/GitHub`

**One-line conclusion** · At the same T-shaped coordinates, `def2-SVP` changes from `−20.780` to `−12.580 kJ/mol` after CP; the larger `def2-TZVPD` gives `−10.315 kJ/mol` after CP.

[Theory from the beginning](theory/README.en.md) · [한국어](README.md) · [BSSE comparison data](results/bsse_basis.csv) · [Earlier orientation plot](results/orientation_scan.png) · [Calculation code](compare_bsse_basis.py)

![T-shaped water–carbon dioxide energy before and after BSSE correction with three basis sets](results/bsse_basis.png)

## 1. Research aim

An earlier experiment held water fixed and rotated CO₂ by 90°, finding a deep energy well for the T-shaped arrangement. But that energy used the small `def2-SVP` basis **without BSSE correction**. Here we hold **the same T-shaped geometry fixed** and compare three basis sets, before and after Boys–Bernardi counterpoise (CP) correction. A [separate beginner's theory guide](theory/README.en.md) explains every term.

Our hypothesis: with a small basis set, the complex gains an unfair numerical advantage by borrowing functions from both molecules. CP should make the overly negative interaction energy less negative, and its correction should shrink with larger basis sets. This tests method sensitivity at **one fixed geometry**, not uptake in real gases, liquids, or Cu-BTC.

## 2. Theory

**BSSE in one sentence:** In the complex, each molecule's electrons can use basis functions centered on the other molecule, giving the complex an artificial advantage when the basis is small. **CP correction** calculates each isolated monomer again with its partner represented by **ghost atoms** that provide basis functions but no nuclei or electrons. The equations, ORCA's `O:` notation, and basis-set ideas are explained step by step in the [beginner's guide](theory/README.en.md). [Official ORCA explanation](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html)

[Organic chemistry describes intermolecular noncovalent interactions](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules) through electrostatics, dispersion, and hydrogen bonding. Water is bent and polar. Linear CO₂ has **zero net dipole**, yet it has an internal charge distribution and a quadrupole. [Wheatley and Harvey](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) highlight electrostatic attraction between water O and CO₂ C in a favorable near T-shaped geometry. Thus this is **not an isolated measurement of dispersion**.

For each arrangement of nuclei, ORCA approximates the energy using `B3LYP` density functional theory (DFT) and adds a `D4` dispersion correction. `def2-SVP` is the electronic basis set. The [ORCA manual](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html) confirms that **D4 is already included in the final energy**. Our observable is a **total-energy difference** combining multiple physical effects. We did not perform an energy-decomposition analysis that assigns fractions to individual forces or bond types.

At each fixed separation we calculate a single-point energy `E(R)` and subtract isolated-monomer energies computed at the **same fixed internal geometries**:

```text
V(R) = E(H₂O···CO₂; R) − E(H₂O) − E(CO₂)
```

This gives a **fixed-orientation interaction-energy curve**. `V(R) < 0` means the combined arrangement at that separation has lower calculated energy than the isolated molecules. It is not a temperature-dependent free energy, an experimental heat of adsorption, or the reaction energy for `CO₂ + H₂O → H₂CO₃`.

### Why does the plot have a “stable” region?

Yes: strong repulsion at very short range, a lower-energy region at intermediate distance, and an approach toward zero far away resemble a familiar **intermolecular potential-energy well**. The radial force is `F_R = −dV/dR`; at a minimum, attraction and repulsion balance **along that constrained direction**. Rotation, movement of water, or temperature may favor a different arrangement. These are ORCA DFT-D4 single-point results, not a fitted Lennard–Jones formula.

## 3. Conditions and reproduction

### Current experiment: basis-set and BSSE comparison at one T-shaped geometry

| Held fixed | Varied |
| --- | --- |
| T-shaped geometry at water O–CO₂ C distance `2.70 Å`, water H atoms away from CO₂. **All nuclear positions identical** in monomer and complex jobs | Three basis sets: `def2-SVP`, `def2-TZVP`, `def2-TZVPD` |
| `B3LYP D4 TightSCF SP`, neutral singlet, vacuum; single-point energies without reoptimization | For each basis, two ordinary monomer jobs and two monomer jobs with the partner as **ghost atoms**, giving before- and after-CP values |

We ran **five ORCA jobs per basis set** (one complex, two ordinary monomers, two ghost-partner monomers), 15 in total. [`compare_bsse_basis.py`](compare_bsse_basis.py) creates the inputs, [results CSV](results/bsse_basis.csv), and [output excerpts](results/bsse_basis_output_excerpts.txt). [`plot_bsse_basis.py`](plot_bsse_basis.py) creates the figure above.

```powershell
py -3 compare_bsse_basis.py
py -3 plot_bsse_basis.py
```

### Earlier experiment: CO₂ orientation comparison

| Item | Condition |
| --- | --- |
| Common distance | Water O–CO₂ C distance `R` for both curves |
| Common arrangement | Water O at the origin, water H atoms fixed away from CO₂ (`−z`); CO₂ C at `R` on `+z` |
| End-on `end_on` | CO₂ axis parallel to the approach axis; its O is nearest the water O (`O···O=C=O`) |
| T-shaped `t_shaped` | CO₂ axis perpendicular to the approach axis; its C faces the water O |
| Sampled distances | 13 shared distances from 2.6 to 8.0 Å; additional T-shaped points at 2.0, 2.2, 2.4, 2.5, 2.65, 2.70, and 2.75 Å to resolve the well |
| Held fixed | Internal monomer geometries, water orientation, neutral singlet state, vacuum, `B3LYP D4 def2-SVP TightSCF SP` |

Run [`scan_orientation.py`](scan_orientation.py) to compute two isolated-monomer references and each orientation's single-point energies. It writes a [CSV](results/orientation_scan.csv), [reference CSV](results/orientation_scan_references.csv), and [ORCA output excerpts](results/orientation_scan_output_excerpts.txt). [`plot_orientation_scan.py`](plot_orientation_scan.py) creates the comparison plot.

```powershell
py -3 scan_orientation.py
py -3 plot_orientation_scan.py
```

### Earlier experiment: one-orientation distance scan

| Item | Condition held or varied |
| --- | --- |
| Molecules | One optimized H₂O and one optimized CO₂; six atoms total. [Water coordinates](results/water_opt.xyz), [CO₂ coordinates](results/co2_opt.xyz) |
| Orientation | Water O at the origin with water H atoms toward `+z`; nearest CO₂ O at `R` on `+z`. The molecules share a fixed axial orientation |
| Varied quantity | Water O–nearest CO₂ O distance `R`: 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.5, 4.0, 5.0, 6.0, 8.0 Å |
| Held fixed | Internal bond lengths and angles, relative orientation, neutral charge, singlet spin state, vacuum, and calculation method |
| ORCA input | `! B3LYP D4 def2-SVP TightSCF SP` · `SP` calculates energy at the supplied coordinates without geometry optimization |
| Energy reference | Both isolated monomers recalculated as single points with **the same fixed geometries and method** used in the scan |

Run `py -3 scan_distance.py` to generate ORCA inputs, execute the calculations, and save [`distance_scan.csv`](results/distance_scan.csv). Run `py -3 plot_distance_scan.py` to create PNG and SVG plots from the CSV. Raw ORCA outputs remain under local `runs/distance_scan/` and are excluded from Git. On another PC, install quantum-chemistry ORCA and set `ORCA_BIN` to its executable's full path.

The isolated-monomer reference energies are in [the reference CSV](results/distance_scan_references.csv). Final ORCA energies and normal-termination markers for all 14 jobs (two references plus 12 distances) are preserved in [output excerpts](results/distance_scan_output_excerpts.txt).

## 4. Results and interpretation

### Current experiment: effect of basis and CP

| Basis set | Before CP | After CP | BSSE shift |
| --- | ---: | ---: | ---: |
| `def2-SVP` | −20.780 | −12.580 | **+8.200 kJ/mol** |
| `def2-TZVP` | −12.975 | −11.904 | +1.071 kJ/mol |
| `def2-TZVPD` | −10.546 | −10.315 | +0.231 kJ/mol |

**Observation:** CP makes the small-basis `def2-SVP` energy **8.200 kJ/mol less negative**. The CP shift shrinks with larger bases. Yet `−12.580` and `−10.315 kJ/mol` still differ after CP, so **correcting BSSE does not eliminate all basis-set dependence**. These are all **single-point calculations at one identical geometry**. A value close to the [roughly `−11.8 kJ/mol` published result](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) does not validate accuracy because the methods and geometries differ.

### Earlier experiment: comparison at a common distance

![End-on and T-shaped water–carbon dioxide energy curves](results/orientation_scan.png)

| Water O–CO₂ C distance `R` | End-on | T-shaped |
| ---: | ---: | ---: |
| 2.6 Å | +745.226 kJ/mol | −20.374 kJ/mol |
| **2.70 Å** | — | **−20.780 kJ/mol (lowest T-shaped sample)** |
| 3.0 Å | +176.459 kJ/mol | −18.097 kJ/mol |
| 4.0 Å | +2.952 kJ/mol | −5.501 kJ/mol |
| 8.0 Å | +0.259 kJ/mol | −0.252 kJ/mol |

The end-on arrangement remained positive throughout the sampled 2.6–8.0 Å range **with the water orientation fixed in that scan**. The T-shaped arrangement is repulsive at 2.0 Å (`+42.120 kJ/mol`), forms a negative well at intermediate distance, and has its lowest sampled point at 2.70 Å. **At the same `R = 4.0 Å`**, end-on is `+2.952` while T-shaped is `−5.501 kJ/mol`. Distance alone is insufficient; **orientation matters**. All values are in the [full CSV](results/orientation_scan.csv).

At the same `R`, the near CO₂ O in the end-on arrangement protrudes about **1.16 Å** toward water relative to the C. In the T-shaped arrangement, both CO₂ O atoms sit to the sides. Thus the curves differ because **nearest-atom distances and charge distributions both change with orientation**. A total-energy curve alone cannot separate electrostatic and dispersion contributions.

This earlier T-shaped minimum used `def2-SVP` **without BSSE correction**. The new calculations above show a `+8.200 kJ/mol` CP shift at the same geometry. Thus `−20.780 kJ/mol` must not be taken directly as a quantitative binding energy. We corrected **one point near the well bottom**, not every point on the curve.

### Earlier experiment: one-orientation distance scan

![Earlier fixed-orientation distance curve](results/distance_scan.png)

| Water O–nearest CO₂ O distance `R` | Interaction energy `V(R)` | Observation |
| ---: | ---: | --- |
| 2.0 Å | +154.378 kJ/mol | Strong short-range repulsion |
| 2.6 Å | −2.233 kJ/mol | First negative sampled point |
| **3.0 Å** | **−10.780 kJ/mol** | **Lowest of the 12 sampled points** |
| 4.0 Å | −4.280 kJ/mol | Attraction weakens with distance |
| 8.0 Å | −0.367 kJ/mol | Approaches zero but is not exactly zero |

All 12 calculated values are in the [CSV](results/distance_scan.csv). It also records the difference between D4 correction terms, which is **not a pure intermolecular dispersion binding energy**. The plotted dots are **actual ORCA calculations**; lines merely connect the samples for readability. The lowest *sampled* point is not necessarily the exact continuous minimum, and 8.0 Å is not infinite separation.

In the earlier scan, **water H atoms pointed toward CO₂ (`+z`)** and the distance was **water O to nearest CO₂ O**. In the subsequent orientation comparison, water H atoms pointed away, and the distance is **water O to CO₂ C**. Thus the earlier `−10.780 kJ/mol` well must **not be overlaid as though it were the same end-on condition**. The change upon flipping water further illustrates orientation dependence.

### Relation to the previous geometry optimization

| Calculation | What could change | Result |
| --- | --- | --- |
| Previous [`run.py`](run.py) | Coordinates of all six atoms optimized together | `ΔE = −10.946 kJ/mol` · [CSV](results/energies.csv) · [optimized structure](results/water_co2.xyz) |
| New [`scan_distance.py`](scan_distance.py) | Internal geometry and orientation fixed; `R` changed across 12 values | Plot above and [CSV](results/distance_scan.csv) |

These are **different computational conditions**. We did not place the optimized-complex result on the rigid-scan curve. [Output excerpts](results/orca-output-excerpts.txt) preserve the previous final energies and D4 terms. The difference between those D4 terms was `−2.510 kJ/mol`, but that too is not an isolated intermolecular dispersion measurement.

## 5. Conclusion, limitations, and next steps

**Conclusion** · The earlier orientation scan showed a favorable T-shaped well, but its `−20.780 kJ/mol` bottom was substantially exaggerated with the small uncorrected basis. **At the same coordinates**, CP-corrected energies are `−12.580` with `def2-SVP`, `−11.904` with `def2-TZVP`, and `−10.315 kJ/mol` with `def2-TZVPD`. The CP shift falls from `+8.200` to `+1.071` to `+0.231 kJ/mol`; that is the direct finding of this experiment.

**Limitations** · The CP and basis comparison covers **one T-shaped geometry**. We did not reoptimize the geometry for each basis or CP-correct every point on the distance curve. Functional error, vibrations and zero-point energy, temperature and entropy, solvent, other rotation angles, and many-molecule sampling remain untested. The roughly `−11.8 kJ/mol` of [Wheatley and Harvey (2011)](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) is a **reference from different structures and methods**, not the exact answer for our curve.

**Next steps** · Recalculate distances around the T-shaped minimum with a larger basis and CP to make a **corrected curve**, then explore intermediate CO₂ angles, geometry optimization, and frequencies. Studying Cu-BTC adsorption requires a separate model containing the crystal and copper binding sites, plus many CO₂/H₂O configurations.

## 6. Data provenance and references

- **Data generated here:** The original [inputs](inputs/) used example starting coordinates chosen for this project. Optimized monomer coordinates are preserved as [H₂O](results/water_opt.xyz) and [CO₂](results/co2_opt.xyz). The five energies behind each CP comparison are traceable in [`bsse_basis.csv`](results/bsse_basis.csv) and [ORCA output excerpts](results/bsse_basis_output_excerpts.txt). The earlier [orientation comparison](results/orientation_scan.csv) and [one-orientation distance scan](results/distance_scan.csv) were also computed here. No literature numbers were copied into the CSV.
- **Theory from the beginning:** [DFT, basis sets, BSSE, and ghost atoms](theory/README.en.md). Primary explanations: [OpenStax intermolecular interactions](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules), [ORCA 7.0 counterpoise](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html), and [D4 manual](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html).
- **Papers to read:** [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) — water–CO₂ potential-energy surface across orientations and separations; [Kieninger & Ventura, computational study of the water–CO₂ complex](https://www.sciencedirect.com/science/article/pii/S0166128096047707) — comparison of computational structures and energies.
- **Future structure sources:** [NIST CCCBDB](https://cccbdb.nist.gov/geometries.asp) and [PubChem 3D structures](https://pubchem.ncbi.nlm.nih.gov/docs/3d-structure-viewer) may supply starting geometries for follow-up work. They were not used for these inputs.

---

**H₂O···CO₂ DFT research note** · Data generated from local ORCA 7.0 outputs · [한국어](README.md) · [Back to top](#top)
