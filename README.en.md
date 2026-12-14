<a id="top"></a>

# H₂O···CO₂ | DFT research note

> **Research question** · As one water and one CO₂ molecule approach in a chosen orientation, how does their calculated energy change? Is there a separation where the combined arrangement is lower in energy than the isolated molecules?

`ORCA 7.0.0` · `B3LYP-D4/def2-SVP` · `Python 3.13.1` · `Matplotlib 3.10.3` · `Git/GitHub`

**One-line conclusion** · For this fixed orientation, 3.0 Å was the lowest of 12 sampled points (`−10.780 kJ/mol`); 2.0 Å was strongly repulsive (`+154.378 kJ/mol`).

[한국어](README.md) · [Distance-energy plot](results/distance_scan.png) · [Scan data](results/distance_scan.csv) · [Inputs](inputs/) · [Scan code](scan_distance.py)

![Water–carbon dioxide interaction energy versus separation](results/distance_scan.png)

## 1. Research aim

This is a **small computational experiment beyond an installation check**. First, we optimized H₂O, CO₂, and an H₂O···CO₂ complex separately to obtain an association-energy difference. We then kept the molecules' **internal geometries and relative orientation fixed** and changed only `R`, the distance from the water O to the nearest CO₂ O, calculating how the energy changes along that approach.

Our hypothesis was that the interaction energy would approach zero at large separation, become negative at a favorable intermediate separation, and rise sharply at very short range as electron clouds overlap. This concerns a **one-orientation cut through a potential-energy surface**. It is not a hypothesis about uptake in real gases, liquids, or Cu-BTC.

## 2. Theory

[Organic chemistry describes intermolecular noncovalent interactions](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules) through electrostatics, dispersion, and hydrogen bonding. Water is bent and polar. Linear CO₂ has **zero net dipole**, yet it has an internal charge distribution and a quadrupole. [Wheatley and Harvey](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) highlight electrostatic attraction between water O and CO₂ C in a favorable near T-shaped geometry. Thus this is **not an isolated measurement of dispersion**.

For each arrangement of nuclei, ORCA approximates the energy using `B3LYP` density functional theory (DFT) and adds a `D4` dispersion correction. `def2-SVP` is the electronic basis set. The [ORCA manual](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html) confirms that **D4 is already included in the final energy**. Our observable is a **total-energy difference** combining multiple physical effects. We did not perform an energy-decomposition analysis that assigns fractions to individual forces or bond types.

At each fixed separation we calculate a single-point energy `E(R)` and subtract isolated-monomer energies computed at the **same fixed internal geometries**:

```text
V(R) = E(H₂O···CO₂; R) − E(H₂O) − E(CO₂)
```

This gives a **fixed-orientation interaction-energy curve**. `V(R) < 0` means the combined arrangement at that separation has lower calculated energy than the isolated molecules. It is not a temperature-dependent free energy, an experimental heat of adsorption, or the reaction energy for `CO₂ + H₂O → H₂CO₃`.

## 3. Conditions and reproduction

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

### Distance scan

| Water O–nearest CO₂ O distance `R` | Interaction energy `V(R)` | Observation |
| ---: | ---: | --- |
| 2.0 Å | +154.378 kJ/mol | Strong short-range repulsion |
| 2.6 Å | −2.233 kJ/mol | First negative sampled point |
| **3.0 Å** | **−10.780 kJ/mol** | **Lowest of the 12 sampled points** |
| 4.0 Å | −4.280 kJ/mol | Attraction weakens with distance |
| 8.0 Å | −0.367 kJ/mol | Approaches zero but is not exactly zero |

All 12 calculated values are in the [CSV](results/distance_scan.csv). It also records the difference between D4 correction terms, which is **not a pure intermolecular dispersion binding energy**. The plotted dots are **actual ORCA calculations**; lines merely connect the samples for readability. The lowest *sampled* point is not necessarily the exact continuous minimum, and 8.0 Å is not infinite separation.

### Relation to the previous geometry optimization

| Calculation | What could change | Result |
| --- | --- | --- |
| Previous [`run.py`](run.py) | Coordinates of all six atoms optimized together | `ΔE = −10.946 kJ/mol` · [CSV](results/energies.csv) · [optimized structure](results/water_co2.xyz) |
| New [`scan_distance.py`](scan_distance.py) | Internal geometry and orientation fixed; `R` changed across 12 values | Plot above and [CSV](results/distance_scan.csv) |

These are **different computational conditions**. We did not place the optimized-complex result on the rigid-scan curve. [Output excerpts](results/orca-output-excerpts.txt) preserve the previous final energies and D4 terms. The difference between those D4 terms was `−2.510 kJ/mol`, but that too is not an isolated intermolecular dispersion measurement.

## 5. Conclusion, limitations, and next steps

**Conclusion** · In line with the hypothesis, this fixed-orientation curve shows **short-range repulsion**, an **intermediate-distance energy well**, and a **trend toward zero at longer distance**. The lowest *sampled* point is `R = 3.0 Å`, `V = −10.780 kJ/mol`. For these settings, the calculated energy of the combined molecules is lower than that of the isolated molecules at some separations. That is the direct conclusion supported by this experiment.

**Limitations** · This is a **one-orientation, fixed-internal-geometry, vacuum** cut for one molecule of each kind. We did not search other orientations, correct for basis-set superposition error (BSSE), test larger basis sets, calculate vibrational frequencies or zero-point energy, add temperature and entropy or solvent, or sample many-molecule configurations. [Wheatley and Harvey (2011)](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) examined multiple orientations and reported a theoretical interaction energy of roughly `−11.8 kJ/mol` near a favorable T-shaped arrangement. Their value uses **different structures and methods**; it is a reference, not the correct line for this curve.

**Next steps** · Scan several rotated CO₂ orientations, optimize candidate structures, confirm minima with frequencies, and evaluate BSSE and basis-set dependence. Studying Cu-BTC adsorption requires a separate model containing the crystal and copper binding sites, plus many CO₂/H₂O configurations.

## 6. Data provenance and references

- **Data generated here:** The original [inputs](inputs/) used example starting coordinates chosen for this project. Optimized monomer coordinates from ORCA are preserved as [H₂O](results/water_opt.xyz) and [CO₂](results/co2_opt.xyz). [`scan_distance.py`](scan_distance.py) generated the new coordinates and energies, traceable through the [reference values](results/distance_scan_references.csv) and [output excerpts](results/distance_scan_output_excerpts.txt); no literature numbers were copied into the CSV.
- **Theory:** [OpenStax *Organic Chemistry* §2.12, intermolecular interactions](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules); [ORCA 7.0 D4 manual](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html); [ORCA single-point-energy guide](https://www.faccts.de/docs/orca/7.0/tutorials/prop/single_point.html).
- **Papers to read:** [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) — water–CO₂ potential-energy surface across orientations and separations; [Kieninger & Ventura, computational study of the water–CO₂ complex](https://www.sciencedirect.com/science/article/pii/S0166128096047707) — comparison of computational structures and energies.
- **Future structure sources:** [NIST CCCBDB](https://cccbdb.nist.gov/geometries.asp) and [PubChem 3D structures](https://pubchem.ncbi.nlm.nih.gov/docs/3d-structure-viewer) may supply starting geometries for follow-up work. They were not used for these inputs.

---

**H₂O···CO₂ DFT research note** · Data generated from local ORCA 7.0 outputs · [한국어](README.md) · [Back to top](#top)
