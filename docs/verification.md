# Comparison between CalculiX and numgeo

All tests use the same constants, initial states and increments in both programs. The constants are those of the [examples](../example). [decks.py](../benchmarks/decks.py) and [strip.py](../benchmarks/strip.py) write the input files, [evaluate.py](../benchmarks/evaluate.py) compares the results.

## Element tests

The specimen is a cube with an edge length of 1 m, modelled with two C3D8 elements in CalculiX and one `u8-solid-3d` element in numgeo. The initial stress is isotropic with 100 kPa, the void ratio is 0.80.

![Element tests](figures/element-tests.svg)

The largest difference of any stress component is 0.005 kPa over all increments and all 16 integration points, at stresses up to 1577 kPa. This is the number of printed digits. The 23 tests are:

| Test | Path | Increments |
|---|---|---|
| `oed` | Oedometric compression with unloading and reloading | 1200 |
| `tcd` | Drained triaxial compression with unloading and reloading | 1200 |
| `tcu` | Triaxial compression at constant volume with unloading and reloading | 1200 |
| `dss` | Cyclic simple shear at constant volume, ten reversals at a shear strain of ±0.15 % | 2000 |
| `mix` | Three strain paths with all six components | 1200 |
| `mix-er` | As `mix`, Euler-Richardson and both projections of the stress | 1200 |

`oed` to `mix` are calculated with Hypo-IGS, Hypo-ISA and Hypo-GIS, and with the explicit update of Hypo-ISA (`-explicit`). `mix-er` is calculated with the three models.

## Strip load

A flexible strip load with a width of 1 m acts on a layer of dry sand with a thickness of 3 m, with a surcharge of 20 kPa on the surface. Half of the system is modelled in plane strain with 99 elements (C3D8 and `u8-solid-3d`). The load increases to 100 kPa, decreases to 20 kPa and increases to 150 kPa in 300 increments.

![Strip load](figures/strip.svg)

| Model | Settlement at 100 kPa | at 20 kPa | at 150 kPa | Largest difference |
|---|---|---|---|---|
| Hypo-IGS | 9.98 mm | 8.66 mm | 10.64 mm | 0.00005 mm |
| Hypo-ISA | 7.26 mm | 6.39 mm | 13.18 mm | 0.0001 mm |
| Hypo-ISA, explicit | 7.26 mm | 6.39 mm | 13.18 mm | 0.0011 mm |
| Hypo-GIS | 10.05 mm | 8.81 mm | 11.06 mm | 0.0006 mm |

The settlements are those at the centre. The last column is the largest difference of the displacement at the surface over all increments. The explicit update of Hypo-ISA requires a coarser tolerance of the equilibrium iterations, see below.

## Explicit and implicit update of Hypo-ISA

The implicit return mapping of the intergranular strain is the default, as in numgeo. The previous versions used the explicit update, which is still available with `isa_update = 0`. With the explicit update, the stress jumps at the yield surface of the intergranular strain, and the result depends on the size of the increments. The implicit update avoids both at the material point.

![Explicit and implicit update](figures/isa-update.svg)

| Material point, Karlsruhe fine sand | explicit | implicit |
|---|---|---|
| Mean effective stress after 2 % axial strain, 200 to 80000 increments | 454 to 569 kPa | 446.5 to 446.6 kPa |
| Largest change of the stress if one increment is enlarged by 5·10⁻⁷ | 82 kPa | 0.13 kPa |

Both rows are calculated with forward Euler, see [isa_update.py](../benchmarks/isa_update.py). The boundary value problems below were calculated with numgeo. Their input files are not part of the repository.

**Exact solution.** The evolution equations can be solved in closed form for a strain path along one direction with reversals. With increments of 10⁻⁶, the largest error of **h** is 0.5 % of R with the explicit and 0.1 % of R with the implicit update (β = 15). Both errors decrease linearly with the size of the increments.

**Admissible states.** The updated **c** lies between the old **c** and its limit R/2, and **h** lies on the yield surface. The implicit update therefore satisfies |**c**| ≤ R/2 and |**h**| ≤ R without a correction, and the plastic multiplier is never negative. The explicit update divides by 1 + **N**:**c̄**, which can vanish or become negative for β<sub>hmax</sub> > 2. Along the strain paths of 80 elements below the foundation described below, it produced more than 1000 negative plastic multipliers and had to correct the state. With the implicit update there was none in 487000 plastic subincrements.

**Accuracy.** The strain paths of elements in two boundary value problems were integrated again with both updates and with an independent program. This program solves the rate equations with an adaptive Runge–Kutta scheme and a very small viscosity (10⁻⁵). The table lists the difference of the stress to this reference in % of the mean stress, for the constants of Karlsruhe fine sand (β<sub>hmax</sub> = 15). The range covers the calculations, 90 % of the elements are below the second value:

| Strain paths | Subincrements | explicit, median | explicit, 90 % | implicit, median | implicit, 90 % |
|---|---|---|---|---|---|
| Strip load, four calculations with 55 elements each | 10⁻⁶ (as in the kernel) | 1.6 to 20 | 43 to 113 | 0.04 to 0.8 | 0.2 to 36 |
| | 10⁻⁷ | 0.1 to 20 | 7 to 48 | 0.01 to 0.2 | 0.1 to 2.3 |
| Foundation on saturated soil, six calculations with 80 elements each | 10⁻⁶ (as in the kernel) | 38 to 136 | 158 to 316 | 0.04 to 13 | 0.1 to 83 |
| | 10⁻⁷ | 2 to 33 | 13 to 107 | 0.02 to 0.4 | 0.1 to 18 |

The implicit update approaches the reference with smaller subincrements, the explicit update does not do so reliably.

**Influence of β<sub>hmax</sub>.** The rate equations can become singular for β<sub>hmax</sub> > 2. The larger the value, the more the updates differ. Settlement of a strip load at 100 kPa:

| β<sub>hmax</sub> | 0.9 | 1.5 | 3 | 4.5 | 6 | 10 | 15 |
|---|---|---|---|---|---|---|---|
| explicit (mm) | 5.38 | 6.11 | 6.50 | 6.03 | 5.52 | 4.92 | 4.50 |
| implicit (mm) | 5.42 | 6.13 | 6.62 | 6.76 | 6.79 | 6.55 | 5.93 |

**Influence of the initial state.** For large β<sub>hmax</sub> the model itself reacts strongly to the initial intergranular strain. In these calculations **h** and **c** are vertical at the beginning, with |**h**| = 0.9 R and |**c**| = 0.45 R. A small horizontal component of **c** changes the settlement of the strip load more than the choice of the update (β<sub>hmax</sub> = 15):

| Horizontal component of **c** | −0.10 R | −0.05 R | −0.02 R | 0 | 0.02 R | 0.05 R | 0.10 R |
|---|---|---|---|---|---|---|---|
| explicit (mm) | 3.53 | 3.75 | 3.74 | 4.50 | 4.30 | 3.59 | 3.29 |
| implicit (mm) | 3.49 | 3.47 | 4.31 | 5.93 | 5.49 | 3.37 | 3.03 |

With β<sub>hmax</sub> = 3 the settlement stays between 6.5 and 6.6 mm. Vary the initial intergranular strain if β<sub>hmax</sub> is large.

**Convergence.** Rejected increments and iterations of the strip load with ten load cycles, automatic increments and a tolerance of 10⁻⁴:

| β<sub>hmax</sub> | explicit | implicit |
|---|---|---|
| 3 | 51 rejected, 2664 iterations | 0 rejected, 1297 iterations |
| 15 | 84 rejected, 4358 iterations | 15 rejected, 1931 iterations |

If the strip load starts with exactly |**h**| = R, 86 (explicit) and 46 (implicit) increments are rejected. The settlement is then 3.8 mm (explicit) and 5.8 mm (implicit). The weight of a foundation on saturated soil could be applied in a single step only with the implicit update and |**h**| = 0.9 R.

**Liquefaction at the material point.** 432 undrained cyclic triaxial tests with up to 100 cycles were simulated: two sands (Karlsruhe fine sand, β<sub>hmax</sub> = 15, and Ottawa F-65 sand, β<sub>hmax</sub> = 3), three densities, three amplitudes, two initial pressures, three strain increments, both integrators and both updates. 19 calculations with both updates were stopped by a time limit of 80 s, the others reached the last cycle or the strain limit. The implicit update never requested a smaller increment, the explicit update did so in 6 calculations (β<sub>hmax</sub> = 15, Euler–Richardson). For Ottawa sand, the number of cycles until the mean effective stress falls below 5 % of its initial value is the same. For Karlsruhe fine sand, it depends on the strain increment and the integrator with the explicit update:

| D<sub>r</sub>, p<sub>0</sub>, q<sup>ampl</sup>/p<sub>0</sub> | explicit | implicit |
|---|---|---|
| 0.25, 50 kPa, 0.3 | 20 to 32 cycles | 25 to 26 cycles |
| 0.50, 50 kPa, 0.3 | 14 to 55 cycles | 36 to 39 cycles |
| 0.50, 200 kPa, 0.3 | 19 to 25 cycles | 19 to 20 cycles |
| 0.75, 50 kPa, 0.3 | 13 to 67 cycles | 49 to 59 cycles |
| 0.75, 200 kPa, 0.3 | 24 to 42 cycles | 33 to 36 cycles |
| 0.75, 50 kPa, 0.5 | 6 to 9 cycles | 8 cycles |

**Boundary value problems.**

| Problem | β<sub>hmax</sub> | Quantity | explicit | implicit |
|---|---|---|---|---|
| Anchor, cyclic pull-out | 15 | displacement in the first cycle | 0.355 mm | 0.349 mm |
| Monopile, lateral load | 15 | displacement of the head | 17.1 to 18.1 mm | 19.1 to 19.5 mm |
| Foundation on saturated soil | 15 | settlement after loading | 11.7 mm | 22.7 mm |
| Foundation, horizontal component of **c** ±0.05 R | 15 | settlement after loading | 10.7 to 11.3 mm | 16.6 to 18.8 mm |
| Centrifuge tests RPI3, KyU3, NCU3 and UCD3 of LEAP-UCD-2017, liquefaction of a slope | 3 | displacement of the surface after 25 s | 46.9, 24.4, 21.0 and 16.9 cm | 48.3, 24.4, 21.7 and 16.2 cm |
| Slope of RPI3 with Karlsruhe fine sand, 0.16 g and 0.30 g | 15 | displacement of the surface after 18 s | 19.9 and 35.3 cm | 45.4 and 51.9 cm |
| Slope of RPI3 with Ottawa F-65 sand, 0.32 g | 3 | displacement of the surface after 18 s | 57.2 cm | 58.2 cm |

The range for the monopile results from calculations with one, two and four threads and a tolerance of 10⁻².

The settlement of the foundation depends more on the size of the increments with the implicit update: 17.9, 20.7, 22.3 and 22.7 mm if the increments are halved three times. It is 11.4 to 11.7 mm with the explicit update. Along the strain paths, the explicit update overestimates the mean effective stress by 14 to 60 % (median), the implicit update by 0 to 4 %.

The centrifuge tests were calculated with an idealised motion of the base and without initial intergranular strain. They show the difference between the updates and are no validation. With forward Euler, no increment was rejected with either update. With Euler–Richardson, 417 increments of RPI3 were rejected with the explicit update and none with the implicit update until the end of the shaking.

**Liquefied slope with β<sub>hmax</sub> = 15.** The slope of the centrifuge test RPI3 was also calculated with the constants of Karlsruhe fine sand. The excess pore pressure reaches the initial effective stress. The tolerance of the equilibrium iterations is 10⁻². With forward Euler, no increment was rejected with either update. With Euler–Richardson and a peak acceleration of 0.30 g, the explicit update stagnated after 4.8 s with 1273 rejected increments and was stopped. The implicit update reached the end after 18 s without a rejected increment.

The strain paths of 46 elements from both calculations with 0.16 g were compared with the independent integration for the first 9 s. The error of the stress in % of the initial mean effective stress is the same until liquefaction begins after about 6 s. Its median between 7 and 9 s is 18 to 22 % for the explicit and 3 to 4 % for the implicit update.

The displacement of the slope depends on the time increment with both updates. After 10 s it is 6.8, 7.4 and 16.2 cm (explicit) and 24.0, 20.7 and 26.3 cm (implicit) for increments of 1, 2 and 4 ms. For β<sub>hmax</sub> = 3 the influence is small: with 2 and 10 ms, the displacement after 18 s is 46.9 and 47.0 cm (explicit) and 48.4 and 46.9 cm (implicit). Check the size of the time increment if β<sub>hmax</sub> is large.

The tolerance of the equilibrium iterations has a similar influence. With 10⁻⁴ instead of 10⁻², 0.16 g and increments of up to 2 ms, the displacement after 10 s increases from 7.4 to 12.9 cm (explicit) and from 20.7 to 27.8 cm (implicit). Until then 42 (explicit) and 26 (implicit) increments are rejected, with 10⁻² none.

**Computing time.** With forward Euler, one call of the implicit update takes 25 to 50 % longer. The centrifuge tests took 34 to 49 % longer, the calculations of the slope with stronger shaking, larger time increments or Karlsruhe fine sand 1.6 to 2.1 times as long. The equilibrium iterations saved can compensate this, as for the strip load.

**Calibration.** Six undrained cyclic triaxial tests on Karlsruhe fine sand were simulated with both updates. The deviation from the measured minimum of the mean effective stress per cycle is the same (24 % of the initial value). The axial strain at the end differs by a factor of up to 1.7. Check the constants if they were determined with the explicit update.

## Size of the increments with Hypo-IGS and Hypo-GIS

The update of the intergranular strain is also explicit with Hypo-IGS and Hypo-GIS. Its rate equation has no denominator that can vanish, and the rates of **h** and of the stress are continuous at the transition between loading and unloading. The tests of Hypo-ISA were repeated with the constants of Karlsruhe fine sand and two sets for Hypo-IGS: (a) m<sub>R</sub> = 2.2, m<sub>T</sub> = 1.1, R = 10⁻⁴, β<sub>R</sub> = 0.1, χ = 5.5 and (b) m<sub>R</sub> = 5, m<sub>T</sub> = 2, R = 10⁻⁴, β<sub>R</sub> = 0.5, χ = 6. The reference is an independent program with an adaptive Runge–Kutta scheme. The results converge with smaller increments, an implicit update is not necessary.

| Material point, forward Euler | Hypo-IGS (a) | Hypo-IGS (b) | Hypo-GIS |
|---|---|---|---|
| Mean effective stress after 2 % axial strain, 200 to 80000 increments | 398.2 kPa | 394.3 to 394.4 kPa | 396.4 kPa |
| Reference | 398.2 kPa | 394.3 kPa | 396.4 kPa |
| Largest change of the stress if one increment is enlarged by 5·10⁻⁷ | 0.04 kPa | 0.06 kPa | 0.03 kPa |

**Accuracy.** Error of the stress in % of the mean effective stress, for the slope in % of its initial value:

| Strain paths | Euler, median | Euler, largest | Euler–Richardson, median | Euler–Richardson, largest |
|---|---|---|---|---|
| 480 random paths, Hypo-IGS with random constants | 0.5 | 6.7 | 0.07 | 1.4 |
| 200 random paths, Hypo-GIS with random constants | 0.4 | 2.8 | 0.05 | 0.9 |
| Foundation on saturated soil, 80 elements, (a) and (b) | 3.1 and 2.2 | 5.1 and 3.5 | 0.2 and 0.1 | 0.5 and 0.3 |
| Liquefied slope, 46 elements, (a) and (b) | 1.1 and 0.7 | 29 and 15 | 0.2 and 0.1 | 8 and 3 |

For the slope, the median is that of the mean error over time, and the largest value is the largest error of any element at any time. With subincrements of 10⁻⁷ instead of 10⁻⁶, the error of forward Euler is about ten times smaller.

**Number of cycles.** 324 undrained cyclic triaxial tests with up to 100 cycles were simulated with Hypo-IGS and Hypo-GIS. No calculation was stopped, and no smaller increment was requested. Forward Euler slightly overestimates the accumulation, which adds up over many small cycles. Cycles until the mean effective stress falls below 30 % of its initial value (p<sub>0</sub> = 50 kPa, q<sup>ampl</sup>/p<sub>0</sub> = 0.3):

| Hypo-IGS | Euler, 10⁻⁶ | Euler, 1.25·10⁻⁷ | Euler–Richardson |
|---|---|---|---|
| (b), D<sub>r</sub> = 0.75 | 37.5 | 43 | 44.5 |
| (a), D<sub>r</sub> = 0.75 | 51.5 | 55.5 | 56.5 |
| (a), D<sub>r</sub> = 0.50 | 21 | 21.5 | 22 |

The implicit update of Hypo-ISA behaves in the same way: 49 cycles with forward Euler and 59 with Euler–Richardson until 5 % are reached (D<sub>r</sub> = 0.75). Use Euler–Richardson (`integrator = 2`) for calculations with many cycles.

**Boundary value problems.** The strip load, the anchor, the monopile, the foundation and the slope were calculated with Hypo-IGS, the strip load and the monopile also with Hypo-GIS. No increment was rejected. The settlement of the strip load at 100 kPa changes by 0.1 % (a) and 0.3 % (b) if the time increment is varied by a factor of 32, the settlement of the foundation by 0.2 % (a) with a factor of 4.

The slope reacts strongly to small differences just before it liquefies. With set (a) and 0.16 g, its displacement after 10 s is 5.8 to 13.2 cm in six calculations with forward Euler (increments of 1, 2 and 4 ms, tolerance of the equilibrium iterations 10⁻² and 10⁻⁴). With Euler–Richardson it is 3.9 to 6.1 cm, and 4.9 cm with both 2 and 4 ms if the tolerance is 10⁻⁴. The slope starts to move one load cycle later than in most calculations with forward Euler. Use Euler–Richardson and a tolerance of 10⁻⁴ if the soil liquefies.

## Repeat the calculations

```sh
python tests/run.py                                              # UMAT at the material point, GNU Fortran
python benchmarks/evaluate.py                                    # stored results
python benchmarks/evaluate.py --ccx CCX --numgeo NUMGEO --jobs 8 # both programs
python benchmarks/isa_update.py                                  # explicit and implicit update
python benchmarks/figures.py                                     # figures, matplotlib
```

The number of subincrements of the forward Euler scheme is the norm of the strain increment divided by 10⁻⁶, rounded down. If the quotient is an integer, the last digit of the strain increment decides on the number of subincrements. The tests avoid such increments. Otherwise the results of two programs differ by up to 0.4 kPa.
