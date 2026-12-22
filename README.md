# Hypoplasticity with Intergranular Strain Extensions for Abaqus and CalculiX

This repository provides a standalone Fortran implementation of the hypoplastic constitutive model according to von Wolffersdorff [1], including three small-strain extensions:

1. **IGS** — Intergranular Strain according to Niemunis and Herle [2]  
2. **ISA** — Intergranular Strain Anisotropy according to Fuentes et al. [3]  
3. **GIS** — Generalised Intergranular Strain according to Mugele et al. [4]  

The implementation is derived from the finite element code **numgeo** and exposes the model for use in **Abaqus** and **CalculiX** through a user material workflow (**UMAT**).

[CalculiX](docs/calculix.md) · [Abaqus](docs/abaqus.md) · [Comparison between CalculiX and numgeo](docs/verification.md)


## Background and scope of the implementation

The constitutive implementation used here originates from **numgeo** ([www.numgeo.de](https://www.numgeo.de/)), which is freely available for **academic and commercial use**.

For most users, the **easiest and most convenient way** to work with these material models is through **numgeo**, where:

- state variable initialisation is handled conveniently,
- material parameter input follows the documented numgeo format, and
- output requests for internal variables are considerably easier to manage.

This repository is intended for users who specifically want to access the implementation in a **Fortran UMAT** context (Abaqus, CalculiX).

The shared implementation covers:

- the hypoplastic base model of von Wolffersdorff [1],
- three intergranular strain extensions (IGS, ISA, GIS),
- optional model properties that can be activated as needed,
- projection of the stress state onto the **Matsuoka–Nakai yield surface (MN)**, and/or
- projection onto the **isotropic stress limit curve** (also referred to here as the **Bauer curve**) according to [5].

Details of the projection method and its influence on the numerical response are discussed in [5].


## Model variants

- `Hypo-IGS`: Hypoplasticity with the intergranular strain extension according to Niemunis and Herle [2].

- `Hypo-ISA`: Hypoplasticity with intergranular strain anisotropy according to Fuentes et al. [3].

- `Hypo-GIS`: Hypoplasticity with the generalised intergranular strain concept according to Mugele et al. [4].

### Numerical integration

The implementation currently includes two integration schemes:

- **Forward Euler**
- **Euler–Richardson** with adaptive subincrementation

Depending on the chosen settings and loading path, optional stress projection can be used as discussed in [5].

For Hypo-ISA, the intergranular strain can be updated in two ways:

- **implicit return mapping** (default, `isa_update = 1`): the stress is continuous at the yield surface of the intergranular strain and follows the rate equations of the model closely. Fewer increments are rejected.
- **explicit** (`isa_update = 0`): the update of the previous versions. The stress jumps at the yield surface and the results depend on the size of the increments. The equilibrium iterations can stagnate.

The results of both updates hardly differ for β<sub>hmax</sub> ≤ 3. For larger values they can differ considerably, and the initial intergranular strain has a large influence with both updates, see the [comparison](docs/verification.md#explicit-and-implicit-update-of-hypo-isa). Check the constants if they were determined with the explicit update.

![Explicit and implicit update of Hypo-ISA for Karlsruhe fine sand](docs/figures/isa-update.svg)

## Comparison between CalculiX and numgeo

The three models give the same results in CalculiX and numgeo. The largest difference in 23 element tests is 0.005 kPa over all increments and integration points, which is the number of printed digits. The surface displacements of a strip load with unloading and reloading agree within 0.0011 mm at a settlement of up to 13.2 mm. See the [description of the tests](docs/verification.md).

![Strip load in CalculiX and numgeo](docs/figures/strip.svg)

## Constants

The name of the material has to contain `Hypo-IGS`, `Hypo-ISA` or `Hypo-GIS`, in upper or lower case. In CalculiX the name starts with `ABAQUS`, e.g. `ABAQUSHYPO-ISA`.

| Model | Required constants | State variables |
|---|---|---|
| Hypo-IGS | 13: φ<sub>c</sub>, h<sub>s</sub>, n, e<sub>d0</sub>, e<sub>c0</sub>, e<sub>i0</sub>, α, β, m<sub>R</sub>, m<sub>T</sub>, R, β<sub>R</sub>, χ | 43 |
| Hypo-ISA | 16: φ<sub>c</sub>, h<sub>s</sub>, n, e<sub>d0</sub>, e<sub>c0</sub>, e<sub>i0</sub>, α, β, m<sub>R</sub>, R, β<sub>h0</sub>, χ<sub>0</sub>, χ<sub>max</sub>, ε<sub>acc</sub>, c<sub>z</sub>, β<sub>hmax</sub> | 43 |
| Hypo-GIS | 18: φ<sub>c</sub>, h<sub>s</sub>, n, e<sub>d0</sub>, e<sub>c0</sub>, e<sub>i0</sub>, α, β, m<sub>R</sub>, m<sub>T</sub>, R, β<sub>R</sub>, χ<sub>R</sub>, χ<sub>0</sub>, χ<sub>max</sub>, γ<sub>χ</sub>, γ<sub>Ω</sub>, c<sub>Ω</sub> | 45 |

φ<sub>c</sub> is specified in radian or, if the value is larger than 1, in degree.

The required constants can be followed by optional properties in the order below. Omitted properties keep their default value.

| | Property | Default | |
|---|---|---|---|
| 1 | `min_pressure` | 0.01 | minimum mean effective stress, positive for compression |
| 2 | `phantom_E` | 0 | phantom elasticity, Young's modulus |
| 3 | `phantom_nu` | 0.45 | phantom elasticity, Poisson's ratio |
| 4 | `projection_dev` | 0 | projection onto the Matsuoka–Nakai surface: 0 = inactive, 1 or 2 = automatic, ≥ 5 = friction angle in degree |
| 5 | `bulk_water` | 0 | bulk modulus of the pore water for locally undrained conditions |
| 6 | `integrator` | 1 | 1 = forward Euler, 2 = Euler–Richardson. The default for Hypo-GIS in numgeo is 2 |
| 7 | `projection_iso` | 0 | projection onto the Bauer curve: 0 = inactive, 1 = active |
| 8 | `isa_update` | 1 | only Hypo-ISA: 0 = explicit, 1 = implicit return mapping |

The default of `min_pressure` applies to kPa. Specify the value for other units.

## State variables

| Number | State variable |
|---|---|
| 1 | void ratio e, required |
| 2 | pore water pressure for locally undrained conditions |
| 3–8 | intergranular strain h: 11, 22, 33, 12, 13, 23 |
| 9–14 | back intergranular strain c (Hypo-ISA) |
| 15–20 | tensor z of the cyclic mobility (Hypo-ISA) |
| 21, 22 | ε<sub>acc</sub>, f<sub>z</sub> (Hypo-ISA) |
| 23–26 | f<sub>b</sub>, f<sub>d</sub>, f<sub>e</sub>, ρ |
| 27–32, 33–38 | stress of the phantom elasticity, stress of the hypoplastic model |
| 39–41 | reference state and indicator of the projection |
| 42, 43 | mobilised friction angle in degree, relative density |
| 44, 45 | Ω and S (Hypo-GIS) |

Specify at least the void ratio. The relative density can be specified instead, with a void ratio of zero. It is evaluated in the first increment of the first step. After isotropic consolidation, h<sub>11</sub> = h<sub>22</sub> = h<sub>33</sub> = −R/√3. For Hypo-ISA, c = h/2.

### Documentation

Detailed model documentation is available in the **numgeo online documentation**.

#### Hypo-IGS
- [Reference Manual](https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_igs.html#hypo-igs)
- [Theory Manual](https://j-machacek.github.io/numgeo/theory/constitutive-models/mechanical-models/hypo-igs.html)

#### Hypo-ISA
- [Reference Manual](https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_isa.html)
- [Theory Manual](https://j-machacek.github.io/numgeo/theory/constitutive-models/mechanical-models/hypo-isa.html)

#### Hypo-GIS
- [Reference Manual](https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_gis.html)



## Repository contents

The core files in this repository are:

- `material_hypoplasticity_isa_igs_gis_.f90`  
  Main constitutive implementation containing the hypoplastic model and its three intergranular strain extensions.

- `compatibility_numgeo_.f90`  
  Compatibility layer extracted from the larger numgeo code base. It provides helper functions, constants, tensor/Voigt conversions, and frequently used mathematical operations required by the material implementation.

- `precision_.f90`  
  Definition of numerical kinds and precision settings used by the implementation.

- `material_models.f90`  
  The UMAT. Checks the input and requests a smaller increment if the integration of the model fails.

- `ccx_umat.f90`, `user.for`  
  Include all files for CalculiX (GNU Fortran) and for Abaqus (Intel Fortran).

- `incrementalDriver.f`  
  Element tests without a finite element program, see `example`.

Further folders: `benchmarks` (tests in CalculiX and numgeo), `docs`, `example` (triaxial tests with the incremental driver), `tests` (UMAT at the material point), `tools` (one source file for Abaqus).

### Incremental driver

```sh
gfortran -O2 -c -ffree-form -ffree-line-length-none src/ccx_umat.f90 -o umat.o
gfortran -O2 -c -std=legacy -ffixed-line-length-none src/incrementalDriver.f -o driver.o
gfortran driver.o umat.o -o incrementalDriver
```

The driver ignores the request for a smaller increment (`pnewdt`). Stress and state variables then remain constant for this increment. Repeat the calculation with more increments in this case.


## Recommended usage

### Preferred route: numgeo
If you want the most convenient access to the model, including straightforward handling of

- state variables,
- material initialisation,
- optional properties, and
- output requests,

it is recommended to use the implementation through **numgeo**.

### Abaqus and CalculiX usage
This repository is intended for users who want to use the constitutive implementation in **Abaqus** or **CalculiX** via a **UMAT-based workflow**. See the instructions for [CalculiX](docs/calculix.md) and [Abaqus](docs/abaqus.md).

Because this repository contains an extracted implementation from a larger code base, some surrounding infrastructure available in numgeo is intentionally not included here. The supplied compatibility module therefore provides the helper functionality required by the standalone material code.


## Citation

If you use this code in academic work, please cite:

> Machacek, J., Tafili, M., Grandas-Tavera, C. E., 2026.  
> *Overshooting of hypoplastic models with intergranular strain: manifestation, implications and remedy*.  
> *International Journal for Numerical and Analytical Methods in Geomechanics*.


## References

[1] Wolffersdorff, P.-A. von, 1996.  
*A hypoplastic relation for granular materials with a predefined limit state surface*.  
Mechanics of Cohesive-frictional Materials 1, 251–271.  
https://doi.org/10.1002/(SICI)1099-1484(199607)1:3<251::AID-CFM13>3.0.CO;2-3

[2] Niemunis, A., Herle, I., 1997.  
*Hypoplastic model for cohesionless soils with elastic strain range*.  
Mechanics of Cohesive-frictional Materials 2, 279–299.  
https://doi.org/10.1002/(SICI)1099-1484(199710)2:4<279::AID-CFM29>3.0.CO;2-8

[3] Fuentes, W., Wichtmann, T., Gil, M., Lascarro, C., 2020.  
*ISA-Hypoplasticity accounting for cyclic mobility effects for liquefaction analysis*.  
Acta Geotechnica 15, 1513–1531.  
https://doi.org/10.1007/s11440-019-00846-2

[4] Mugele, L., Stutz, H. H., Mašín, D., 2024.  
*Generalized Intergranular Strain Concept and Its Application to Hypoplastic Models*.  
Computers and Geotechnics 173, 106480.  
https://doi.org/10.1016/j.compgeo.2024.106480

[5] Machacek, J., Tafili, M., Grandas-Tavera, C. E., 2026.  
*Overshooting of hypoplastic models with intergranular strain: manifestation, implications and remedy*.  
International Journal for Numerical and Analytical Methods in Geomechanics.


## Notes

- This repository contains an extracted implementation intended to make the constitutive model accessible outside the full numgeo environment.
- The compatibility module is **not** a complete replacement for the full numgeo infrastructure; it only contains the parts required for this material implementation.
- For full model descriptions, parameter definitions, and practical usage guidance, please consult the linked numgeo documentation.
