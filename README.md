# Hypoplasticity with Intergranular Strain Extensions for Abaqus/UMAT

This repository provides a standalone Fortran implementation of the hypoplastic constitutive model according to von Wolffersdorff [1], including three small-strain extensions:

1. **IGS** — Intergranular Strain according to Niemunis and Herle [2]  
2. **ISA** — Intergranular Strain Anisotropy according to Fuentes et al. [3]  
3. **GIS** — Generalised Intergranular Strain according to Mugele et al. [4]  

The implementation is derived from the finite element code **numgeo** and exposes the model for use in **Abaqus** through a user material workflow (**UMAT**).

## Background

The constitutive implementation used here originates from **numgeo** ([www.numgeo.de](https://www.numgeo.de/)), which is freely available for **academic and commercial use**.

For most users, the **easiest and most convenient way** to work with these material models is through **numgeo**, where:

- state variable initialisation is handled conveniently,
- material parameter input follows the documented numgeo format, and
- output requests for internal variables are considerably easier to manage.

This repository is intended for users who specifically want to access the implementation in a **Fortran/Abaqus UMAT** context.

## Scope of the implementation

The shared implementation covers:

- the hypoplastic base model of von Wolffersdorff [1],
- three intergranular strain extensions (IGS, ISA, GIS),
- optional model properties that can be activated as needed,
- projection of the stress state onto the **Matsuoka–Nakai yield surface (MN)**, and/or
- projection onto the **isotropic stress limit curve** (also referred to here as the **Bauer curve**) according to [5].

Details of the projection method and its influence on the numerical response are discussed in [5].

## Repository contents

The core files in this repository are:

- `material_hypoplasticity_isa_igs_gis_.f90`  
  Main constitutive implementation containing the hypoplastic model and its three intergranular strain extensions.

- `compatibility_numgeo_.f90`  
  Compatibility layer extracted from the larger numgeo code base. It provides helper functions, constants, tensor/Voigt conversions, and frequently used mathematical operations required by the material implementation.

- `precision_.f90`  
  Definition of numerical kinds and precision settings used by the implementation.

## Model variants

### Hypo-IGS
Hypoplasticity with the intergranular strain extension according to Niemunis and Herle [2].

### Hypo-ISA
Hypoplasticity with intergranular strain anisotropy according to Fuentes et al. [3].

### Hypo-GIS
Hypoplasticity with the generalised intergranular strain concept according to Mugele et al. [4].

## Numerical integration

The implementation currently includes two integration schemes:

- **Forward Euler**
- **Euler–Richardson** with adaptive subincrementation

Depending on the chosen settings and loading path, optional stress projection can be used to improve robustness and avoid overstressing effects discussed in [5].

## Recommended usage

### Preferred route: numgeo
If you want the most convenient access to the model, including straightforward handling of

- state variables,
- material initialisation,
- optional properties, and
- output requests,

it is recommended to use the implementation through **numgeo**.

### Abaqus usage
This repository is intended for users who want to use the constitutive implementation in **Abaqus** via a **UMAT-based workflow**.

Because this repository contains an extracted implementation from a larger code base, some surrounding infrastructure available in numgeo is intentionally not included here. The supplied compatibility module therefore provides the helper functionality required by the standalone material code.

## Documentation

Detailed model documentation is available in the **numgeo online documentation**.

### Hypo-IGS
- [Reference Manual](https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_igs.html#hypo-igs)
- [Theory Manual](https://j-machacek.github.io/numgeo/theory/constitutive-models/mechanical-models/hypo-igs.html)

### Hypo-ISA
- [Reference Manual](https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_isa.html)
- [Theory Manual](https://j-machacek.github.io/numgeo/theory/constitutive-models/mechanical-models/hypo-isa.html)

### Hypo-GIS
- [Reference Manual](https://j-machacek.github.io/numgeo/reference/material/mechanical/hypoplasticity_gis.html)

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
