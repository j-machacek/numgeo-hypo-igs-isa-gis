# CalculiX

CalculiX calls this UMAT through its interface for small-strain Abaqus routines. The solver has to be linked with the UMAT. The examples were calculated with **CalculiX 2.24** and GNU Fortran.

## Link the UMAT

Start with the [source code of CalculiX 2.24](https://github.com/Dhondtguido/CalculiX/tree/v2.24/src), its libraries and a Makefile that works on your system. Then run in the `src` directory of CalculiX:

```sh
repo=/path/to/numgeo-hypo-igs-isa-gis
gfortran -O2 -frecursive -fopenmp -c "$repo/src/ccx_umat.f90" -o umat.o
make
```

`umat.o` replaces the empty routine `umat.f` of CalculiX. Use the compiler and the integer size of the solver. If `make` compiles `umat.f` again, replace the rule for `umat.o` with the command above. `ccx_umat.f90` includes all other source files.

Check the executable with the 27 examples of this repository. The results are compared with the stored results of numgeo. Python with numpy is required.

```sh
python benchmarks/evaluate.py --ccx /path/to/ccx
```

## Material definition

The name of the material starts with `ABAQUS`, followed by a name that contains `HYPO-IGS`, `HYPO-ISA` or `HYPO-GIS`. CalculiX removes `ABAQUS` before it calls the UMAT.

```text
*Material, name=ABAQUSHYPO-ISA
*Depvar
43
*User Material, constants=24
** phi_c, h_s, n, e_d0, e_c0, e_i0, alpha, beta
0.577, 4000000., 0.27, 0.677, 1.054, 1.15, 0.14, 2.5
** m_R, R, beta_h0, chi_0, chi_max, eps_acc, c_z, beta_hmax
3.6, 0.0001, 0.1, 1.5, 1.5, 0.02, 300., 0.1
** min_pressure, phantom_E, phantom_nu, projection_dev, bulk_water, integrator, projection_iso, isa_update
0.01, 0., 0.45, 0., 0., 1., 0., 1.
** temperature, not a constant of the UMAT
0.
```

CalculiX expects the temperature after the constants. It is on a line of its own if the number of constants is a multiple of eight. The last line of constants is optional, see the [constants of the three models](../README.md#constants).

## Initial conditions

The effective stresses and the state variables are specified for every integration point. The first line for the state variables contains the element, the integration point and six values, the following lines contain eight values.

```text
*Initial Conditions, type=STRESS
1, 1, -100., -100., -100., 0., 0., 0.
*Initial Conditions, type=SOLUTION
1, 1, 0.8, 0., -5.7735e-05, -5.7735e-05, -5.7735e-05, 0.
0., 0., -2.88675e-05, -2.88675e-05, -2.88675e-05, 0., 0., 0.
0., 0., 0., 0., 0., 0., 0., 0.
0., 0., 0., 0., 0., 0., 0., 0.
0., 0., 0., 0., 0., 0., 0., 0.
0., 0., 0., 0., 0.
```

[strip.py](../benchmarks/strip.py) writes these lines for a mesh with stresses that increase with depth.

## Settings of the analysis

- Use solid elements without `NLGEOM`. The interface for large strains (`ABAQUSNL`) has not been tested.
- Use `*Static` with automatic increments. If the integration of the model fails, the UMAT requests a quarter of the increment. With `*Static, direct` CalculiX stops instead.
- CalculiX uses the symmetric part of the stiffness. More iterations than in numgeo or Abaqus are therefore possible.
- CalculiX accepts an increment with a residual of 2 % after some iterations, the third value of `*Controls, parameters=time incrementation`. Increase this number for strict equilibrium, as in the examples of the strip load.
- If the iterations stagnate with Hypo-ISA, use the implicit update (`isa_update = 1`, default) and an initial intergranular strain slightly below full mobilisation, e.g. 0.9 R. Check the influence of the initial value if β<sub>hmax</sub> is larger than 3. See the [comparison of both updates](verification.md#explicit-and-implicit-update-of-hypo-isa).
