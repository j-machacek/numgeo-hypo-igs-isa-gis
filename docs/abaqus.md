# Abaqus/Standard

`src/user.for` includes all source files. If your installation does not find the included files, write one file:

```sh
python tools/bundle.py user.for
abaqus job=NAME user=user.for
```

`abaqus python` can be used instead of `python`. The file starts with `!DIR$ FREEFORM` for the Intel compiler.

**Status:** the bundled file was compiled with Intel Fortran (ifx) and passed the tests at the material point. It has not yet been run in Abaqus.

## Material definition

```text
*Material, name=Hypo-ISA
*Depvar
43
*User Material, constants=24, unsymm
0.577, 4000000., 0.27, 0.677, 1.054, 1.15, 0.14, 2.5
3.6, 0.0001, 0.1, 1.5, 1.5, 0.02, 300., 0.1
0.01, 0., 0.45, 0., 0., 1., 0., 1.
```

The name has to contain `Hypo-IGS`, `Hypo-ISA` or `Hypo-GIS`. See the [constants and state variables](../README.md#constants).

- Use three-dimensional, axisymmetric or plane strain elements.
- The stiffness is not symmetric. Use `unsymm` for the material and `unsymm=yes` for the step.
- Specify effective stresses with `*Initial Conditions, type=STRESS` and the state variables with `*Initial Conditions, type=SOLUTION`.
- Use automatic increments. If the integration of the model fails, the UMAT requests a quarter of the increment through `PNEWDT`.
- Incorrect input stops the analysis with a message in the `.msg` file.
