#> author: Jan Machacek, jan-machacek@outlook.com
#>* 22.12.2026, J. Machacek - Strip load with unloading and reloading in CalculiX and numgeo
"""Flexible strip load on dry sand in plane strain, first loading, unloading and reloading.

Half of the system is modelled with one layer of eight-noded bricks. The same mesh and increments are used in both programs.
Units: m, kN, kPa.
"""
import numpy as np

from decks import DEFAULT, MODELS, NSTATV, OPTIONAL, number, table

X = [0., .125, .25, .375, .5, .65, .85, 1.15, 1.6, 2.3, 3.2, 4.]
Z = [-3., -2.2, -1.5, -1., -.7, -.5, -.375, -.25, -.125, 0.]
WIDTH, THICKNESS = 0.5, 0.25          # half of the strip width, thickness of the layer
GAMMA, SURCHARGE, K0, VOID = 16., 20., 0.5, 0.75
LOAD = [0., 100., 20., 150.]          # kPa at time 0, 1, 2, 3
COUNT = 100                           # increments for each time unit
# The explicit update of Hypo-ISA is discontinuous at the yield surface, the iterations stagnate with a tight tolerance.
LOOSE = ['strip-isa-explicit']
CASES = {'strip-igs': ('IGS', {}), 'strip-isa': ('ISA', {}), 'strip-isa-explicit': ('ISA', {'isa_update': 0.}),
         'strip-gis': ('GIS', {})}


def mesh():
    nodes = [(x, y, z) for z in Z for y in (0., THICKNESS) for x in X]
    nx = len(X)
    elements = []
    for k in range(len(Z)-1):
        for i in range(nx-1):
            a = 2*nx*k + i + 1
            face = [a, a+1, a+nx+1, a+nx]
            elements.append(face + [n+2*nx for n in face])
    return nodes, elements


NODES, ELEMENTS = mesh()
TOP = [i for i, n in enumerate(NODES, 1) if n[2] == 0. and n[1] == 0.]
PAD = [i for i, e in enumerate(ELEMENTS, 1) if NODES[e[4]-1][2] == 0. and NODES[e[5]-1][0] <= WIDTH]
SURFACE = [i for i, e in enumerate(ELEMENTS, 1) if NODES[e[4]-1][2] == 0.]


def state(model):
    """K0 consolidation has mobilised the intergranular strain in the vertical direction"""
    radius = MODELS[model][9 if model == 'ISA' else 10]
    s = [0.]*NSTATV[model]
    s[0], s[4] = VOID, -radius
    if model == 'ISA':
        s[10] = -radius/2
    return s


def fixed():
    lines = []
    for i, (x, y, z) in enumerate(NODES, 1):
        lines += [(i, d) for d, on in ((1, x in (X[0], X[-1])), (2, True), (3, z == Z[0])) if on]
    return lines


def ids(values):
    return [', '.join(map(str, values[i:i+12])) for i in range(0, len(values), 12)]


def calculix(name):
    model, optional = CASES[name]
    constants = MODELS[model] + ([optional.get(k, d) for k, d in zip(OPTIONAL, DEFAULT)] if optional else [])
    mat = 'ABAQUSHYPO-' + model
    o = ['*Heading', f'numgeo | {name} | m, kN, kPa', '** Author: Jan Machacek, jan-machacek@outlook.com', '*Node, nset=ALL']
    o += [f'{i}, {x}, {y}, {z}' for i, (x, y, z) in enumerate(NODES, 1)]
    o += ['*Element, type=C3D8, elset=SOIL'] + [f'{i}, ' + ', '.join(map(str, e)) for i, e in enumerate(ELEMENTS, 1)]
    o += ['*Nset, nset=TOP'] + ids(TOP) + ['*Elset, elset=OUTSIDE'] + ids([i for i in SURFACE if i not in PAD])
    o += ['*Elset, elset=PAD'] + ids(PAD)
    o += [f'*Solid Section, elset=SOIL, material={mat}', ',', f'*Material, name={mat}', '*Density', number(GAMMA/10),
          '*Depvar', str(NSTATV[model]), f'*User Material, constants={len(constants)}',
          '** The final field is the temperature in CalculiX. It is not a constant of the UMAT.', table(constants+[0.], 8),
          '*Initial Conditions, type=STRESS']
    points = []
    for i, e in enumerate(ELEMENTS, 1):
        low, high = NODES[e[0]-1][2], NODES[e[4]-1][2]
        for j in range(8):
            z = (low+high)/2 + (-1 if j < 4 else 1)*(high-low)/2/3**0.5
            points.append((i, j+1, -(SURCHARGE - GAMMA*z)))
    o += [f'{i}, {j}, {number(K0*s)}, {number(K0*s)}, {number(s)}, 0., 0., 0.' for i, j, s in points]
    s = state(model)
    o += ['*Initial Conditions, type=SOLUTION']
    for i, j, _ in points:
        o += [f'{i}, {j}, ' + table(s[:6], 8), table(s[6:], 8)]
    o += ['*Amplitude, name=HOLD', f'0., 1., {len(LOAD)-1}., 1.', '*Amplitude, name=PRESSURE']
    # CalculiX accepts one amplitude for each element face, therefore the surcharge is included below the strip
    o += [f'{t}., {number(SURCHARGE+p)}' for t, p in enumerate(LOAD)]
    o += ['*Boundary'] + [f'{i}, {d}, {d}' for i, d in fixed()]
    o += [f'*Step, inc={COUNT*(len(LOAD)-1)+1}', '*Static, direct', f'{number(1/COUNT)}, {len(LOAD)-1}.',
          '*Controls, parameters=field', '1.e-3, 1.e-2' if name in LOOSE else '1.e-4, 1.e-4',
          # The third value is the iteration after which CalculiX accepts a residual of 2 %.
          '*Controls, parameters=time incrementation', f'60, 80, {9 if name in LOOSE else 60}, 200, 100, 4, , 50, ,', '*Dload, amplitude=HOLD', 'SOIL, GRAV, 10., 0., 0., -1.',
          f'OUTSIDE, P2, {SURCHARGE}', '*Dload, amplitude=PRESSURE', 'PAD, P2, 1.',
          '*Node Print, nset=TOP, frequency=1', 'U', '*End Step']
    return '\n'.join(o) + '\n'


def numgeo(name):
    model, optional = CASES[name]
    options = dict(zip(OPTIONAL, DEFAULT), **optional)
    if model != 'ISA':
        del options['isa_update']
    o = [f'** numgeo | {name} | m, kN, kPa', '** Author: Jan Machacek, jan-machacek@outlook.com', '*Node']
    o += [f'{i}, {x}, {y}, {z}' for i, (x, y, z) in enumerate(NODES, 1)]
    o += ['*Element, type=u8-solid-3d'] + [f'{i}, ' + ', '.join(map(str, e)) for i, e in enumerate(ELEMENTS, 1)]
    o += ['*Nset, nset=top'] + ids(TOP)
    for d in (1, 2, 3):
        o += [f'*Nset, nset=fix{d}'] + ids([i for i, k in fixed() if k == d])
    o += ['*Elset, elset=soil'] + ids(list(range(1, len(ELEMENTS)+1)))
    o += ['*Elset, elset=surface'] + ids(SURFACE) + ['*Elset, elset=pad'] + ids(PAD)
    o += ['*Solid section, elset=soil, material=sand', '*Material, name=sand, phases=1', f'*Mechanical=Hypo-{model}',
          table(MODELS[model], 8), '*Optional mechanical parameter'] + [f'{k}, {number(v)}' for k, v in options.items()]
    bottom = -(SURCHARGE - GAMMA*Z[0])
    s = state(model)
    o += ['*Density', number(GAMMA/10), '*Initial conditions, type=stress, geostatic',
          f'soil, {Z[0]}, {bottom}, 0., {-SURCHARGE}, {K0}, {K0}', '*Initial conditions, type=state variables',
          f'soil, void_ratio, {VOID}', f'soil, int_strain33, {number(s[4])}']
    if model == 'ISA':
        o.append(f'soil, int_back_strain33, {number(s[10])}')
    o += ['*Amplitude, name=pressure, type=tabular'] + [f'{t}., {number(p)}' for t, p in enumerate(LOAD)]
    dt = number(1/COUNT)
    o += [f'*Step, name=strip, inc={COUNT*(len(LOAD)-1)+1}, maxiter=100', '*Static', f'{dt}, {len(LOAD)-1}., {dt}, {dt}',
          '*Controls, u, modify', ('1.e-3, 1.e-3, 1.e-3' if name in LOOSE else '1.e-4, 1.e-4, 1.e-4') + ', 1.e-12, 1.e-12, 1.',
          '*Body force, instant', 'soil, GRAV, 10., 0., 0., -1.', '*Dload, instant', f'surface, P2, {-SURCHARGE}',
          '*Dload, amplitude=pressure', 'pad, P2, -1.']
    for d in (1, 2, 3):
        o += ['*Boundary', f'fix{d}, u{d}, 0.']
    o += ['*Output, print', '*Frequency=1', '*Node output, nset=top', 'U', '*End step', '*End input']
    return '\n'.join(o) + '\n'


def write(root):
    for name in CASES:
        (root / 'calculix' / (name + '.inp')).write_text(calculix(name), encoding='utf-8', newline='\n')
        (root / 'numgeo' / (name + '.inp')).write_text(numgeo(name), encoding='utf-8', newline='\n')


def read_ccx(file):
    """time and displacements(increment, surface node, 3) in mm"""
    times, values = [], []
    for line in file.read_text().splitlines():
        if 'displacements' in line:
            times.append(float(line.split()[-1]))
            values.append([])
        elif times and len(line.split()) == 4:
            values[-1].append(line.split()[1:])
    return np.array(times), 1000*np.array(values, dtype=float)


def read_numgeo(folder):
    raw = [np.loadtxt(folder / f'TOP_node_{i}.dat', skiprows=1) for i in TOP]
    return raw[0][:, 0], 1000*np.array([r[:, 1:4] for r in raw]).transpose(1, 0, 2)
