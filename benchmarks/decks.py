#> author: Jan Machacek, jan-machacek@outlook.com
#>* 22.12.2026, J. Machacek - Write the same element tests for CalculiX and numgeo
"""Write the input files of the element tests to benchmarks/calculix and benchmarks/numgeo.

A cube with an edge length of 1 m is loaded with the same increments in both programs. CalculiX uses two C3D8 elements,
numgeo one u8-solid-3d element. Units: m, kN, kPa. Tension is positive.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# Karlsruhe fine sand, constants of example/parameters_*.inp
HYPO = [0.577, 4e6, 0.27, 0.677, 1.054, 1.15, 0.14, 2.5]
MODELS = {'IGS': HYPO + [2.2, 1.1, 0.0001, 0.1, 5.5],
          'ISA': HYPO + [3.6, 0.0001, 0.1, 1.5, 1.5, 0.02, 300., 0.1],
          'GIS': HYPO + [2.2, 1.1, 0.0001, 0.1, 5.5, 1.27, 1.92, 2.0, 1.0, 48.]}
NSTATV = {'IGS': 43, 'ISA': 43, 'GIS': 45}
OPTIONAL = ['min_pressure', 'phantom_e', 'phantom_nu', 'projection_dev', 'bulk_water', 'integrator', 'projection_iso',
            'isa_update']
DEFAULT = [0.01, 0., 0.45, 0., 0., 1., 0., 1.]

# Increments for each time unit and strain path e11, e22, e33, g12, g13, g23 at the turning points (time = 1, 2, 3, ...).
# The increments are no multiples of the largest subincrement 1e-6. The number of subincrements is rounded down and would
# depend on the last digit of the strain increment.
# None = constant stress. The lateral stress is held constant in the drained triaxial test.
C, U = 0.005, 0.0015
PATHS = {
    'oed': (400, [(0, 0, -0.0103, 0, 0, 0), (0, 0, -0.0082, 0, 0, 0), (0, 0, -0.0163, 0, 0, 0)]),
    'tcd': (400, [(None, None, -0.02, 0, 0, 0), (None, None, -0.017, 0, 0, 0), (None, None, -0.05, 0, 0, 0)]),
    'tcu': (400, [(C, C, -2*C, 0, 0, 0), (C/2, C/2, -C, 0, 0, 0), (3*C, 3*C, -6*C, 0, 0, 0)]),
    'dss': (200, [(0, 0, 0, s*U, 0, 0) for s in (1, -1)*5]),
    'mix': (400, [(-0.001, 0.0005, -0.002, 0.003, 0.002, -0.001), (0.001, -0.0005, -0.003, 0.004, -0.001, 0.002),
                   (-0.002, 0.001, -0.004, -0.002, 0.003, 0.004)]),
}
STRESS, VOID = -100., 0.80


def cases():
    """name -> (model, path, optional constants)"""
    out = {}
    for model in MODELS:
        for path in PATHS:
            out[f'{model}-{path}'.lower()] = (model, path, {})
    for path in PATHS:
        out[f'isa-{path}-explicit'] = ('ISA', path, {'isa_update': 0.})
    for model in MODELS:
        # Euler Richardson and both projections
        out[f'{model}-mix-er'.lower()] = (model, 'mix', {'integrator': 2., 'projection_dev': 1., 'projection_iso': 1.})
    return out


def number(x):
    return f'{x:.10g}' + ('' if any(c in f'{x:.10g}' for c in '.e') else '.')


def table(values, per_line):
    values = [number(v) for v in values]
    return '\n'.join(', '.join(values[i:i+per_line]) for i in range(0, len(values), per_line))


def history(path, component):
    """Values at the turning points, None for a stress-controlled component"""
    values = [p[component] for p in PATHS[path][1]]
    return None if values[0] is None else [0.] + values


def state(model):
    """Isotropic consolidation has mobilised the intergranular strain completely"""
    radius = MODELS[model][9 if model == 'ISA' else 10]
    s = [0.]*NSTATV[model]
    s[0] = VOID
    s[2:5] = [-radius/3**0.5]*3
    if model == 'ISA':
        s[8:11] = [-radius/3**0.5/2]*3
    return s


# (displacement direction, coordinate direction, strain component)
GRADIENT = [(1, 1, 0), (2, 2, 1), (3, 3, 2), (1, 2, 3), (1, 3, 4), (2, 3, 5)]


def calculix(name, model, path, optional):
    constants = MODELS[model] + [optional.get(k, d) for k, d in zip(OPTIONAL, DEFAULT)][:8 if model == 'ISA' else 7]
    if not optional:
        constants = MODELS[model]
    nodes = [(x, y, z) for z in (0., 0.5, 1.) for x, y in ((0., 0.), (1., 0.), (1., 1.), (0., 1.))]
    count, turns = PATHS[path]
    mat = 'ABAQUSHYPO-' + model
    o = ['*Heading', f'numgeo | {name} | unit cube in kPa', '** Author: Jan Machacek, jan-machacek@outlook.com', '*Node']
    o += [f'{i}, {x}, {y}, {z}' for i, (x, y, z) in enumerate(nodes, 1)]
    o += ['*Element, type=C3D8, elset=SOIL', '1, 1,2,3,4,5,6,7,8', '2, 5,6,7,8,9,10,11,12',
          f'*Solid Section, elset=SOIL, material={mat}', ',', f'*Material, name={mat}', '*Depvar', str(NSTATV[model]),
          f'*User Material, constants={len(constants)}',
          '** The final field is the temperature in CalculiX. It is not a constant of the UMAT.', table(constants+[0.], 8),
          '*Initial Conditions, type=STRESS']
    points = [(e, i) for e in (1, 2) for i in range(1, 9)]
    o += [f'{e}, {i}, {STRESS}, {STRESS}, {STRESS}, 0., 0., 0.' for e, i in points]
    o += ['*Initial Conditions, type=SOLUTION',
          '** Void ratio, pore pressure, intergranular strain (6), back intergranular strain (6), ...']
    s = state(model)
    for e, i in points:
        o += [f'{e}, {i}, ' + table(s[:6], 8), table(s[6:], 8)]
    lateral = history(path, 0) is None
    if lateral:
        o += ['*Amplitude, name=HOLD', f'0., 1., {len(turns)}., 1.']
    amplitudes, lines = boundary(path, nodes, 'calculix')
    o += amplitudes
    o += [f'*Step, inc={count*len(turns)+1}', '*Static, direct', f'{number(1/count)}, {len(turns)}.']
    if lateral:
        o += ['*Controls, parameters=field', '1.e-7, 1.e-5']
    o += lines
    if lateral:
        o += ['*Dload, amplitude=HOLD', f'SOIL, P4, {-STRESS}', f'SOIL, P5, {-STRESS}']
    o += ['*El Print, elset=SOIL, frequency=1', 'S, E, SDV', '*End Step']
    return '\n'.join(o) + '\n'


def displacement(path, direction, x):
    """Displacement at the turning points, None if the direction is stress-controlled at this node"""
    total = [0.]*(len(PATHS[path][1])+1)
    for i, j, comp in GRADIENT:
        if i != direction or x[j-1] == 0.:
            continue
        h = history(path, comp)
        if h is None:
            return None
        total = [a + b*x[j-1] for a, b in zip(total, h)]
    return total


def boundary(path, nodes, host):
    """Homogeneous deformation. Each prescribed displacement has its own amplitude with the values at the turning points"""
    amplitudes, lines = [], []
    for k, x in enumerate(nodes, 1):
        for d in (1, 2, 3):
            u = displacement(path, d, x)
            if u is None:
                continue
            name, option = f'u{k}{"xyz"[d-1]}', ''
            if any(u):
                option = f', amplitude={name}'
                amplitudes += [f'*Amplitude, name={name}' + (', type=tabular' if host == 'numgeo' else '')]
                amplitudes += [f'{t}., {number(v)}' for t, v in enumerate(u)]
            value = '1.' if any(u) else '0.'
            lines += ['*Boundary' + option, f'n{k}, u{d}, {value}' if host == 'numgeo' else f'{k}, {d}, {d}, {value}']
    return amplitudes, lines


def numgeo(name, model, path, optional):
    nodes = [(x, y, z) for z in (0., 1.) for x, y in ((0., 0.), (1., 0.), (1., 1.), (0., 1.))]
    count, turns = PATHS[path]
    lateral = history(path, 0) is None
    options = dict(zip(OPTIONAL, DEFAULT), **optional)
    if model != 'ISA':
        del options['isa_update']
    c = MODELS[model]
    o = [f'** numgeo | {name} | unit cube in kPa', '** Author: Jan Machacek, jan-machacek@outlook.com', '*Node']
    o += [f'{i}, {x}, {y}, {z}' for i, (x, y, z) in enumerate(nodes, 1)]
    o += ['*Element, type=u8-solid-3d', '1, 1, 2, 3, 4, 5, 6, 7, 8', '*Elset, elset=soil', '1']
    for i in range(1, 9):
        o += [f'*Nset, nset=n{i}', str(i)]
    o += ['*Solid section, elset=soil, material=sand', '*Material, name=sand, phases=1', f'*Mechanical=Hypo-{model}',
          table(c, 8), '*Optional mechanical parameter']
    o += [f'{k}, {number(v)}' for k, v in options.items()]
    o += ['*Density', '1.8', '*Initial conditions, type=stress, homogeneous', f'soil, {STRESS}, {STRESS}, {STRESS}',
          '*Initial conditions, type=state variables', f'soil, void_ratio, {VOID}']
    s = state(model)
    for i in range(3):
        o.append(f'soil, int_strain{i+1}{i+1}, {number(s[2+i])}')
    if model == 'ISA':
        for i in range(3):
            o.append(f'soil, int_back_strain{i+1}{i+1}, {number(s[8+i])}')
    amplitudes, lines = boundary(path, nodes, 'numgeo')
    o += amplitudes
    o += [f'*Step, name=test, inc={count*len(turns)+1}, maxiter=40', '*Static',
          ', '.join([number(1/count), f'{len(turns)}.'] + [number(1/count)]*2),
          '*Solver, simple']
    if lateral:
        o += ['*Controls, u, modify', '1.e-6, 1.e-8, 1.e-9, 1.e-12, 1.e-12, 1.']
        for d in (0, 1):
            for k, x in enumerate(nodes, 1):
                if x[d] == 1.:
                    o += ['*Cload, instant', f'n{k}, {"xy"[d]}, {STRESS/4}']
    o += lines
    o += ['*Output, print', '*Frequency=1', '*Integration point, elset=soil', 'S, E, void_ratio', '*End step', '*End input']
    return '\n'.join(o) + '\n'


def write():
    for folder in ('calculix', 'numgeo'):
        (ROOT / folder).mkdir(exist_ok=True)
    for name, case in cases().items():
        for folder, deck in (('calculix', calculix), ('numgeo', numgeo)):
            (ROOT / folder / (name + '.inp')).write_text(deck(name, *case), encoding='utf-8', newline='\n')


if __name__ == '__main__':
    import strip

    write()
    strip.write(ROOT)
    print('Wrote %d element tests and %d strip loads for CalculiX and numgeo' % (len(cases()), len(strip.CASES)))
