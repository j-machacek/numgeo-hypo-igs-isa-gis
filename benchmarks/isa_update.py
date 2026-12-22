#> author: Jan Machacek, jan-machacek@outlook.com
#>* 22.12.2026, J. Machacek - Explicit and implicit update of Hypo-ISA
"""Influence of the increment size on Hypo-ISA with the explicit and the implicit update of the intergranular strain.

increments: undrained triaxial compression to 2 % axial strain with different numbers of increments
size:       stress after one increment of increasing size in plane strain
The curves are written to benchmarks/curves. Requires GNU Fortran.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
# Karlsruhe fine sand, constants of Hypo-ISA after Tafili et al. (2024)
CONSTANTS = [33.1, 4e6, 0.27, 0.677, 1.054, 1.212, 0.14, 2.5, 5.0, 0.00014, 0.20, 5.0, 16.7, 0.018, 1000., 15.]
INCREMENTS = [200, 317, 500, 800, 1250, 2000, 3170, 5000, 8000, 12500, 20000, 31700, 50000, 80000]
SIZE = np.linspace(0., 3e-4, 601)[1:]


def calculate(exe, void, update, count, target):
    radius = CONSTANTS[9]
    state = [0.]*43
    state[0] = void
    state[2:5] = [-radius/3**0.5]*3
    state[8:11] = [-radius/3**0.5/2]*3
    props = CONSTANTS + [0.01, 0., 0.45, 0., 0., 1., 0., float(update)]
    lines = ['HYPO-ISA', f'{len(props)} 43 {count} 1']
    lines += [' '.join(repr(float(x)) for x in v) for v in (props, [-100.]*3 + [0.]*3, state, target)]
    out = subprocess.run([exe, 'path'], input='\n'.join(lines) + '\n', check=True, text=True, stdout=subprocess.PIPE).stdout
    return np.array(out.splitlines()[-1].split()[:6], dtype=float)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'verify.exe'
        subprocess.run(['gfortran', '-O2', '-ffree-form', '-ffree-line-length-none', '-J', tmp, ROOT / 'src/ccx_umat.f90',
                        ROOT / 'tests/verify.f90', '-o', exe], check=True)
        with ThreadPoolExecutor(8) as pool:
            p = [list(pool.map(lambda n: -calculate(exe, 0.70, u, n, [.01, .01, -.02, 0, 0, 0])[:3].mean(), INCREMENTS))
                 for u in (0, 1)]
            s = [list(pool.map(lambda x: calculate(exe, 0.66, u, 1, x*np.array([.35, -1, 0, .05, 0, 0]))[1], SIZE))
                 for u in (0, 1)]
    folder = ROOT / 'benchmarks/curves'
    np.savetxt(folder / 'isa-increments.csv', np.column_stack([INCREMENTS] + p), '%.7g', ',', '\n',
               'increments,explicit_mean_pressure,implicit_mean_pressure', comments='')
    np.savetxt(folder / 'isa-increment-size.csv', np.column_stack([SIZE] + s), '%.7g', ',', '\n',
               'size,explicit_stress22,implicit_stress22', comments='')
    for u, name in enumerate(('explicit', 'implicit')):
        print(f'{name}: mean pressure {min(p[u]):.1f} to {max(p[u]):.1f} kPa, '
              f'largest stress change between neighbouring increment sizes {abs(np.diff(s[u])).max():.2f} kPa')


if __name__ == '__main__':
    main()
