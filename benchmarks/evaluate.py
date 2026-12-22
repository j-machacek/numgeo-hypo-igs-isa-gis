#> author: Jan Machacek, jan-machacek@outlook.com
#>* 22.12.2026, J. Machacek - Compare CalculiX and numgeo at every increment
"""Compare the element tests and the strip load in CalculiX and numgeo.

Without options the stored curves are checked. With --ccx CalculiX calculates every test again and is compared with the
stored curves of numgeo. With --ccx and --numgeo both programs calculate every test again, all increments and integration
points are compared. --write replaces the stored curves by the new results.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import numpy as np

import decks
import strip

ROOT = Path(__file__).resolve().parent
S = ['11', '22', '33', '12', '13', '23']
HEAD = ['time'] + ['strain' + k for k in S] + [f'{host}_{q}' for host in ('numgeo', 'CalculiX')
                                              for q in ['stress' + k for k in S] + ['void_ratio']]
EVERY = 10           # store every tenth increment
TOLERANCE = 0.02     # kPa
# Strip load, settlements in mm at the centre, the edge and 0.65 m next to the strip
POINTS = [strip.X.index(x) for x in (0., 0.5, 1.15)]
STRIP_HEAD = ['time', 'pressure'] + [f'{host}_{p}' for host in ('numgeo', 'CalculiX') for p in ('centre', 'edge', 'outside')]
STRIP_TOLERANCE = 0.005
STRIP_LOOSE = 0.05   # explicit update of Hypo-ISA, coarse equilibrium tolerance


def solve(exe, name, folder, ccx):
    shutil.copy(ROOT / ('calculix' if ccx else 'numgeo') / (name + '.inp'), folder)
    args = ['-i', name] if ccx else ['inp=' + name, 'out=' + name, 'ncpus=1']
    env = dict(os.environ, OMP_NUM_THREADS='1')
    p = subprocess.run([exe] + args, cwd=folder, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       errors='replace')
    log = p.stdout if ccx else (folder / (name + '.log')).read_text(errors='replace')
    if p.returncode or ('Job finished' if ccx else 'NUMGEO *END*') not in log or 'ERROR' in log:
        raise RuntimeError(name + '\n' + log[-2000:])


def read_ccx(file):
    """time and values(increment, 16 integration points, 6 stresses + 6 strains + void ratio)"""
    number = r'[-+]?\d+\.\d+E[-+]\d+'
    data = {}
    # Fortran drops the letter of an exponent with three digits
    text = re.sub(r'(\d)([-+]\d{3})\b', r'\1E\2', file.read_text())
    for part in re.split(r'\n (?=stresses|strains|internal)', text)[1:]:
        head, _, body = part.partition('\n')
        rows = [line.split() for line in body.splitlines() if re.match(r'\s*\d+\s+\d+\s+' + number, line)]
        data.setdefault(float(head.split()[-1]), []).append(np.array(rows, dtype=float)[:, 2:])
    values = []
    for t, (stress, strain, statev) in data.items():
        strain[:, 3:] *= 2      # CalculiX prints the shear components of the tensor
        values.append(np.hstack([stress, strain, statev[:, :1]]))
    return np.array(list(data)), np.array(values)


def read_numgeo(file):
    names = file.read_text().splitlines()[1].split()[1:]
    raw = np.loadtxt(file, skiprows=2)
    n = names[1:].index(names[0]) + 1
    order = [names.index(q + k) for q in ('STRESS', 'STRAIN') for k in S] + [names.index('VOID_RATIO')]
    return raw[:, 0], raw[:, 1:].reshape(len(raw), -1, n)[:, :, order]


def replay(name, ccx, exe):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for sub in ('c', 'n'):
            (folder / sub).mkdir()
        solve(ccx, name, folder / 'c', True)
        solve(exe, name, folder / 'n', False)
        tc, c = read_ccx(folder / 'c' / (name + '.dat'))
        tn, n = read_numgeo(folder / 'n' / (name + '-print-out') / 'SOIL_ip_1.dat')
    count, turns = decks.PATHS[decks.cases()[name][1]]
    if not len(tc) == len(tn) == count*len(turns) or abs(tc - tn).max() > 1e-6:
        raise RuntimeError(name + ' incomplete')
    if abs(c[:, :, 6:12] - n[:, :1, 6:12]).max() > 1e-6:
        raise RuntimeError(name + ' strains')
    gap = abs(c[:, :, :6] - n[:, :1, :6]).max()
    curve = np.hstack([tn[:, None], n[:, 0, 6:12], n[:, 0, :6], n[:, 0, 12:], c[:, :, :6].mean(1), c[:, :, 12:].mean(1)])
    start = np.r_[np.zeros(7), [decks.STRESS]*3, np.zeros(3), decks.VOID, [decks.STRESS]*3, np.zeros(3), decks.VOID]
    return gap, np.vstack([start, curve])


def replay_strip(name, ccx, exe):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for sub in ('c', 'n'):
            (folder / sub).mkdir()
        solve(ccx, name, folder / 'c', True)
        solve(exe, name, folder / 'n', False)
        tc, c = strip.read_ccx(folder / 'c' / (name + '.dat'))
        tn, n = strip.read_numgeo(folder / 'n' / (name + '-print-out'))
    if not len(tc) == len(tn) == strip.COUNT*(len(strip.LOAD)-1) or abs(tc - tn).max() > 1e-6:
        raise RuntimeError(name + ' incomplete')
    pressure = np.interp(tn, range(len(strip.LOAD)), strip.LOAD)
    curve = np.column_stack([tn, pressure, -n[:, POINTS, 2], -c[:, POINTS, 2]])
    return abs(c - n).max(), np.vstack([np.zeros(8), curve])


def calculix(name, ccx):
    """Largest difference between CalculiX and the stored results of numgeo"""
    a = np.loadtxt(ROOT / 'curves' / (name + '.csv'), delimiter=',', skiprows=1)[1:]
    with tempfile.TemporaryDirectory() as tmp:
        solve(ccx, name, Path(tmp), True)
        file = Path(tmp) / (name + '.dat')
        if name in strip.CASES:
            time, c = strip.read_ccx(file)
            c, a = -c[:, POINTS, 2], np.hstack([a[:, :1], a[:, 2:5]])
        else:
            time, c = read_ccx(file)
            c, a = c[:, :, :6], np.hstack([a[:, :1], a[:, 7:13]])
    time, c = time[EVERY-1::EVERY], c[EVERY-1::EVERY]
    if len(time) != len(a) or abs(time - a[:, 0]).max() > 1e-5:
        raise RuntimeError(name + ' incomplete')
    return abs(c - (a[:, 1:] if c.ndim == 2 else a[:, None, 1:])).max()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--ccx', type=Path, help='CalculiX executable linked with this UMAT')
    parser.add_argument('--numgeo', type=Path, help='numgeo executable')
    parser.add_argument('--write', action='store_true', help='replace the stored curves')
    parser.add_argument('--jobs', type=int, default=4, help='number of tests calculated at the same time')
    args = parser.parse_args()
    if (args.numgeo and not args.ccx) or (args.write and not args.numgeo):
        parser.error('--numgeo requires --ccx, --write requires both programs')
    names = list(decks.cases())
    new, build = {}, {}
    if args.ccx and not args.numgeo:
        ccx = args.ccx.resolve(strict=True)
        with ThreadPoolExecutor(args.jobs) as pool:
            jobs = [(name, pool.submit(calculix, name, ccx)) for name in list(strip.CASES) + names]
            build = {name: job.result() for name, job in jobs}
    if args.ccx and args.numgeo:
        ccx, exe = args.ccx.resolve(strict=True), args.numgeo.resolve(strict=True)
        with ThreadPoolExecutor(args.jobs) as pool:
            # The strip loads take longest and start first
            jobs = [(name, pool.submit(run, name, ccx, exe)) for group, run in ((strip.CASES, replay_strip), (names, replay))
                    for name in group]
            new = {name: job.result() for name, job in jobs}
    failed = []

    def check(name, head, columns, limit):
        """columns: first quantity of numgeo and CalculiX, number of quantities"""
        file = ROOT / 'curves' / (name + '.csv')
        if new and args.write:
            file.parent.mkdir(exist_ok=True)
            np.savetxt(file, new[name][1][::EVERY], '%.6g', ',', '\n', ','.join(head), comments='')
        a = np.loadtxt(file, delimiter=',', skiprows=1)
        if a.shape[1] != len(head) or not np.isfinite(a).all():
            raise RuntimeError('Check ' + str(file))
        i, j, n = columns
        gap, line = abs(a[:, i:i+n] - a[:, j:j+n]).max(), ''
        if new:
            line = f'   all increments {new[name][0]:.5f}'
            gap = max(gap, new[name][0])
            if abs(new[name][1][::EVERY] - a).max() > limit:
                failed.append(name)
        if name in build:
            line = f'   this executable {build[name]:.5f}'
            gap = max(gap, build[name])
        print(f'  {name:20s} {gap:.5f}   largest value {abs(a[:, i:i+n]).max():9.3f}{line}')
        if gap > limit:
            failed.append(name)

    print('Element tests, largest difference of a stress component between CalculiX and numgeo in kPa')
    for name in names:
        check(name, HEAD, (7, 14, 6), TOLERANCE)
    print('Strip load, largest difference of a surface displacement in mm')
    for name in strip.CASES:
        check(name, STRIP_HEAD, (2, 5, 3), STRIP_LOOSE if name in strip.LOOSE else STRIP_TOLERANCE)
    if failed:
        raise SystemExit('Difference too large: ' + ', '.join(sorted(set(failed))))


if __name__ == '__main__':
    main()
