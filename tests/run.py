#> author: Jan Machacek, jan-machacek@outlook.com
#>* 22.12.2026, J. Machacek - Test the entries for CalculiX and Abaqus without a solver
"""Compile and test the UMAT. Requires GNU Fortran and numpy.

The strain-controlled element tests in benchmarks/curves are repeated at a material point and compared with numgeo.
--numgeo-source additionally compares the statements of the constitutive model with a source tree of numgeo.
"""
import argparse
import difflib
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'benchmarks'))
import decks                                                                                          # noqa: E402

FLAGS = ['-O2', '-frecursive', '-fcheck=all', '-ffpe-trap=invalid,zero,overflow', '-ffree-form',
         '-ffree-line-length-none']


def compare_source(tree):
    def statements(file):
        text = file.read_text(encoding='utf-8-sig').replace('_isa_igs_gis', '_isa_igs')
        text = re.sub(r'!.*', '', text)
        text = re.sub(r'&[ \t]*\n\s*&?', '', text)
        return [re.sub(r'\s+', ' ', s.strip()) for s in text.splitlines()
                if s.strip() and not re.match(r'\s*use\b', s, re.I)]

    native = tree / 'src/materials/models/material_hypoplasticity_isa_igs_.f90'
    difference = list(difflib.unified_diff(statements(native),
                                           statements(ROOT / 'src/material_hypoplasticity_isa_igs_gis_.f90'),
                                           'numgeo', 'UMAT', lineterm=''))
    if difference:
        raise SystemExit('The constitutive models differ\n' + '\n'.join(difference[:60]))
    print('PASS same statements as numgeo')


def compare_paths(exe):
    for name, (model, path, optional) in decks.cases().items():
        count, turns = decks.PATHS[path]
        if turns[0][0] is None:
            continue        # stress-controlled
        props = decks.MODELS[model] + [optional.get(k, d) for k, d in zip(decks.OPTIONAL, decks.DEFAULT)][:8 if model == 'ISA' else 7]
        state = decks.state(model)
        lines = ['HYPO-' + model, f'{len(props)} {len(state)} {count} {len(turns)}']
        lines += [' '.join(map(repr, v)) for v in [props, [decks.STRESS]*3 + [0.]*3, state] + [list(map(float, t)) for t in turns]]
        out = subprocess.run([exe, 'path'], input='\n'.join(lines) + '\n', check=True, text=True, stdout=subprocess.PIPE).stdout
        a = np.loadtxt(out.splitlines())[9::10]
        b = np.loadtxt(ROOT / 'benchmarks/curves' / (name + '.csv'), delimiter=',', skiprows=1)[1:, 7:14]
        gap = abs(a - b).max()
        if gap > 0.01:
            raise SystemExit(f'{name} differs from numgeo by {gap} kPa')
        print(f'PASS {name:18s} largest difference to numgeo {gap:.4f} kPa')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--numgeo-source', type=Path, help='source tree of numgeo')
    args = parser.parse_args()
    if args.numgeo_source:
        compare_source(args.numgeo_source)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        subprocess.run([sys.executable, ROOT / 'tools/bundle.py', tmp / 'user.for'], check=True)
        hosts = {'calculix': [ROOT / 'src/ccx_umat.f90'], 'abaqus': [tmp / 'user.for', ROOT / 'tests/xit.f90']}
        for host, sources in hosts.items():
            exe = tmp / (host + '.exe')
            subprocess.run(['gfortran'] + FLAGS + ['-J', tmp] + sources + [ROOT / 'tests/verify.f90', '-o', exe], check=True)
            subprocess.run([exe], check=True, cwd=tmp)
            for mode in ('name', 'nprops', 'nstatv', 'state'):
                p = subprocess.run([exe, mode], cwd=tmp, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                message = p.stderr + ''.join(f.read_text() for f in tmp.glob('fort.7'))
                if p.returncode == 0 or 'numgeo UMAT' not in message:
                    raise SystemExit(f'{host}: no message for incorrect input ({mode})')
            print('PASS messages for incorrect input,', host)
        compare_paths(tmp / 'calculix.exe')


if __name__ == '__main__':
    main()
