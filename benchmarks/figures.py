#> author: Jan Machacek, jan-machacek@outlook.com
#>* 22.12.2026, J. Machacek - Figures of the comparison between CalculiX and numgeo
"""Draw the stored curves of benchmarks/curves to docs/figures. Requires matplotlib."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                                                                       # noqa: E402
from matplotlib.ticker import MaxNLocator                                                             # noqa: E402
import numpy as np                                                                                    # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
INK, GREY, FIRST, SECOND = '#25283b', '#586073', '#a04d23', '#006f78'
plt.rcParams.update({'font.size': 10, 'font.family': 'DejaVu Sans', 'svg.fonttype': 'path', 'svg.hashsalt': 'numgeo-hypo',
                     'axes.labelcolor': INK, 'text.color': INK, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': '#ced2d9', 'xtick.color': GREY, 'ytick.color': GREY, 'xtick.major.size': 0,
                     'ytick.major.size': 0, 'axes.grid': True, 'grid.color': '#e5e6eb', 'axes.axisbelow': True,
                     'axes.titlesize': 11, 'axes.titleweight': 'bold', 'lines.solid_capstyle': 'round'})
NUMGEO = dict(color=FIRST, lw=2, label='numgeo')
CALCULIX = dict(color=SECOND, marker='o', ls='', mfc='white', mew=1.3, ms=5, label='CalculiX')


def read(name):
    return np.genfromtxt(ROOT / 'benchmarks/curves' / (name + '.csv'), delimiter=',', names=True)


def stress(a, host, k):
    return -a[f'{host}_stress{k}']


def pair(ax, x, y, points=22):
    """x, y: functions of the host. The markers are equally spaced along the curve."""
    ax.plot(x('numgeo'), y('numgeo'), **NUMGEO)
    u, v = x('CalculiX'), y('CalculiX')
    s = np.r_[0, np.cumsum(np.hypot(np.diff(u)/np.ptp(u), np.diff(v)/np.ptp(v)))]
    select = np.unique(np.searchsorted(s, np.linspace(0, s[-1], points)).clip(0, len(u)-1))
    ax.plot(u[select], v[select], **CALCULIX)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(MaxNLocator(5))


def finish(fig, name, legend):
    if legend:
        handles, labels = fig.axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc='upper center', ncol=2, frameon=False)
    fig.savefig(ROOT / 'docs/figures' / (name + '.svg'), metadata={'Date': None, 'Creator': 'numgeo'})
    plt.close(fig)


def element_tests():
    fig, axes = plt.subplots(4, 3, figsize=(10, 12), constrained_layout=True)
    fig.get_layout_engine().set(rect=(0, 0, 1, .965))
    for col, model in enumerate(('IGS', 'ISA', 'GIS')):
        a = {path: read(f'{model}-{path}'.lower()) for path in ('oed', 'tcd', 'tcu', 'dss')}
        ax = axes[:, col]
        ax[0].set_title('Hypo-' + model)
        b = a['oed']
        pair(ax[0], lambda h: stress(b, h, '33'), lambda h: b[h + '_void_ratio'])
        ax[0].set_xlabel('Axial stress (kPa)')
        c = a['tcd']
        pair(ax[1], lambda h: -100*c['strain33'], lambda h: stress(c, h, '33') - stress(c, h, '11'))
        ax[1].set_xlabel('Axial strain (%)')
        d = a['tcu']
        pair(ax[2], lambda h: sum(stress(d, h, k) for k in ('11', '22', '33'))/3,
             lambda h: stress(d, h, '33') - stress(d, h, '11'))
        ax[2].set_xlabel("Mean effective stress p' (kPa)")
        e = a['dss']
        pair(ax[3], lambda h: stress(e, h, '22'), lambda h: e[h + '_stress12'], 45)
        ax[3].set_xlabel("Effective normal stress (kPa)")
    for ax, label in zip(axes[:, 0], ('Oedometric compression\nVoid ratio', 'Drained triaxial test\nq (kPa)',
                                      'Undrained triaxial test\nq (kPa)', 'Cyclic simple shear\nShear stress (kPa)')):
        ax.set_ylabel(label)
    finish(fig, 'element-tests', True)


def strip_load():
    fig, axes = plt.subplots(1, 4, figsize=(11, 3.9), sharex=True, sharey=True, constrained_layout=True)
    fig.get_layout_engine().set(rect=(0, 0, 1, .91))
    names = ('strip-igs', 'strip-isa', 'strip-isa-explicit', 'strip-gis')
    for ax, name, title in zip(axes, names, ('Hypo-IGS', 'Hypo-ISA', 'Hypo-ISA, explicit', 'Hypo-GIS')):
        a = read(name)
        pair(ax, lambda h: a['pressure'], lambda h: a[h + '_centre'])
        ax.set_title(title)
        ax.set_xlabel('Pressure (kPa)')
    axes[0].set_ylabel('Settlement at the centre (mm)')
    axes[0].invert_yaxis()
    finish(fig, 'strip', True)


def isa_update():
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    a, b = read('isa-increments'), read('isa-increment-size')
    left.plot(a['increments'], a['explicit_mean_pressure'], color=FIRST, lw=2, marker='o', ms=5)
    left.plot(a['increments'], a['implicit_mean_pressure'], color=SECOND, lw=2, marker='o', ms=5)
    left.set_xscale('log')
    left.set_ylim(400, 600)
    left.set_xlabel('Number of increments')
    left.set_ylabel("p' at the end (kPa)")
    left.set_title('Undrained triaxial compression')
    left.annotate('explicit', (8000, 556), xytext=(6, 5), textcoords='offset points')
    left.annotate('implicit', (3000, a['implicit_mean_pressure'][6]), xytext=(0, -16), textcoords='offset points')
    right.plot(1e4*b['size'], -b['explicit_stress22'], color=FIRST, lw=1.2, label='explicit')
    right.plot(1e4*b['size'], -b['implicit_stress22'], color=SECOND, lw=2, label='implicit')
    right.set_xlabel('Size of one strain increment (10$^{-4}$)')
    right.set_ylabel('Vertical stress (kPa)')
    right.set_title('Stress after one increment')
    right.legend(frameon=False, loc='upper left')
    finish(fig, 'isa-update', False)


if __name__ == '__main__':
    element_tests()
    strip_load()
    isa_update()
