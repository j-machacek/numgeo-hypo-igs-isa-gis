# -*- coding: utf-8 -*-
"""
Triaxial CU Test Plotter
Automatisches Einlesen und Plotten nach Modellgruppen (ISA, GIS, IGS)
"""

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams['xtick.direction'] = 'in'
plt.rcParams['ytick.direction'] = 'in'

# -----------------------------------------------------------------------------
# Hilfsfunktionen
# -----------------------------------------------------------------------------
def cm2inch(*tupl):
    inch = 2.54
    if isinstance(tupl[0], tuple):
        return tuple(i/inch for i in tupl[0])
    else:
        return tuple(i/inch for i in tupl)

def load_data(filepath):
    """Liest eine .out-Datei ein und gibt berechnete Größen zurück."""
    data = pd.read_csv(filepath, skipinitialspace=False, delim_whitespace=True)
    eps11 = -data['stran(1)'] * 100.
    eps22 = -data['stran(2)'] * 100.
    eps33 = -data['stran(3)'] * 100.
    s11 = -data['stress(1)']
    s22 = -data['stress(2)']
    s33 = -data['stress(3)']
    p = (s11 + s22 + s33) / 3.
    q = s11 - s22
    return eps11, p, q

# -----------------------------------------------------------------------------
# Dateigruppen definieren: { Gruppenname : [Dateipfad1, Dateipfad2, ...] }
# Gleiche Farbe pro Gruppe; Legende zeigt nur den Gruppennamen.
# -----------------------------------------------------------------------------
file_groups = {
    'IGS': [
        'output_CU_1_IGS.out',
        'output_CU_2_IGS.out',
    ],
    'GIS': [
        'output_CU_1_GIS.out',
        'output_CU_2_GIS.out',
    ],
    'ISA': [
        'output_CU_1_ISA.out',
        'output_CU_2_ISA.out',
    ],
}

# Farbe pro Gruppe
group_colors = {
    'IGS': 'blue',
    'GIS': 'red',
    'ISA': 'green',
}

# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------
height = 6    # cm
width  = 8.5  # cm

fig, (sp1, sp2) = plt.subplots(
    nrows=1, ncols=2,
    figsize=cm2inch(2 * width, height),
    dpi=200, facecolor='white'
)

for group_name, files in file_groups.items():
    color = group_colors[group_name]
    label_used = False  # Legende nur einmal pro Gruppe

    for filepath in files:
        try:
            eps11, p, q = load_data(filepath)
        except FileNotFoundError:
            print(f"Datei nicht gefunden, wird übersprungen: {filepath}")
            continue
        except Exception as e:
            print(f"Fehler beim Laden von {filepath}: {e}")
            continue

        # Label nur beim ersten Datei der Gruppe setzen
        label = group_name if not label_used else None
        label_used = True

        sp1.plot(eps11, q, color=color, ls='-', lw=0.75, zorder=1, label=label)
        sp2.plot(p,     q, color=color, ls='-', lw=0.75, zorder=1)

# Achsenbeschriftungen
sp1.set_xlabel('$\\varepsilon_{1}$ in %')
sp1.set_ylabel('$q$ in kPa')
sp1.legend(loc='best')

# sp2.set_xlim(100, 300)
sp2.set_xlabel('$p$ in kPa')
sp2.set_ylabel('$q$ in kPa')

plt.tight_layout(w_pad=1.2)
plt.show()
fig.savefig('triax_CU.pdf', bbox_inches='tight')
fig.savefig('triax_CU.png', bbox_inches='tight')