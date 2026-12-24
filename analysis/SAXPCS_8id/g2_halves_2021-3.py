"""SI Fig. S2 (file Figure_Half_Exposure.pdf): I(Q) and g2 from the first and
from the last half of each acquisition, 28.50 C.

For the seven groups of acquisitions of Fig. 2: (a) the absolute,
background-subtracted I(Q) and (b) g2 at the lowest Q bin, from all 100,000
frames of each acquisition, from the first 50,000 and from the last 50,000 (the
files of data_2021-3/ named Average_, FirstHalf_ and LastHalf_).  Stops if a
half was reduced with a q-map (mask, Q bins) other than that of the full
acquisition.

Reads data_2021-3/ only.
"""

import os
import sys

import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from common.figure_style import (DOUBLE_COL, MS, LW_THIN, apply_style,   # noqa: E402
                                 add_minor_grid, key_rows, label_panels, q_label, q_log_ticks,
                                 save_fig)
import xpcs_fit                                                          # noqa: E402
from nexus_read import read_g2                                           # noqa: E402
from series_2021_3 import DATA, abs_iq, acquisitions, group_midpoint     # noqa: E402

RUN = 'H0404_D7_285C10p'              # the 28.50 C experiment
STANDARD = os.path.join(DATA, 'Average_B0005_12IDB_Standard_006C_att00_Rq0_00001_00100_results.hdf')
QI = 0                                # the lowest Q bin, 0.00359 A^-1
Q_LOWEST_FIT = 0.0036                 # A^-1; I(Q) is drawn from the lowest fitted Q bin outward, as in Fig. 2a
FIG = 'Figure_Half_Exposure.pdf'
MARKERS = ['o', 's', '^']
LABELS = ['all 100,000', 'first 50,000', 'last 50,000']

apply_style()
BETA = xpcs_fit.measure_beta(STANDARD, '2021-3 static standard')[0]


def qmap_differences(fp_a, fp_b):
    """Names of the datasets under /xpcs/qmap (mask, blemish map, Q bins) in which two files differ."""
    names = []
    with h5py.File(fp_a, 'r') as ha, h5py.File(fp_b, 'r') as hb:
        qa = ha['/xpcs/qmap']
        qb = hb['/xpcs/qmap']
        for name in sorted(set(qa) | set(qb)):
            if name not in qa or name not in qb:
                names.append(name)
            elif not np.array_equal(qa[name][()], qb[name][()]):
                names.append(name)
    return names


# --- I(Q) and g2 of each group, from all frames and from each half --------------
# Each entry of curves is (delay in s, g2, g2 uncertainty) at the lowest Q bin:
# the full acquisition first, then the first half, then the last half.
frame, t_acq, _, _ = acquisitions(RUN)
groups = []
# The halves were averaged for the groups at the target temperature only, so
# the FirstHalf_ files say which groups those are.
for file_name in sorted(os.listdir(DATA)):
    if not file_name.startswith(f'FirstHalf_Average_{RUN}_'):
        continue
    name = file_name[len('FirstHalf_'):]          # the name of the full-acquisition average
    full = os.path.join(DATA, name)
    first_half = os.path.join(DATA, 'FirstHalf_' + name)
    last_half = os.path.join(DATA, 'LastHalf_' + name)
    for fp in [first_half, last_half]:
        differ = qmap_differences(full, fp)
        if differ:
            raise ValueError(f'{fp}: /xpcs/qmap differs from the full acquisition in {differ}')
    curves = []
    profiles = []                     # (Q, absolute background-subtracted I(Q)), in the same order
    for fp in [full, first_half, last_half]:
        with h5py.File(fp, 'r') as hf:
            tau, g2, g2e, q = read_g2(hf)
        curves.append((tau, g2[:, QI], g2e[:, QI]))
        profiles.append(abs_iq(fp))
    groups.append({'tw': group_midpoint(full, frame, t_acq), 'curves': curves, 'profiles': profiles})
with h5py.File(full, 'r') as hf:
    n_unmasked = int(np.sum(hf['/xpcs/qmap/mask'][()] > 0))
print(f'{RUN}: {len(groups)} groups of acquisitions; both halves of each have the q-map of the '
      f'full acquisition ({n_unmasked} unmasked pixels)')

# --- the figure ---------------------------------------------------------------
t_lo = groups[0]['tw']
t_hi = groups[-1]['tw']
fig, (ax_saxs, ax_g2) = plt.subplots(1, 2, figsize=(DOUBLE_COL, 3.0))
fig.subplots_adjust(left=0.085, right=0.985, top=0.93, bottom=0.31, wspace=0.26)
label_panels([ax_saxs, ax_g2])
time_handles = []
for group in groups:
    # the colour Fig. 2b gives this waiting time
    color = plt.cm.plasma(0.10 + 0.78 * (group['tw'] - t_lo) / (t_hi - t_lo))
    for k in range(3):
        q_static, I = group['profiles'][k]
        drawn = (I > 0) & (q_static >= Q_LOWEST_FIT)
        ax_saxs.plot(q_static[drawn], I[drawn], MARKERS[k], color=color, mfc='none',
                     ms=MS * 0.8, mew=LW_THIN)
        tau, g2, g2e = group['curves'][k]
        ax_g2.errorbar(tau, g2, yerr=g2e, fmt=MARKERS[k], color=color, mfc='none',
                       ms=MS * 0.8, mew=LW_THIN, elinewidth=LW_THIN)
    time_handles.append(Line2D([], [], ls='none', marker='o', color=color, mfc='none', ms=MS,
                               mew=LW_THIN, label=f'{group["tw"]:.0f}'))
ax_saxs.set_xscale('log')
ax_saxs.set_yscale('log')
ax_saxs.set_xlim(3.3e-3, 3.6e-2)
q_log_ticks(ax_saxs)
ax_saxs.set_xlabel(r'$Q$ ($\AA^{-1}$)')
ax_saxs.set_ylabel(r'$I(Q)$ (mm$^{-1}$)')
add_minor_grid(ax_saxs)
ax_g2.axhline(1 + BETA, color='0.4', ls='--', lw=LW_THIN)
ax_g2.set_xscale('log')
ax_g2.set_ylim(0.98, 1.20)
ax_g2.set_xlabel(r'Delay Time, $\Delta t$ (s)')
ax_g2.set_ylabel(r'$g_2$')
ax_g2.text(0.97, 0.97, q_label(q[QI]), transform=ax_g2.transAxes, ha='right', va='top')
add_minor_grid(ax_g2)
shape_handles = []
for k in range(3):
    shape_handles.append(Line2D([], [], ls='none', marker=MARKERS[k], color='k', mfc='none',
                                ms=MS, mew=LW_THIN, label=LABELS[k]))
# one key box under the panels: the waiting times above the marker shapes
key_rows(fig, [(r'$t_w$ (s)', time_handles), ('Frames', shape_handles)], y=0.012)
save_fig(fig, os.path.join(HERE, FIG))
