"""SI Fig. S4 (file FigureS3_Contrast.pdf): the speckle contrast beta of the 2021-3
beamtime, measured on the static standard B0005.

A static sample cannot relax, so its g2 is flat at 1 + beta.  (a) g2 of the
standard in one Q bin, with the constant fitted to it; (b) the beta of every Q
bin in xpcs_fit.BETA_BAND, 0.0085-0.0165 A^-1, with the constant fitted to them,
which is the beta of every fit (xpcs_fit.measure_beta).  The script also prints
the change of beta across the band from a straight line and the lower values the
standard reads in the five bins the sample is analysed in.  See the repository
README.  Reads data_2021-3/ only.
"""

import os
import sys

import h5py
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from common.figure_style import (DOUBLE_COL, MS, MEW, LW_THIN, LW_DATA,  # noqa: E402
                                 apply_style, add_minor_grid, label_panels, save_fig)
from nexus_read import read_g2                                           # noqa: E402
from xpcs_fit import BETA_BAND, contrast_by_bin, fit_constant, flat_level, measure_beta  # noqa: E402

DATA = os.path.join(HERE, 'data_2021-3')
STANDARD = os.path.join(DATA, 'Average_B0005_12IDB_Standard_006C_att00_Rq0_00001_00100_results.hdf')
QI = [0, 1, 2, 3, 4]                  # the bins the paper fits
SHOWN = 9                             # the Q bin of panel a, 0.0125 A^-1, the middle of the band

BETA, BETA_ERR = measure_beta(STANDARD, '2021-3 static standard')
q, beta, beta_err = contrast_by_bin(STANDARD)
band = (q >= BETA_BAND[0]) & (q <= BETA_BAND[1])
q_band = q[band]
beta_band = beta[band]
err_band = beta_err[band]
print('beta of each bin in the band: ' + ', '.join([f'{b:.4f}' for b in beta_band]))
print(f'uncertainty of each bin: {err_band.min():.5f}-{err_band.max():.5f}')
chi2_bins = np.sum(((beta_band - BETA) / err_band) ** 2) / (len(beta_band) - 1)
print(f'reduced chi^2 of the bins about beta: {chi2_bins:.0f}')

# Does beta fall with Q across the band?  A straight line through the bins,
# about the middle of the band
Q_MID = 0.5 * (q_band.min() + q_band.max())


def line(x, b0, slope):
    return b0 + slope * (x - Q_MID)


p, cov = curve_fit(line, q_band, beta_band, p0=[BETA, 0.0], sigma=err_band, absolute_sigma=False)
q_span = q_band.max() - q_band.min()
change = 100 * p[1] * q_span / p[0]                       # %
change_err = 100 * np.sqrt(cov[1, 1]) * q_span / p[0]      # %
print(f'straight line across the band: beta changes by {change:+.1f} +/- {change_err:.1f}% '
      f'from {q_band.min():.4f} to {q_band.max():.4f} A^-1')

beta_fitted_bins, beta_fitted_bins_err = fit_constant(beta[QI], beta_err[QI])
print(f'the five fitted bins would give {beta_fitted_bins:.4f} +/- {beta_fitted_bins_err:.4f}, '
      f'{100 * (beta_fitted_bins / BETA - 1):+.1f}%')
outside = []
for i in range(len(q)):
    if not band[i]:
        outside.append(f'{q[i]:.4f} {beta[i]:.4f}')
print('outside the band: ' + ', '.join(outside))

# g2 of the standard in the bin of panel a, over the delays flat_level fits
with h5py.File(STANDARD, 'r') as hf:
    tau, g2, g2e, q_std = read_g2(hf)
used = (tau > 0) & (tau < 2) & np.isfinite(g2[:, SHOWN]) & (g2e[:, SHOWN] > 0)
level, level_err = flat_level(tau, g2[:, SHOWN], g2e[:, SHOWN])
chi2_flat = np.sum(((g2[used, SHOWN] - level) / g2e[used, SHOWN]) ** 2) / (used.sum() - 1)
print(f'panel a, Q = {q_std[SHOWN]:.5f} A^-1: 1 + beta = {level:.4f} +/- {level_err:.4f} over '
      f'{used.sum()} delays, {tau[used].min():.0e}-{tau[used].max():.2f} s, reduced chi^2 {chi2_flat:.2f}')

# --- the figure ---------------------------------------------------------------
apply_style()
fig, (axg, axb) = plt.subplots(1, 2, figsize=(DOUBLE_COL, 2.8))

# (a) g2 of one Q bin and the constant fitted to it
axg.axhspan(level - level_err, level + level_err, color='0.82', lw=0, zorder=1)
axg.axhline(level, color='0.35', lw=LW_DATA, zorder=2,
            label=f'Fit: $1+\\beta$ = {level:.4f} $\\pm$ {level_err:.4f}')
axg.errorbar(tau[used], g2[used, SHOWN], yerr=g2e[used, SHOWN], fmt='o', color='k', mfc='none',
             ms=MS, mew=MEW, elinewidth=LW_THIN, capsize=1.5, capthick=LW_THIN, zorder=3,
             label='Static standard')
axg.set_xscale('log')
axg.set_xlabel(r'Delay Time, $\Delta t$ (s)')
axg.set_ylabel(r'$g_2$')
axg.set_ylim(1.06, 1.22)
axg.text(0.97, 0.95, f'$Q$ = {q_std[SHOWN]:.4f} $\\AA^{{-1}}$', transform=axg.transAxes,
         ha='right', va='top')
add_minor_grid(axg)
axg.legend(loc='lower right')

# (b) beta of every bin in the band and the constant fitted to them; the bin of
# panel a is drawn filled
axb.axhspan(BETA - BETA_ERR, BETA + BETA_ERR, color='0.82', lw=0, zorder=1)
axb.axhline(BETA, color='0.35', lw=LW_DATA, zorder=2,
            label=f'Fit: $\\beta$ = {BETA:.4f} $\\pm$ {BETA_ERR:.4f}')
axb.errorbar(1e3 * q_band, beta_band, yerr=err_band, fmt='o', color='k', mfc='none', ms=MS,
             mew=MEW, elinewidth=LW_THIN, capsize=1.5, capthick=LW_THIN, zorder=3,
             label='Static standard, each $Q$ bin')
axb.plot(1e3 * q[SHOWN], beta[SHOWN], 'o', color='k', ms=MS, mew=MEW, zorder=4)
axb.set_xlabel(r'$Q$ ($10^{-3}$ $\AA^{-1}$)')
axb.set_ylabel(r'Speckle Contrast, $\beta$')
axb.set_ylim(0.134, 0.146)
add_minor_grid(axb)
axb.legend(loc='lower center')

label_panels([axg, axb])
fig.tight_layout()
save_fig(fig, os.path.join(HERE, 'FigureS3_Contrast.pdf'))
