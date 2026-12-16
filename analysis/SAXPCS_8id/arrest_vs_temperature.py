"""Figures 3 to 5 and SI Figs. S9 and S10: how arrest and assembly depend on temperature.

Writes, next to this script,
  Figure4_Arrest_vs_Temperature.pdf   Fig. 3: f against t_w and against the rescaled time t~
  Figure5_Shared_Temperature_Scaling.pdf   Fig. 4: the low-Q intensity against t~, and f against it
  Figure6_Enthalpy_Barrier.pdf        Fig. 5: the time to half arrest against T, with bands of slope
  FigureS11_Collapse_AllQ.pdf         SI Fig. S9: the collapse in the four higher Q bins
  FigureS13_Half_Arrest_Ramp.pdf      SI Fig. S10: Fig. 5 with the heating ramp counted
and prints the numbers the text quotes with them.

Reads data_2021-3/ only.  The analysis choices are explained in the repository README.
"""

import os
import sys

import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter
from scipy.integrate import trapezoid
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from common.figure_style import (SINGLE_COL, DOUBLE_COL, DOUBLE_COL_NARROW, MS, MS_SPARSE, MEW,  # noqa: E402
                                 LW_THIN, LW_DATA, apply_style, add_minor_grid, hsv_colors,
                                 key_rows, label_panels, save_fig)
import xpcs_fit                                                           # noqa: E402
from nexus_read import read_start_time, read_g2                           # noqa: E402
from series_2021_3 import (DATA, BAND, T_HUES, T_MARKERS, abs_iq, acquisitions,  # noqa: E402
                           band_intensity, group_files, group_midpoint)

STANDARD = os.path.join(DATA, 'Average_B0005_12IDB_Standard_006C_att00_Rq0_00001_00100_results.hdf')

QI = [0, 1, 2, 3, 4]                  # the five fitted Q bins, as in Figure 2
Q0 = 0                                # the lowest: the largest length scale
ERR_MAX = 0.016                       # noise limit, as in Figure 2
CHI2_MAX = 10.0
T_REF = 28.00                         # C, reference temperature T0, chosen arbitrarily
N_BOOT = 200                          # bootstrap resamples of whole groups
F_ERR_FLOOR = 0.01                    # smallest weight-defining uncertainty on f

RUNS = {'H0402_D8_280C10p': 28.00, 'H0407_D6_282C10p': 28.25,
        'H0404_D7_285C10p': 28.50, 'H0413_D9_287C10p': 28.75}

xpcs_fit.CONTRAST = xpcs_fit.measure_beta(STANDARD, '2021-3 static standard')


# --- every group of every isothermal experiment: f in all five bins, and the SAXS
series = {}                           # run -> (T, t_w, f[group, bin], f_err[group, bin]) of the fitted groups
saxs = {}                             # run -> (T, t_w, band intensity) of every group at the target
base = {}                             # run -> band intensity of the first 20 acquisitions of the ramp, ~20 C
hold_files = {}                       # run -> every group at the target
D0S = {}                              # run -> D0 (A^2/s) of each fitted group, in the order of series
RAMP = {}                             # T -> (s from t_w = 0, RTD reading - T) of every acquisition up to t_w = 0
QVALS = None
for run, T in RUNS.items():
    frame, t_acq, T_rtd, t0 = acquisitions(run)
    RAMP[T] = (t_acq[t_acq <= 0], T_rtd[t_acq <= 0] - T)
    files = group_files(run)
    base[run] = band_intensity(files[0])
    t_fit = []
    f_fit = []
    e_fit = []
    d_fit = []
    t_all = []
    I_all = []
    hold_files[run] = []
    for fp in files:
        with h5py.File(fp, 'r') as hf:
            start = (read_start_time(hf) - t0).total_seconds()
            tau, g2, g2e, q = read_g2(hf)
        if start < 0:
            continue                  # a group of the ramp
        tw = group_midpoint(fp, frame, t_acq)
        t_all.append(tw)
        I_all.append(band_intensity(fp))
        hold_files[run].append(fp)
        if np.median(g2e[(tau > 1e-4) & (tau < 1e-2), 0]) > ERR_MAX:
            continue                  # too noisy to fit
        r = xpcs_fit.fit_seeded(tau, g2, g2e, QI, q)
        if r is None or r['red_chi2'] >= CHI2_MAX:
            continue
        t_fit.append(tw)
        f_row = []
        e_row = []
        for i in QI:
            f_row.append(r['per_q'][i]['f'])
            e_row.append(r['per_q'][i]['f_err'])
        f_fit.append(f_row)
        e_fit.append(e_row)
        d_fit.append(r['D0'])
        QVALS = np.array([q[i] for i in QI])
    series[run] = (T, np.array(t_fit), np.array(f_fit), np.array(e_fit))
    D0S[run] = np.array(d_fit)
    saxs[run] = (T, np.array(t_all), np.array(I_all))
    print(f'  {T:.2f} C: {len(t_fit)} groups, t_w {t_fit[0]:.0f}-{t_fit[-1]:.0f} s, '
          f'f0 {f_fit[0][Q0]:.2f} -> {f_fit[-1][Q0]:.2f}')

# every (group, bin) of every isothermal experiment in flat arrays
pool_T = []
pool_t = []
pool_q = []
pool_f = []
pool_e = []
for T, t, F, E in series.values():
    for k in range(len(t)):
        for qi in range(len(QI)):
            pool_T.append(T)
            pool_t.append(t[k])
            pool_q.append(QVALS[qi])
            pool_f.append(F[k, qi])
            pool_e.append(max(E[k, qi], F_ERR_FLOOR))
POOL_T = np.array(pool_T)
POOL_T_W = np.array(pool_t)
POOL_Q = np.array(pool_q)
POOL_F = np.array(pool_f)
POOL_E = np.array(pool_e)


# --- the ramp before t_w = 0 ---------------------------------------------------
def ramp_time(T, ts):
    """Time (s, counted at the target temperature) that the rescaled time of scaling
    temperature ts advances on the way to the target T (C), before t_w = 0:
    exp[(T_RTD - T)/ts] integrated over the recorded RTD readings."""
    t_ramp, below = RAMP[T]
    return float(trapezoid(np.exp(below / ts), t_ramp))


# --- one master curve per Q bin, T_s free or held fixed -----------------------
def bin_resid(p, qi, ts_fixed, sel, ramp):
    """Weighted residuals of the master curve in bin qi; p = (A, ln t~_c, n[, T_s]).
    sel, if given, picks (and may repeat) the groups used, for the bootstrap.
    With ramp, every waiting time also counts ramp_time at the T_s being tried."""
    m = POOL_Q == QVALS[qi]
    T = POOL_T[m]
    t = POOL_T_W[m]
    f = POOL_F[m]
    e = POOL_E[m]
    if sel is not None:
        T = T[sel]
        t = t[sel]
        f = f[sel]
        e = e[sel]
    A = p[0]
    lxc = p[1]
    n = p[2]
    if ts_fixed is None:
        ts = p[3]
    else:
        ts = ts_fixed
    if ramp:
        added = np.zeros(len(t))
        for T_run in RAMP:
            added[T == T_run] = ramp_time(T_run, ts)
        t = t + added
    return (A / (1.0 + (t * np.exp((T - T_REF) / ts) / np.exp(lxc)) ** n) - f) / e


def fit_bin(qi, ts_fixed=None, sel=None, ramp=False):
    """Master-curve fit of bin qi: (parameters, chi^2, number of points)."""
    if ts_fixed is None:
        p0 = [0.93, np.log(2e4), 3.5, 0.25]
        lo = [0.5, 0.0, 0.3, 0.05]
        hi = [1.3, 25.0, 12.0, 3.0]
    else:
        p0 = [0.93, np.log(2e4), 3.5]
        lo = [0.5, 0.0, 0.3]
        hi = [1.3, 25.0, 12.0]
    out = least_squares(bin_resid, p0, bounds=(lo, hi), max_nfev=40000, args=(qi, ts_fixed, sel, ramp))
    return out.x, float(np.sum(out.fun ** 2)), len(out.fun)


def bootstrap_ts(qi, rng, ramp=False):
    """T_s of bin qi over N_BOOT resamples of its groups."""
    n = int(np.sum(POOL_Q == QVALS[qi]))
    values = np.zeros(N_BOOT)
    for b in range(N_BOOT):
        sel = rng.integers(0, n, n)
        values[b] = fit_bin(qi, sel=sel, ramp=ramp)[0][3]
    return values


# Figure 3b: the lowest Q, every isothermal experiment
rng = np.random.default_rng(0)
params, CHI_Q0, N_Q0 = fit_bin(Q0)
AMP, LXC, NEXP, TS = params
TS_UNC = float(np.std(bootstrap_ts(Q0, rng), ddof=1))
CHI_FLAT = fit_bin(Q0, ts_fixed=1e4)[1]          # the same curve without rescaling

# SI Fig. S9: each bin on its own, and each bin's t~_c at the T_s of Figure 3b
TS_BIN = []
TS_BIN_ERR = []
XC_BIN = []
XC_BIN_ERR = []
GAIN = []
for qi in range(len(QI)):
    x, chi, n = fit_bin(qi)
    TS_BIN.append(x[3])
    if qi == Q0:
        TS_BIN_ERR.append(TS_UNC)
    else:
        TS_BIN_ERR.append(np.std(bootstrap_ts(qi, rng), ddof=1))
    GAIN.append(np.sqrt(fit_bin(qi, ts_fixed=1e4)[1] / chi))
    XC_BIN.append(np.exp(fit_bin(qi, ts_fixed=TS)[0][1]))
    xc_resampled = []
    for b in range(N_BOOT):
        sel = rng.integers(0, n, n)
        xc_resampled.append(np.exp(fit_bin(qi, ts_fixed=TS, sel=sel)[0][1]))
    XC_BIN_ERR.append(np.std(xc_resampled, ddof=1))
TS_BIN = np.array(TS_BIN)
TS_BIN_ERR = np.array(TS_BIN_ERR)
XC_BIN = np.array(XC_BIN)
XC_BIN_ERR = np.array(XC_BIN_ERR)

print(f'\ncollapse at the lowest Q ({QVALS[Q0]:.5f} A^-1, {2 * np.pi / QVALS[Q0] / 10:.0f} nm), '
      f'all {len(RUNS)} holds ({N_Q0} groups):')
print(f'   T_s = {TS:.3f} +/- {TS_UNC:.3f} K,  t~_c = {np.exp(LXC):.0f} s, n = {NEXP:.2f}, A = {AMP:.3f}')
residual_scaled = np.sqrt(CHI_Q0 / (N_Q0 - 4))
residual_flat = np.sqrt(CHI_FLAT / (N_Q0 - 3))
print(f'   residual {residual_scaled:.1f} fit uncertainties, against '
      f'{residual_flat:.1f} without rescaling '
      f'({residual_flat / residual_scaled:.1f}x better)')
print(f'   rate ratio over 0.25 K: {np.exp(0.25 / TS):.1f}x; over 0.5 K: {np.exp(0.5 / TS):.1f}x')
print('\nT_s collapsing each Q bin on its own (bootstrap), and each bin\'s t~_c at the T_s of Figure 3b:')
for k in range(len(QI)):
    q = QVALS[k]
    print(f'   Q = {q:.5f} A^-1 ({2 * np.pi / q / 10:4.0f} nm): T_s = {TS_BIN[k]:.3f} +/- {TS_BIN_ERR[k]:.3f} K, '
          f'residual {GAIN[k]:.1f}x better than unrescaled; t~_c = {XC_BIN[k]:6.0f} +/- {XC_BIN_ERR[k]:4.0f} s')
print(f'   per-bin T_s range {TS_BIN.min():.2f}-{TS_BIN.max():.2f} K; '
      f't~_c at {2 * np.pi / QVALS[-1] / 10:.0f} nm is {XC_BIN[-1] / XC_BIN[0]:.2f}x that at '
      f'{2 * np.pi / QVALS[0] / 10:.0f} nm')

print('\nfirst group of each hold at the lowest Q, data - master curve:')
for run, (T, t, F, E) in series.items():
    f_curve = AMP / (1 + (t[0] * np.exp((T - T_REF) / TS) / np.exp(LXC)) ** NEXP)
    print(f'   {T:.2f} C at t_w {t[0]:.0f} s: f {F[0, Q0]:.2f}, curve {f_curve:.2f} ({F[0, Q0] - f_curve:+.2f})')
T_2800, t_2800, F_2800, E_2800 = series['H0402_D8_280C10p']
t_half_2800 = np.exp(LXC) * (AMP / 0.5 - 1) ** (1 / NEXP)      # t_w at which the curve reaches f = 0.5
print(f'28.00 C reaches f = 0.5 on this curve at t_w = {t_half_2800:.0f} s; '
      f'its hold ran to {t_2800[-1]:.0f} s with f still {F_2800[-1, Q0]:.2f}')


# --- the SAXS of the same groups, on the same rescaled time axis --------------------------
def saxs_log_points(ts, curves, ramp=False):
    """log t~ and log I of every group in curves, t~ = t_w exp[(T - T0)/ts].
    With ramp, every waiting time also counts ramp_time at ts."""
    lx_parts = []
    ly_parts = []
    for T, t, I in curves.values():
        if ramp:
            t = t + ramp_time(T, ts)
        lx_parts.append(np.log(t * np.exp((T - T_REF) / ts)))
        ly_parts.append(np.log(I))
    return np.concatenate(lx_parts), np.concatenate(ly_parts)


def saxs_master(lx, p):
    """ln I of the master curve of the SAXS at ln t~ = lx: I = I_inf / [1 + (t_I/t~)^m],
    the form of the master curve of f, rising; p = (ln I_inf, ln t_I, m)."""
    return p[0] - np.log(1.0 + np.exp(-p[2] * (lx - p[1])))


def saxs_resid(p, curves, ts_fixed, ramp):
    """Residuals in ln I of the master curve of the SAXS; p = (ln I_inf, ln t_I, m[, T_s])."""
    if ts_fixed is None:
        ts = p[3]
    else:
        ts = ts_fixed
    lx, ly = saxs_log_points(ts, curves, ramp)
    return saxs_master(lx, p) - ly


def fit_saxs(curves, ts_fixed=None, ramp=False):
    """Master-curve fit of the SAXS, T_s free or held fixed: (parameters, sum of
    squared residuals in ln I).  Unweighted, over every group in curves."""
    I_top = 0.0
    for T, t, I in curves.values():
        I_top = max(I_top, float(np.max(I)))
    p0 = [np.log(1.2 * I_top), np.log(1e4), 1.0]
    lo = [np.log(0.1 * I_top), 0.0, 0.2]
    hi = [np.log(100 * I_top), 25.0, 6.0]
    if ts_fixed is None:
        p0.append(0.25)
        lo.append(0.05)
        hi.append(3.0)
    out = least_squares(saxs_resid, p0, bounds=(lo, hi), max_nfev=40000, args=(curves, ts_fixed, ramp))
    return out.x, float(np.sum(out.fun ** 2))


SAXS_PAR, SAXS_RSS = fit_saxs(saxs)
TS_SAXS = float(SAXS_PAR[3])

# Figure 4a: the master curve of the SAXS at the T_s of Figure 3b, the time axis of that panel
SAXS_PAR_F, SAXS_RSS_F = fit_saxs(saxs, ts_fixed=TS)
SAXS_LX, SAXS_LY = saxs_log_points(TS, saxs)


def bootstrap_ts_saxs(rng, ramp=False):
    """T_s of the master curve of the SAXS over N_BOOT resamples of whole groups
    drawn with replacement from all the isothermal experiments, as
    bootstrap_ts() does for f.  Each resampled group enters as a one-point curve,
    so a group drawn twice counts twice."""
    pool = []
    for T, t, I in saxs.values():
        for k in range(len(t)):
            pool.append((T, t[k], I[k]))
    values = np.zeros(N_BOOT)
    for b in range(N_BOOT):
        sel = rng.integers(0, len(pool), len(pool))
        curves = {}
        for j in range(len(sel)):
            T, t_one, I_one = pool[sel[j]]
            curves[j] = (T, np.array([t_one]), np.array([I_one]))
        values[b] = fit_saxs(curves, ramp=ramp)[0][3]
    return values


# its own generator, so that the resamples of f above keep their random numbers
TS_SAXS_UNC = float(np.std(bootstrap_ts_saxs(np.random.default_rng(0)), ddof=1))
SAXS_RMS = np.sqrt(SAXS_RSS / (len(SAXS_LY) - 4))        # rms residual in ln I
SAXS_RSS_FLAT = fit_saxs(saxs, ts_fixed=1e4)[1]            # the same curve without rescaling
print(f'\nSAXS band intensity ({BAND[0]}-{BAND[1]} A^-1), all {len(SAXS_LY)} hold groups on t_w exp[(T-T0)/T_s]:')
print(f'   master curve I_inf/[1 + (t_I/t~)^m] with T_s free: T_s = {TS_SAXS:.3f} +/- {TS_SAXS_UNC:.3f} K '
      f'(bootstrap over groups, {N_BOOT} resamples); I_inf = {np.exp(SAXS_PAR[0]):.1f} mm^-1, '
      f't_I = {np.exp(SAXS_PAR[1]):.0f} s, m = {SAXS_PAR[2]:.2f}')
print(f'   the data scatter about it by {100 * (np.exp(SAXS_RMS) - 1):.0f}% (rms);  the sum of squared residuals at the '
      f'f value {TS:.3f} K is {SAXS_RSS_F / SAXS_RSS:.2f}x the minimum and '
      f'{SAXS_RSS_FLAT / SAXS_RSS_F:.0f}x smaller than without rescaling')
print(f'   at the f value {TS:.3f} K (Figure 4a): I_inf = {np.exp(SAXS_PAR_F[0]):.1f} mm^-1, '
      f't_I = {np.exp(SAXS_PAR_F[1]):.0f} s, m = {SAXS_PAR_F[2]:.2f}')

# The form of the master curve is empirical.  A cubic in ln I against ln t~ in its
# place, with T_s on a grid of 0.005 K, gives the same T_s.
TS_GRID = np.linspace(0.10, 1.50, 281)
rss_cubic = np.zeros(len(TS_GRID))
for k in range(len(TS_GRID)):
    lx, ly = saxs_log_points(TS_GRID[k], saxs)
    rss_cubic[k] = np.sum((ly - np.polyval(np.polyfit(lx, ly, 3), lx)) ** 2)
TS_SAXS_CUBIC = TS_GRID[np.argmin(rss_cubic)]
print(f'   a cubic in ln I against ln t~ in place of the master curve: T_s = {TS_SAXS_CUBIC:.3f} K')

# Figure 4b: the master curves of f and of the SAXS, paired at the same t~, give f against
# the low-Q intensity with no further parameter.  Where that line passes f = 0.5:
T_HALF_CURVES = np.exp(LXC) * (AMP / 0.5 - 1) ** (1 / NEXP)
I_HALF_CURVES = float(np.exp(saxs_master(np.log(T_HALF_CURVES), SAXS_PAR_F)))
print(f'   the two master curves paired at the same t~ pass f = 0.5 at {I_HALF_CURVES:.1f} mm^-1')
# That line exists only below the plateau I_inf of the SAXS master curve.  Groups above it:
I_INF_F = float(np.exp(SAXS_PAR_F[0]))
for run, (T, t, I) in saxs.items():
    for k in range(len(t)):
        if I[k] > I_INF_F:
            lx_one = np.log(t[k] * np.exp((T - T_REF) / TS))
            print(f'   {T:.2f} C at t_w {t[k]:.0f} s: {I[k]:.1f} mm^-1 is above I_inf = {I_INF_F:.1f} mm^-1 '
                  f'and {I[k] / np.exp(saxs_master(lx_one, SAXS_PAR_F)):.2f}x the master curve at its t~')


def crossing(f0, t, threshold):
    """t_w at which f0 first falls below threshold, interpolated between the two
    groups that bracket it, or None if it never does so after the first group."""
    below = np.nonzero(f0 < threshold)[0]
    if len(below) == 0 or below[0] == 0:
        return None
    j = below[0]
    return np.interp(threshold, [f0[j], f0[j - 1]], [t[j], t[j - 1]])


# Half arrest: f at the lowest Q falls to 0.5.
HALF = {}
for run, (T, t, F, E) in series.items():
    f0 = F[:, Q0]
    T_s, t_s, I_s = saxs[run]
    if not np.any(f0 < 0.5):
        print(f'   {T:.2f} C: f0 never reaches 0.5; band {I_s[-1]:.1f} mm^-1 at the end (f0 {f0[-1]:.2f}), '
              f'{I_s[-1] / base[run]:.0f}x its ~20 C level of {base[run]:.3f}')
        continue
    j = np.nonzero(f0 < 0.5)[0][0]
    t_half = np.interp(0.5, [f0[j], f0[j - 1]], [t[j], t[j - 1]])
    I_half = float(np.interp(t_half, t_s, I_s))
    HALF[T] = (t_half, I_half)
    print(f'   {T:.2f} C: half arrested at t_w {t_half:.0f} s, band {I_half:.1f} mm^-1 = {I_half / base[run]:.0f}x its '
          f'~20 C level; then {I_s[-1] / I_half:.1f}x more by the end, while f0 falls 0.50 -> {f0[-1]:.2f}')
print(f'   time to f0 = 0.5 shortens {HALF[28.25][0] / HALF[28.75][0]:.1f}-fold from 28.25 to 28.75 C')

# Any other threshold on the fall of f gives the same picture.
print('\nthe half-arrest threshold: band intensity where f0 crosses it, and the growth after it')
for threshold in (0.3, 0.4, 0.5, 0.6, 0.7):
    cells = []
    for run, (T, t, F, E) in series.items():
        t_cross = crossing(F[:, Q0], t, threshold)
        if t_cross is None:
            continue
        T_s, t_s, I_s = saxs[run]
        I_cross = float(np.interp(t_cross, t_s, I_s))
        cells.append(f'{T:.2f} C {I_cross:.1f} mm^-1, then {I_s[-1] / I_cross:.2f}x')
    print(f'   f0 = {threshold:.1f}: ' + '; '.join(cells))

# BAND spans the length scales of the five fitted bins; other bands superpose at the same T_s.
print('\nthe band: T_s that superposes the SAXS on its own, other Q bands')
for q_lo, q_hi in [(0.0031, 0.0081), (0.005, 0.010), (0.008, 0.016), (0.012, 0.030)]:
    other = {}
    for run, (T, t_s, I_s) in saxs.items():
        values = []
        for fp in hold_files[run]:
            q, I = abs_iq(fp)
            values.append(float(np.mean(I[(q >= q_lo) & (q < q_hi)])))
        other[run] = (T, t_s, np.array(values))
    par_other, rss_other = fit_saxs(other)
    rss_other_flat = fit_saxs(other, ts_fixed=1e4)[1]
    print(f'   {q_lo:.4f}-{q_hi:.4f} A^-1: T_s {par_other[3]:.3f} K, scatter '
          f'{rss_other_flat / rss_other:.0f}x smaller than without rescaling')


# --- enthalpy barrier and bond number -----------------------------------------
# dH = R T^2 / T_s (README).  An Arrhenius analysis reports the same number as the
# activation energy E_a, which is why the variables below are named EA.
R_GAS = 8.314462618                    # J mol^-1 K^-1
T_MEAN = 273.15 + np.mean(list(RUNS.values()))   # K, mean of the four temperatures
EA = R_GAS * T_MEAN**2 / TS            # J mol^-1
EA_UNC = EA * TS_UNC / TS
print(f'\nenthalpy barrier at T = {T_MEAN:.1f} K: dH = R T^2/T_s = {EA / (R_GAS * T_MEAN):.0f} '
      f'+/- {EA_UNC / (R_GAS * T_MEAN):.0f} k_B T = {EA / 1e6:.2f} +/- {EA_UNC / 1e6:.2f} MJ/mol')

# With the transition-state prefactor nu = k_B T/h (Eyring) the slope is
# (dH + RT)/(R T^2), so the enthalpy barrier is RT smaller.
DH_ACT = EA - R_GAS * T_MEAN
print(f'   with the prefactor k_B T/h: dH = R T^2/T_s - RT = {DH_ACT / 1e6:.2f} MJ/mol')

# The enthalpy barrier belongs to the temperature scaling (how fast the state evolves), not to the relaxation at
# a given state: compare the fast-mode rate D0 of the four experiments at the
# same rescaled time t~.  Only groups with f0 >= 0.25, where the fast decay fixes
# a rate (as in Figure 2c); D0 interpolated in log-log between bracketing groups.
print('\nD0 (1e7 A^2/s) against t~ = t_w exp[(T - T0)/T_s], groups with f0 >= 0.25:')
X_D0 = {}
for run, (T, t, F, E) in series.items():
    X = t * np.exp((T - T_REF) / TS)
    keep = F[:, Q0] >= 0.25
    X_D0[run] = (T, X[keep], D0S[run][keep])
    cells = []
    for k in np.nonzero(keep)[0]:
        cells.append(f't~ {X[k]:.0f} s (f0 {F[k, Q0]:.2f}) {D0S[run][k] / 1e7:.2f}')
    print(f'   {T:.2f} C: ' + '; '.join(cells))
print('   at the same t~: D0, the fast relaxation time 1/(D0 Q^2) at the lowest Q, and the waiting')
print('   time t_w = t~ exp[-(T - T0)/T_s] each temperature needs to reach that stage')
for x_common in (3000.0, 6600.0):
    cells = []
    temps = []
    values = []
    waits = []
    for run, (T, Xk, Dk) in X_D0.items():
        if len(Xk) < 2 or x_common < Xk.min() or x_common > Xk.max():
            continue
        d = np.exp(np.interp(np.log(x_common), np.log(Xk), np.log(Dk)))
        tau = 1.0 / (d * QVALS[Q0]**2)            # s, the 1/e time of the fast decay
        t_wait = x_common * np.exp(-(T - T_REF) / TS)
        cells.append(f'{T:.2f} C: D0 {d / 1e7:.2f}, 1/(D0 Q^2) {tau * 1e3:.2f} ms, t_w {t_wait:.0f} s')
        temps.append(T)
        values.append(d)
        waits.append(t_wait)
    spread = max(values) / min(values)
    wait_ratio = max(waits) / min(waits)
    print(f'   t~ = {x_common:.0f} s: ' + '; '.join(cells))
    print(f'      relaxation time spread {spread:.1f}x, waiting time {wait_ratio:.1f}x over the same temperatures')

# The transition enthalpy of one (VPAVG)30 chain, bounded by published calorimetry,
# and the bond number N = dH / (transition enthalpy of one (VPAVG) pentapeptide).
M_REPEAT = 99.131 + 97.115 + 71.078 + 99.131 + 57.051   # g/mol, one (VPAVG) pentapeptide
CAL = 4.184                                            # J per cal
N_REP = 30                                             # (VPAVG) pentapeptides in one (VPAVG)30 chain
# Transition enthalpy of poly(VPAVG) in water, on heating: J/g, and the
# number of (VPAVG) pentapeptides per poly(VPAVG) chain.
DH_LUAN = 6.52 * CAL        # J/g, Luan 1991: synthetic, above 50 kDa, 10 mg/mL
DH_REGUERA = 34.0           # J/g, Reguera 2003: synthetic, M_n = 74.8 kDa, 125 mg/mL
DH_RIBEIRO = 34.0           # J/g, Ribeiro 2009: recombinant (VPAVG)62, 50 mg/mL
DH_LONG = [('Luan 1991, synthetic, >50 kDa', DH_LUAN, 118),
           ('Reguera 2003, synthetic, 74.8 kDa', DH_REGUERA, 177),
           ('Ribeiro 2009, recombinant (VPAVG)62', DH_RIBEIRO, 62)]
# Salt raises the transition enthalpy of poly(VPAVG): 6.52, 7.10, 8.32 and
# 9.02 cal/g in 0, 0.5, 1.0 and 1.5 M NaCl, a slope of 1.80 cal/g per mol/L
# (Luan 1991, Table I).  The buffer used here holds 0.25 M NaCl.
LUAN_NACL = [0.0, 0.5, 1.0, 1.5]                       # mol/L
LUAN_DH_CAL = [6.52, 7.10, 8.32, 9.02]                 # cal/g
NACL = 0.25                                            # mol/L
SALT_FACTOR = 1 + (1.80 / 6.52) * NACL
# A shorter chain lowers the transition enthalpy.  Transition enthalpy of a
# related ELP, [(VPGVG)2 VPGEG (VPGVG)2]n at pH 2.5, against chain length
# (Girotti 2004, Fig. 4, read off the plot): pentapeptides per chain, and J/g.
# One pentapeptide of this ELP has the mean mass of four (VPGVG) and one (VPGEG).
GIROTTI_N = np.array([25, 45, 75, 150, 225])
GIROTTI_DH = np.array([4.49, 7.82, 8.24, 8.87, 9.03])
LENGTH_FACTOR = GIROTTI_DH / GIROTTI_DH[-1]            # heat per gram relative to the longest chain
M_VPGVG = 99.131 + 97.115 + 57.051 + 99.131 + 57.051    # g/mol
M_VPGEG = 99.131 + 97.115 + 57.051 + 129.114 + 57.051   # g/mol
M_REPEAT_GIROTTI = (4 * M_VPGVG + M_VPGEG) / 5          # g/mol
# The range of transition enthalpy drawn in Figure 5.  Smallest: the smallest
# value in water with the reduction found for the chain of 25 pentapeptides.
# Largest: the largest value in water (Reguera 2003 and Ribeiro 2009 agree) with
# the rise from 0.25 M NaCl and no reduction for chain length.
DH_G_LO = DH_LUAN * LENGTH_FACTOR[0]                   # J/g
DH_G_HI = DH_RIBEIRO * SALT_FACTOR                     # J/g
DH_CHAIN_LO = DH_G_LO * M_REPEAT * N_REP               # J/mol of (VPAVG)30 chains
DH_CHAIN_HI = DH_G_HI * M_REPEAT * N_REP               # J/mol of (VPAVG)30 chains
# Heat of desolvation alone over the transition enthalpy, from temperature-
# modulated calorimetry of (GVGVP)251 (Reguera 2007).  It is not assumed for
# poly(VPAVG); it is printed beside the ratio that one chain would need.
DESOLVATION = 4.8 / 3.7
print('\nSupplementary Table 1: published transition enthalpies, per gram and per pentapeptide')
for nacl, dh_cal in zip(LUAN_NACL, LUAN_DH_CAL):
    print(f'   Luan 1991, poly(VPAVG), {nacl:.1f} M NaCl: {dh_cal:.2f} cal/g = {dh_cal * CAL:.1f} J/g = '
          f'{dh_cal * CAL * M_REPEAT / 1e3:.1f} kJ/mol per (VPAVG) pentapeptide')
for source, dh_g in (('Reguera 2003, poly(VPAVG), 74.8 kDa', DH_REGUERA), ('Ribeiro 2009, (VPAVG)62', DH_RIBEIRO)):
    print(f'   {source}, water: {dh_g:.0f} J/g = {dh_g * M_REPEAT / 1e3:.1f} kJ/mol per (VPAVG) pentapeptide')
print(f'   Reguera 2003: 74777 g/mol / {M_REPEAT:.2f} g/mol = {74777 / M_REPEAT:.0f} (VPAVG) pentapeptides; '
      f'Luan 1991: 50000 g/mol / {M_REPEAT:.2f} g/mol = {50000 / M_REPEAT:.0f}')
for n, dh_g in zip(GIROTTI_N, GIROTTI_DH):
    print(f'   Girotti 2004, {n} pentapeptides ({M_REPEAT_GIROTTI:.1f} g/mol each): {dh_g:.1f} J/g = '
          f'{dh_g * M_REPEAT_GIROTTI / 1e3:.1f} kJ/mol per pentapeptide')
print(f'   longest chain of Girotti 2004 over poly(VPAVG) in water: '
      f'{GIROTTI_DH[-1] * M_REPEAT_GIROTTI / (DH_RIBEIRO * M_REPEAT):.2f} to '
      f'{GIROTTI_DH[-1] * M_REPEAT_GIROTTI / (DH_LUAN * M_REPEAT):.2f}')
print(f'\ntransition enthalpy of one (VPAVG)30 chain ({M_REPEAT:.2f} g/mol per (VPAVG) pentapeptide, {N_REP} per chain):')
print(f'   salt: {NACL} M NaCl raises the transition enthalpy {SALT_FACTOR:.3f}-fold (Luan 1991)')
length_text = []
for n, factor in zip(GIROTTI_N, LENGTH_FACTOR):
    length_text.append(f'{n} pentapeptides {factor:.2f}')
print('   chain length (Girotti 2004), heat per gram relative to 225 pentapeptides: ' + ', '.join(length_text))
for label, dh_g in (('smallest', DH_G_LO), ('largest', DH_G_HI)):
    dh_repeat = dh_g * M_REPEAT            # J/mol per (VPAVG) pentapeptide
    dh_chain = dh_repeat * N_REP           # J/mol per (VPAVG)30 chain
    print(f'   {label}: {dh_g:.1f} J/g = {dh_repeat / 1e3:.2f} kJ/mol per (VPAVG) pentapeptide = '
          f'{dh_chain / 1e3:.0f} kJ/mol per (VPAVG)30 chain; the enthalpy barrier is {EA / dh_chain:.1f}x that transition enthalpy; '
          f'N = {EA / dh_repeat:.0f} (VPAVG) pentapeptides')
print(f'   for the desolvation of one chain to supply the barrier, the heat of desolvation would have to be '
      f'{EA / DH_CHAIN_HI:.1f}x the largest transition enthalpy of one chain; '
      f'in (GVGVP)251 it is {DESOLVATION:.2f}x the transition enthalpy')
print(f'\nbond number N = enthalpy barrier / transition enthalpy per (VPAVG) pentapeptide, (VPAVG)30 chains = N / {N_REP}; each value in water '
      f'also scaled to {N_REP} pentapeptides by linear interpolation of the chain-length data:')
for source, dh_g, n_chain in DH_LONG:
    scale = np.interp(N_REP, GIROTTI_N, GIROTTI_DH) / np.interp(n_chain, GIROTTI_N, GIROTTI_DH)
    dh_long = dh_g * M_REPEAT              # J/mol per (VPAVG) pentapeptide, long poly(VPAVG) chain
    dh_30 = dh_long * scale                # J/mol per (VPAVG) pentapeptide, scaled to a (VPAVG)30 chain
    print(f'   {source} ({n_chain:.0f} (VPAVG) pentapeptides): {dh_g:.1f} J/g = {dh_long / 1e3:.2f} kJ/mol '
          f'({dh_long / (R_GAS * T_MEAN):.2f} k_B T) -> N {EA / dh_long:.0f}, {EA / dh_long / N_REP:.1f} (VPAVG)30 chains; '
          f'scaled to {N_REP} (VPAVG) pentapeptides (x{scale:.3f}): {dh_g * scale:.1f} J/g = {dh_30 / 1e3:.2f} kJ/mol -> '
          f'N {EA / dh_30:.0f}, {EA / dh_30 / N_REP:.1f} (VPAVG)30 chains')
print(f'   Luan 1991: 0.5 M NaCl raises the enthalpy {3.01 / 2.76:.3f}-fold (2.76 -> 3.01 kcal/mol)')


# --- the time to half arrest against temperature (Figure 5) -------------------
# Three bands of slope through one common point, so that only slopes are compared:
# XPCS (the five Q bins), SAXS (the low-Q intensity) and the transition enthalpy
# of one chain, converted with T_s = R T^2 / dH (README).
HALF_T = np.array(sorted(HALF))                                  # C
HALF_TIME = np.array([HALF[T][0] for T in HALF_T])               # s
T_COMMON = float(np.mean(HALF_T))
TIME_COMMON = float(np.exp(np.mean(np.log(HALF_TIME))))
TS_THREE = -1.0 / np.polyfit(HALF_T, np.log(HALF_TIME), 1)[0]   # K, from the three times alone
TS_BAND_LO = float(np.min(TS_BIN - TS_BIN_ERR))
TS_BAND_HI = float(np.max(TS_BIN + TS_BIN_ERR))
TS_SAXS_LO = TS_SAXS - TS_SAXS_UNC
TS_SAXS_HI = TS_SAXS + TS_SAXS_UNC
TS_HEAT_LO = R_GAS * T_MEAN**2 / DH_CHAIN_HI
TS_HEAT_HI = R_GAS * T_MEAN**2 / DH_CHAIN_LO


def half_arrest_line(T_c, ts, time_common):
    """Time to half arrest at T_c (C) for a scaling temperature ts, on the line
    through the common point (T_COMMON, time_common)."""
    return time_common * np.exp(-(T_c - T_COMMON) / ts)


print(f'\nFigure 5: the three half-arrest times, all bands through ({T_COMMON:.2f} C, {TIME_COMMON:.0f} s)')
print(f'   XPCS, the five Q bins with their s.d.: T_s {TS_BAND_LO:.3f}-{TS_BAND_HI:.3f} K = enthalpy barrier '
      f'{R_GAS * T_MEAN**2 / TS_BAND_HI / 1e6:.2f}-{R_GAS * T_MEAN**2 / TS_BAND_LO / 1e6:.2f} MJ/mol')
EA_SAXS = R_GAS * T_MEAN**2 / TS_SAXS
print(f'   SAXS, the low-Q intensity on its own: T_s {TS_SAXS:.3f} +/- {TS_SAXS_UNC:.3f} K = enthalpy barrier '
      f'{EA_SAXS / 1e6:.2f} +/- {EA_SAXS * TS_SAXS_UNC / TS_SAXS / 1e6:.2f} MJ/mol '
      f'({EA_SAXS / DH_CHAIN_HI:.1f}x the largest transition enthalpy of one chain); '
      f'band T_s {TS_SAXS_LO:.3f}-{TS_SAXS_HI:.3f} K = '
      f'{R_GAS * T_MEAN**2 / TS_SAXS_HI / 1e6:.2f}-{R_GAS * T_MEAN**2 / TS_SAXS_LO / 1e6:.2f} MJ/mol')
for k in (0, len(HALF_T) - 1):
    lo = TIME_COMMON * np.exp(-(HALF_T[k] - T_COMMON) / TS_SAXS_LO)
    hi = TIME_COMMON * np.exp(-(HALF_T[k] - T_COMMON) / TS_SAXS_HI)
    print(f'   at {HALF_T[k]:.2f} C the SAXS band spans {min(lo, hi):.0f}-{max(lo, hi):.0f} s; '
          f'measured {HALF_TIME[k]:.0f} s')
print(f'   transition enthalpy of one chain {DH_CHAIN_LO / 1e3:.0f}-{DH_CHAIN_HI / 1e3:.0f} kJ/mol = '
      f'T_s {TS_HEAT_LO:.2f}-{TS_HEAT_HI:.2f} K; '
      f'over 0.5 K it would change the time {np.exp(0.5 / TS_HEAT_HI):.2f}-{np.exp(0.5 / TS_HEAT_LO):.2f}x, '
      f'against the measured {HALF_TIME[0] / HALF_TIME[-1]:.1f}x')
print(f'   the three times alone: T_s {TS_THREE:.3f} K = enthalpy barrier {R_GAS * T_MEAN**2 / TS_THREE / 1e6:.2f} MJ/mol; '
      f'the middle point lies {100 * (HALF_TIME[1] / np.sqrt(HALF_TIME[0] * HALF_TIME[2]) - 1):+.1f}% '
      f'off the line through the outer two')
T_AXIS = 273.15 + np.linspace(28.1, 28.9, 161)                  # K, the axis of Figure 5
ln_arrhenius = EA / (R_GAS * T_AXIS)                             # ln of a time that varies as exp(dH/RT), up to a constant
bend = ln_arrhenius - np.polyval(np.polyfit(T_AXIS, ln_arrhenius, 1), T_AXIS)
print(f'   on the linear T axis a time that varies as exp(dH/RT) with dH = {EA / 1e6:.2f} MJ/mol is straight to within '
      f'{100 * np.max(np.abs(bend)):.2f}% (largest departure of ln t from a fitted line)')

# --- the ramp before t_w = 0 (SI Fig. S10) ------------------------------------
# If the temperature scaling of Figure 3b also held on the 0.1 C/min ramp, the ramp
# adds ramp_time(T, T_s) to every waiting time.  T_s is refitted with that time
# included, and no parameter is added (README).
rng_ramp = np.random.default_rng(0)
params_ramp, CHI_RAMP, n_ramp = fit_bin(Q0, ramp=True)
TS_RAMP = params_ramp[3]
TS_RAMP_UNC = float(np.std(bootstrap_ts(Q0, rng_ramp, ramp=True), ddof=1))
TS_BIN_RAMP = []
TS_BIN_RAMP_ERR = []
for qi in range(len(QI)):
    TS_BIN_RAMP.append(fit_bin(qi, ramp=True)[0][3])
    if qi == Q0:
        TS_BIN_RAMP_ERR.append(TS_RAMP_UNC)
    else:
        TS_BIN_RAMP_ERR.append(np.std(bootstrap_ts(qi, rng_ramp, ramp=True), ddof=1))
TS_BIN_RAMP = np.array(TS_BIN_RAMP)
TS_BIN_RAMP_ERR = np.array(TS_BIN_RAMP_ERR)
EA_RAMP = R_GAS * T_MEAN**2 / TS_RAMP
EA_RAMP_UNC = EA_RAMP * TS_RAMP_UNC / TS_RAMP

print('\nthe ramp before t_w = 0, if the temperature scaling of Figure 3b held on it too:')
for T in sorted(RAMP):
    t_ramp, below = RAMP[T]
    last_kelvin = below >= -1.0
    heating_rate = np.polyfit(t_ramp[last_kelvin], below[last_kelvin], 1)[0] * 60
    rate = np.exp(below / TS_RAMP)
    parts = []
    for span in (0.25, 0.5, 1.0):
        near = below >= -span
        parts.append(f'{trapezoid(rate[near], t_ramp[near]):.0f} s from the last {span} K')
    print(f'   {T:.2f} C: recorded from {-t_ramp[0] / 60:.1f} min before t_w = 0 at {T + below[0]:.2f} C, '
          f'{heating_rate:.3f} C/min over the last 1 K; adds {ramp_time(T, TS):.0f} s at T_s = {TS:.3f} K and '
          f'{ramp_time(T, TS_RAMP):.0f} s at {TS_RAMP:.3f} K ({", ".join(parts)}); T_s/rate = '
          f'{TS_RAMP / heating_rate * 60:.0f} s')
print(f'   lowest Q with the ramp included: T_s = {TS_RAMP:.3f} +/- {TS_RAMP_UNC:.3f} K (without: {TS:.3f} +/- '
      f'{TS_UNC:.3f} K), t~_c = {np.exp(params_ramp[1]):.0f} s, n = {params_ramp[2]:.2f}, A = {params_ramp[0]:.3f}; '
      f'residual {np.sqrt(CHI_RAMP / (n_ramp - 4)):.1f} fit uncertainties (without: {residual_scaled:.1f})')
print(f'   enthalpy barrier = {EA_RAMP / 1e6:.2f} +/- {EA_RAMP_UNC / 1e6:.2f} MJ/mol = {EA_RAMP / (R_GAS * T_MEAN):.0f} k_B T '
      f'(without: {EA / 1e6:.2f}), {EA_RAMP / DH_CHAIN_HI:.1f}-{EA_RAMP / DH_CHAIN_LO:.1f}x the transition enthalpy of '
      f'one chain, '
      f'{DH_CHAIN_LO / 1e3:.0f}-{DH_CHAIN_HI / 1e3:.0f} kJ/mol (without: {EA / DH_CHAIN_HI:.1f}-{EA / DH_CHAIN_LO:.1f}x)')
for k in range(len(QI)):
    print(f'   Q = {QVALS[k]:.5f} A^-1: T_s = {TS_BIN_RAMP[k]:.3f} +/- {TS_BIN_RAMP_ERR[k]:.3f} K '
          f'(without: {TS_BIN[k]:.3f} +/- {TS_BIN_ERR[k]:.3f})')

par_saxs_ramp, rss_saxs_ramp = fit_saxs(saxs, ramp=True)
rss_saxs_ramp_f = fit_saxs(saxs, ts_fixed=TS_RAMP, ramp=True)[1]
TS_SAXS_RAMP = float(par_saxs_ramp[3])
TS_SAXS_RAMP_UNC = float(np.std(bootstrap_ts_saxs(np.random.default_rng(0), ramp=True), ddof=1))
EA_SAXS_RAMP = R_GAS * T_MEAN**2 / TS_SAXS_RAMP
print(f'   SAXS band intensity with the ramp included: superposes on its own at {TS_SAXS_RAMP:.3f} +/- '
      f'{TS_SAXS_RAMP_UNC:.3f} K (without: {TS_SAXS:.3f} +/- {TS_SAXS_UNC:.3f} K) = enthalpy barrier '
      f'{EA_SAXS_RAMP / 1e6:.2f} +/- {EA_SAXS_RAMP * TS_SAXS_RAMP_UNC / TS_SAXS_RAMP / 1e6:.2f} MJ/mol '
      f'({EA_SAXS_RAMP / DH_CHAIN_HI:.1f}x the largest transition enthalpy of one chain); scatter at the f value {TS_RAMP:.3f} K is '
      f'{rss_saxs_ramp_f / rss_saxs_ramp:.2f}x the minimum, and the minimum is '
      f'{rss_saxs_ramp / SAXS_RSS:.2f}x that without the ramp')

# The half-arrest times with the ramp included, and for each technique one band
# of slopes that holds both readings, with and without the ramp.
HALF_ADDED = np.array([ramp_time(T, TS_RAMP) for T in HALF_T])
HALF_TIME_RAMP = HALF_TIME + HALF_ADDED
TS_THREE_RAMP = -1.0 / np.polyfit(HALF_T, np.log(HALF_TIME_RAMP), 1)[0]
TS_BOTH_LO = float(min(TS_BAND_LO, np.min(TS_BIN_RAMP - TS_BIN_RAMP_ERR)))
TS_BOTH_HI = float(max(TS_BAND_HI, np.max(TS_BIN_RAMP + TS_BIN_RAMP_ERR)))
EA_BOTH_LO = R_GAS * T_MEAN**2 / TS_BOTH_HI
EA_BOTH_HI = R_GAS * T_MEAN**2 / TS_BOTH_LO
TS_SAXS_BOTH_LO = float(min(TS_SAXS_LO, TS_SAXS_RAMP - TS_SAXS_RAMP_UNC))
TS_SAXS_BOTH_HI = float(max(TS_SAXS_HI, TS_SAXS_RAMP + TS_SAXS_RAMP_UNC))
TIME_COMMON_BOTH = float(np.exp(np.mean(np.log(np.concatenate([HALF_TIME, HALF_TIME_RAMP])))))
cells = []
for k in range(len(HALF_T)):
    cells.append(f'{HALF_T[k]:.2f} C {HALF_TIME[k]:.0f} -> {HALF_TIME_RAMP[k]:.0f} s '
                 f'(+{100 * HALF_ADDED[k] / HALF_TIME[k]:.1f}%)')
print('   half-arrest times with the ramp included: ' + '; '.join(cells))
print(f'   {HALF_TIME_RAMP[0] / HALF_TIME_RAMP[-1]:.1f}-fold over 0.5 K (without: {HALF_TIME[0] / HALF_TIME[-1]:.1f}); '
      f'the three alone: T_s {TS_THREE_RAMP:.3f} K = enthalpy barrier {R_GAS * T_MEAN**2 / TS_THREE_RAMP / 1e6:.2f} MJ/mol, '
      f'the middle point {100 * (HALF_TIME_RAMP[1] / np.sqrt(HALF_TIME_RAMP[0] * HALF_TIME_RAMP[2]) - 1):+.1f}% '
      f'off the line through the outer two')
print(f'   the five Q bins with the ramp included: T_s {np.min(TS_BIN_RAMP - TS_BIN_RAMP_ERR):.3f}-'
      f'{np.max(TS_BIN_RAMP + TS_BIN_RAMP_ERR):.3f} K')
print(f'   SI Fig. S10: XPCS band for both readings, T_s {TS_BOTH_LO:.3f}-{TS_BOTH_HI:.3f} K = enthalpy barrier '
      f'{EA_BOTH_LO / 1e6:.2f}-{EA_BOTH_HI / 1e6:.2f} MJ/mol; SAXS band for both readings, T_s '
      f'{TS_SAXS_BOTH_LO:.3f}-{TS_SAXS_BOTH_HI:.3f} K = '
      f'{R_GAS * T_MEAN**2 / TS_SAXS_BOTH_HI / 1e6:.2f}-{R_GAS * T_MEAN**2 / TS_SAXS_BOTH_LO / 1e6:.2f} MJ/mol; '
      f'all bands through ({T_COMMON:.2f} C, {TIME_COMMON_BOTH:.0f} s)')

# --- the low-Q intensity of each fitted group (Figure 4b) ---------------------
# f and the intensity of a group are paired by the group midpoint.  No rescaling
# enters: if f = F(t~) and I = G(t~) with one t~, then f against I is one curve at
# every temperature, and the curves would fan out by temperature otherwise.
I_OF_FIT = {}
for run, (T, t_fit, F, E) in series.items():
    T_s, t_all, I_all = saxs[run]
    matched = []
    for tw in t_fit:
        hits = np.nonzero(t_all == tw)[0]
        if len(hits) != 1:
            raise ValueError(f'{run}: the fitted group at t_w {tw:.0f} s matches {len(hits)} SAXS groups')
        matched.append(I_all[hits[0]])
    I_OF_FIT[run] = np.array(matched)
print('\nFigure 4b: f at the lowest Q against the low-Q intensity of the same group')
for run, (T, t, F, E) in series.items():
    print(f'   {T:.2f} C: first group f {F[0, Q0]:.2f} at {I_OF_FIT[run][0]:.1f} mm^-1, '
          f'last f {F[-1, Q0]:.2f} at {I_OF_FIT[run][-1]:.1f} mm^-1')
I_START = saxs['H0402_D8_280C10p'][2][0]
I_HALF_ALL = [HALF[T][1] for T in HALF_T]
print(f'   the first group at 28.00 C has {I_START:.2f} mm^-1; half arrest comes at {min(I_HALF_ALL):.1f}-'
      f'{max(I_HALF_ALL):.1f} mm^-1, {min(I_HALF_ALL) / I_START:.0f}-{max(I_HALF_ALL) / I_START:.0f}x that')


# --- figures ------------------------------------------------------------------
apply_style()
COLORS = {}
MARK = {}
colors = hsv_colors(T_HUES)
run_names = list(RUNS)
for k in range(len(run_names)):
    COLORS[run_names[k]] = colors[k]
    MARK[run_names[k]] = T_MARKERS[k]
YLIM_F = (-0.08, 1.15)
T_TITLE = r'$T$ (°C)'
STAR_MS = MS_SPARSE + 3.5
STAR_MEW = 0.8                         # pt, heavier than other marker edges, so a hollow star reads


def master(xs, A, lxc, n):
    return A / (1.0 + (xs / np.exp(lxc)) ** n)


def raw_panel(ax, qi, marker=None, ms=MS):
    """f against t_w in bin qi, one line per temperature: circles, or the shape
    marker[run] gives each run."""
    for run, (T, t, F, E) in series.items():
        if marker is None:
            fmt = 'o'
        else:
            fmt = marker[run]
        ax.errorbar(t, F[:, qi], yerr=E[:, qi], fmt=fmt, color=COLORS[run], ms=ms,
                    mfc='none', mew=MEW, lw=LW_THIN, ls='-', elinewidth=LW_THIN,
                    capsize=1.0, capthick=LW_THIN, zorder=3)
    ax.set_ylim(YLIM_F)
    ax.set_xlim(-400, 8900)
    ax.set_xticks([0, 2000, 4000, 6000, 8000])
    ax.set_xlabel(r'$t_w$ (s)')
    ax.set_ylabel(r'Fast Fraction, $f$')
    add_minor_grid(ax)


def temperature_handles(marker=None, ms=MS):
    handles = []
    for run, T in RUNS.items():
        if marker is None:
            mk = 'o'
        else:
            mk = marker[run]
        handles.append(Line2D([], [], color=COLORS[run], marker=mk, ls='none', ms=ms,
                              mfc='none', mew=MEW, label=f'{T:.2f}'))
    return handles


def run_of(T):
    """The isothermal experiment held at T (C)."""
    for run, T_run in RUNS.items():
        if T_run == T:
            return run
    raise ValueError(f'no isothermal experiment at {T} C')


def half_star(ax, x, y, run):
    """A hollow star in the colour of run at a half-arrest point.  Hollow, so
    that stars which overlap stay visible."""
    ax.plot(x, y, '*', color=COLORS[run], mfc='none', mew=STAR_MEW, ms=STAR_MS, zorder=5)


STAR_HANDLE = Line2D([], [], ls='none', marker='*', color='k', mfc='none', mew=STAR_MEW, ms=STAR_MS,
                     label='half arrested')


# ---- Figure 3 ------------------------------------------------------------------
# Drawn like Figure 4, at the narrow double-column width, so that both panels
# come out square.
fig = plt.figure(figsize=(DOUBLE_COL_NARROW, 3.0))
gs = GridSpec(1, 2, figure=fig, left=0.5 / DOUBLE_COL_NARROW, right=1 - 0.1 / DOUBLE_COL_NARROW,
              top=0.91, bottom=0.295, wspace=0.35)
ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])

# (a) the arrest as measured, with the half-arrest level and points
raw_panel(ax1, Q0, MARK, MS_SPARSE)
ax1.axhline(0.5, color='0.35', lw=LW_THIN, ls='--', zorder=1)
for T in HALF_T:
    half_star(ax1, HALF[T][0], 0.5, run_of(T))

# (b) the largest length scale of every isothermal experiment on one rescaled time axis
for run, (T, t, F, E) in series.items():
    ax2.errorbar(t * np.exp((T - T_REF) / TS), F[:, Q0], yerr=E[:, Q0], fmt=MARK[run],
                 color=COLORS[run], ms=MS_SPARSE, mfc='none', mew=MEW, ls='none',
                 elinewidth=LW_THIN, capsize=1.0, capthick=LW_THIN, zorder=3)
xx = np.logspace(3.0, np.log10(8e4), 300)
ax2.plot(xx, master(xx, AMP, LXC, NEXP), color='0.35', lw=LW_DATA, zorder=2)
ax2.set_xscale('log')
ax2.set_xlim(1e3, 8e4)
ax2.set_ylim(YLIM_F)
ax2.set_xlabel(r'$\tilde{t} = t_w\,\exp[(T-T_0)/T_s]$ (s)')
ax2.set_ylabel(r'Fast Fraction, $f$')
ax2.text(0.04, 0.05, f'$T_s$ = {TS:.2f} $\\pm$ {TS_UNC:.2f} K', transform=ax2.transAxes,
         ha='left', va='bottom')
add_minor_grid(ax2)

label_panels([ax1, ax2])
key_rows(fig, [(T_TITLE, temperature_handles(MARK, MS_SPARSE) + [STAR_HANDLE])], y=0.005)
save_fig(fig, os.path.join(HERE, 'Figure4_Arrest_vs_Temperature.pdf'))

# ---- Figure 4 ------------------------------------------------------------------
# Drawn at the narrow double-column width, so that both panels come out square:
# 0.5 in at the left, 0.65 in between and 0.1 in at the right leave axes of
# 1.87 by 1.85 in.
fig4 = plt.figure(figsize=(DOUBLE_COL_NARROW, 3.0))
gs4 = GridSpec(1, 2, figure=fig4, left=0.5 / DOUBLE_COL_NARROW, right=1 - 0.1 / DOUBLE_COL_NARROW,
               top=0.91, bottom=0.295, wspace=0.35)
bx1 = fig4.add_subplot(gs4[0, 0])
bx2 = fig4.add_subplot(gs4[0, 1])

# (a) the SAXS of every group at the target, on the rescaled time of Figure 3b
for run, (T, t, I) in saxs.items():
    bx1.plot(t * np.exp((T - T_REF) / TS), I, MARK[run], color=COLORS[run], ms=MS_SPARSE, mfc='none',
             mew=MEW, zorder=3)
    if T in HALF:
        t_half, I_half = HALF[T]
        half_star(bx1, t_half * np.exp((T - T_REF) / TS), I_half, run)
lx_curve = np.linspace(SAXS_LX.min(), SAXS_LX.max(), 300)      # the master curve, drawn only where there are data
bx1.plot(np.exp(lx_curve), np.exp(saxs_master(lx_curve, SAXS_PAR_F)), color='0.35', lw=LW_DATA, zorder=2)
bx1.set_xscale('log')
bx1.set_yscale('log')
bx1.set_xlabel(r'$\tilde{t} = t_w\,\exp[(T-T_0)/T_s]$ (s)')
bx1.set_ylabel(r'Low-$Q$ Intensity, $\bar{I}_{\mathrm{low}Q}$ (mm$^{-1}$)')
add_minor_grid(bx1)

# (b) f of each fitted group against the low-Q intensity of the same group: no rescaling.
# The gray line is not fitted to this panel: it pairs the master curve of f (Figure 3b)
# with the master curve of the SAXS (panel a) at the same t~, over the t~ of the fitted groups.
bx2.axhline(0.5, color='0.35', lw=LW_THIN, ls='--', zorder=1)
lx_fitted = []
for run, (T, t, F, E) in series.items():
    lx_fitted.append(np.log(t * np.exp((T - T_REF) / TS)))
lx_fitted = np.concatenate(lx_fitted)
lx_pair = np.linspace(lx_fitted.min(), lx_fitted.max(), 300)
bx2.plot(np.exp(saxs_master(lx_pair, SAXS_PAR_F)), master(np.exp(lx_pair), AMP, LXC, NEXP),
         color='0.35', lw=LW_DATA, zorder=2)
for run, (T, t, F, E) in series.items():
    bx2.errorbar(I_OF_FIT[run], F[:, Q0], yerr=E[:, Q0], fmt=MARK[run], color=COLORS[run],
                 ms=MS_SPARSE, mfc='none', mew=MEW, ls='none', elinewidth=LW_THIN,
                 capsize=1.0, capthick=LW_THIN, zorder=3)
    if T in HALF:
        half_star(bx2, HALF[T][1], 0.5, run)
bx2.set_xscale('log')
bx2.set_xlim(1.6, 14.0)
bx2.set_ylim(YLIM_F)
bx2.set_xlabel(r'Low-$Q$ Intensity, $\bar{I}_{\mathrm{low}Q}$ (mm$^{-1}$)')
bx2.set_ylabel(r'Fast Fraction, $f$')
add_minor_grid(bx2)
bx2.xaxis.set_major_locator(FixedLocator([2, 3, 5, 10]))
bx2.xaxis.set_major_formatter(FixedFormatter(['2', '3', '5', '10']))
bx2.xaxis.set_minor_locator(FixedLocator([4, 6, 7, 8, 9]))
bx2.xaxis.set_minor_formatter(NullFormatter())
label_panels([bx1, bx2])
key_rows(fig4, [(T_TITLE, temperature_handles(MARK, MS_SPARSE) + [STAR_HANDLE])], y=0.005)
save_fig(fig4, os.path.join(HERE, 'Figure5_Shared_Temperature_Scaling.pdf'))

# ---- Figure 5 ------------------------------------------------------------------
# XPCS band: gray fill, solid outline.  SAXS band: dashed outline.  Transition
# enthalpy of one chain: purple, a hue none of the four temperatures uses.
T_LINE = np.linspace(28.1, 28.9, 50)
HEAT_COLOR = hsv_colors([0.78])[0]
XPCS_FILL = (0.35, 0.35, 0.35, 0.4)
T_TIP_HEAT = 28.20


def slope_bands(ax, xpcs, saxs_band, time_common):
    """The three bands of slope through (T_COMMON, time_common): xpcs and
    saxs_band are (lowest T_s, highest T_s) of each technique."""
    ax.fill_between(T_LINE, half_arrest_line(T_LINE, TS_HEAT_LO, time_common),
                    half_arrest_line(T_LINE, TS_HEAT_HI, time_common),
                    color=HEAT_COLOR, alpha=0.3, lw=0, zorder=1)
    for ts in (TS_HEAT_LO, TS_HEAT_HI):
        ax.plot(T_LINE, half_arrest_line(T_LINE, ts, time_common), color=HEAT_COLOR, lw=LW_THIN, zorder=1)
    ax.fill_between(T_LINE, half_arrest_line(T_LINE, xpcs[0], time_common),
                    half_arrest_line(T_LINE, xpcs[1], time_common),
                    color=XPCS_FILL, lw=0, zorder=2)
    for ts in xpcs:
        ax.plot(T_LINE, half_arrest_line(T_LINE, ts, time_common), color='0.2', lw=LW_THIN, zorder=3)
    for ts in saxs_band:
        ax.plot(T_LINE, half_arrest_line(T_LINE, ts, time_common), color='k', lw=LW_DATA, ls=(0, (3, 2)),
                zorder=3)


def half_arrest_axes(ax, ylim):
    """Axes of the time to half arrest against T."""
    ax.set_yscale('log')
    ax.set_xlim(28.1, 28.9)
    ax.set_ylim(ylim)
    ax.set_xlabel(r'$T$ (°C)')
    ax.set_ylabel(r'Time to Half Arrest (s)')
    add_minor_grid(ax)
    ax.xaxis.set_major_locator(FixedLocator([28.25, 28.5, 28.75]))
    ax.xaxis.set_major_formatter(FixedFormatter(['28.25', '28.50', '28.75']))
    ax.xaxis.set_minor_locator(FixedLocator([28.125, 28.375, 28.625, 28.875]))
    ax.xaxis.set_minor_formatter(NullFormatter())


def barrier_key(ax, xpcs, saxs_band):
    """Key to the two bands of the enthalpy barrier, with the range of each in MJ/mol."""
    # dH = R T^2 / T_s in MJ/mol; the largest T_s gives the smallest barrier
    xpcs_lo = R_GAS * T_MEAN**2 / xpcs[1] / 1e6
    xpcs_hi = R_GAS * T_MEAN**2 / xpcs[0] / 1e6
    saxs_lo = R_GAS * T_MEAN**2 / saxs_band[1] / 1e6
    saxs_hi = R_GAS * T_MEAN**2 / saxs_band[0] / 1e6
    handles = [Patch(facecolor=XPCS_FILL, edgecolor='0.2', lw=LW_THIN,
                     label=f'XPCS, {xpcs_lo:.1f}–{xpcs_hi:.1f} MJ/mol'),
               Patch(facecolor='none', edgecolor='k', lw=LW_DATA, ls=(0, (3, 2)),
                     label=f'SAXS, {saxs_lo:.1f}–{saxs_hi:.1f} MJ/mol')]
    key = ax.legend(handles=handles, title='Enthalpy barrier', loc='upper right', frameon=False,
                    handlelength=1.8, handleheight=0.9, borderaxespad=0.4, labelspacing=0.35)
    key._legend_box.align = 'left'


def heat_label(ax, time_common, xytext):
    """Label of the band for the transition enthalpy of one chain, pointing at its middle."""
    tip_heat = np.sqrt(half_arrest_line(T_TIP_HEAT, TS_HEAT_LO, time_common)
                       * half_arrest_line(T_TIP_HEAT, TS_HEAT_HI, time_common))
    ax.annotate(f'Transition enthalpy\nof one chain\n{DH_CHAIN_LO / 1e6:.2f}–{DH_CHAIN_HI / 1e6:.2f} MJ/mol',
                xy=(T_TIP_HEAT, tip_heat), xytext=xytext, ha='left', va='bottom', color=HEAT_COLOR,
                arrowprops=dict(arrowstyle='-|>', color=HEAT_COLOR, lw=LW_THIN, mutation_scale=6,
                                shrinkA=1, shrinkB=1, relpos=(0.15, 1.0)))


fig_b = plt.figure(figsize=(SINGLE_COL, 2.7))
ax3 = fig_b.add_axes([0.165, 0.155, 0.805, 0.82])
slope_bands(ax3, (TS_BAND_LO, TS_BAND_HI), (TS_SAXS_LO, TS_SAXS_HI), TIME_COMMON)
for T in HALF_T:
    half_star(ax3, T, HALF[T][0], run_of(T))
half_arrest_axes(ax3, (3e2, 3e4))
barrier_key(ax3, (TS_BAND_LO, TS_BAND_HI), (TS_SAXS_LO, TS_SAXS_HI))
heat_label(ax3, TIME_COMMON, (28.13, 4.2e2))
save_fig(fig_b, os.path.join(HERE, 'Figure6_Enthalpy_Barrier.pdf'))

# ---- SI Fig. S9 ----------------------------------------------------------------
fig2 = plt.figure(figsize=(DOUBLE_COL, 6.9))
gs2 = GridSpec(3, 4, figure=fig2, left=0.072, right=0.988, top=0.965, bottom=0.115,
               wspace=0.42, hspace=0.45, height_ratios=[1.0, 1.0, 0.85])
raw_axes = []
collapsed_axes = []
for k in range(4):
    qi = k + 1                        # the four higher Q bins
    a_raw = fig2.add_subplot(gs2[0, k])
    a_col = fig2.add_subplot(gs2[1, k])
    raw_panel(a_raw, qi)
    a_raw.set_xticks([0, 4000, 8000])  # five labels crowd these narrow panels
    a_raw.set_title(f'$Q$ = {QVALS[qi]:.5f} ' + r'$\AA^{-1}$', fontsize=plt.rcParams['font.size'])
    for run, (T, t, F, E) in series.items():
        a_col.errorbar(t * np.exp((T - T_REF) / TS), F[:, qi], yerr=E[:, qi], fmt='o',
                       color=COLORS[run], ms=MS, mfc='none', mew=MEW, ls='none',
                       elinewidth=LW_THIN, capsize=1.0, capthick=LW_THIN, zorder=3)
    xb = fit_bin(qi, ts_fixed=TS)[0]
    xt = np.logspace(2.7, 5.0, 300)
    a_col.plot(xt, master(xt, xb[0], xb[1], xb[2]), color='0.35', lw=LW_DATA, zorder=2)
    a_col.set_xscale('log')
    a_col.set_xlim(5e2, 1e5)
    a_col.set_ylim(YLIM_F)
    a_col.set_xlabel(r'$\tilde{t} = t_w\,\exp[(T-T_0)/T_s]$ (s)')
    a_col.set_ylabel(r'Fast Fraction, $f$')
    add_minor_grid(a_col)
    raw_axes.append(a_raw)
    collapsed_axes.append(a_col)

# (i) T_s collapsing each bin on its own, against Q; the line and band are Figure 3b
axts = fig2.add_subplot(gs2[2, 0:2])
axts.fill_between([3.2, 8.0], TS - TS_UNC, TS + TS_UNC, color='crimson', alpha=0.15, lw=0, zorder=0)
axts.axhline(TS, color='crimson', lw=LW_DATA, zorder=1)
for k in range(len(QI)):
    axts.errorbar(QVALS[k] * 1e3, TS_BIN[k], yerr=TS_BIN_ERR[k], fmt='o', color='0.15', ms=MS,
                  mfc='none', mew=MEW, elinewidth=LW_THIN, capsize=1.5, capthick=LW_THIN,
                  ls='none', zorder=3)
axts.set_xlim(3.2, 8.0)
axts.set_ylim(0.0, 0.40)
axts.set_xlabel(r'$Q$ ($10^{-3}$ $\AA^{-1}$)')
axts.set_ylabel(r'$T_s$ (K)')
add_minor_grid(axts)

# (j) each bin's time scale at the T_s of Figure 3b, against Q
axxc = fig2.add_subplot(gs2[2, 2:4])
for k in range(len(QI)):
    axxc.errorbar(QVALS[k] * 1e3, XC_BIN[k] / 1e4, yerr=XC_BIN_ERR[k] / 1e4, fmt='o', color='0.15',
                  ms=MS, mfc='none', mew=MEW, elinewidth=LW_THIN, capsize=1.5, capthick=LW_THIN,
                  ls='none', zorder=3)
axxc.set_xlim(3.2, 8.0)
axxc.set_ylim(0, 3.2)
axxc.set_xlabel(r'$Q$ ($10^{-3}$ $\AA^{-1}$)')
axxc.set_ylabel(r'$\tilde{t}_c$ ($10^{4}$ s)')
add_minor_grid(axxc)
label_panels(raw_axes + collapsed_axes + [axts, axxc])
key_rows(fig2, [(T_TITLE, temperature_handles())], y=0.005)
save_fig(fig2, os.path.join(HERE, 'FigureS11_Collapse_AllQ.pdf'))

# ---- SI Fig. S10 ---------------------------------------------------------------
# Figure 5 again: stars are the times counted from arrival at the target, dots
# the same times with the ramp included.
fig5 = plt.figure(figsize=(SINGLE_COL, 3.1))
cx = fig5.add_axes([0.165, 0.27, 0.805, 0.705])
slope_bands(cx, (TS_BOTH_LO, TS_BOTH_HI), (TS_SAXS_BOTH_LO, TS_SAXS_BOTH_HI), TIME_COMMON_BOTH)
DOT_MS = 2.5
for k in range(len(HALF_T)):
    run = run_of(HALF_T[k])
    cx.plot([HALF_T[k], HALF_T[k]], [HALF_TIME[k], HALF_TIME_RAMP[k]], color=COLORS[run], lw=LW_DATA, zorder=4)
    cx.plot(HALF_T[k], HALF_TIME_RAMP[k], 'o', color=COLORS[run], ms=DOT_MS, zorder=6)
    half_star(cx, HALF_T[k], HALF_TIME[k], run)
half_arrest_axes(cx, (5e2, 1.2e4))
barrier_key(cx, (TS_BOTH_LO, TS_BOTH_HI), (TS_SAXS_BOTH_LO, TS_SAXS_BOTH_HI))
heat_label(cx, TIME_COMMON_BOTH, (28.13, 6.2e2))
star_from_arrival = Line2D([], [], ls='none', marker='*', color='k', mfc='none', mew=STAR_MEW, ms=STAR_MS,
                           label='from arrival at the target')
dot_with_ramp = Line2D([], [], ls='none', marker='o', color='k', ms=DOT_MS, label='with the ramp included')
key_rows(fig5, [('Half arrest, counted', [star_from_arrival]), ('', [dot_with_ramp])], y=0.005)
save_fig(fig5, os.path.join(HERE, 'FigureS13_Half_Arrest_Ramp.pdf'))
