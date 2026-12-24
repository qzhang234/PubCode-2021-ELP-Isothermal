# analysis

Data reduction and figure generation for the paper. The repository-root
`README.md` is the map: which script makes which figure, what each one reads
and writes, the order to run them, and the analysis in brief.

This file holds the detail behind that outline: the reason for each analysis
choice, and how the committed data were produced from the raw frames. The
Methods of the paper state the choices; the numbers quoted here are ones the
scripts print. Paths are relative to the repository
root unless a folder is named.

- **`common/`** -- `figure_style.py`, the figure style every plotting script
  imports; `utils.py`, the first outlier cut and the group average used by the
  beamline-side reduction.
- **`SAXPCS_8id/`** -- the 2021-3 temperature series: the committed reduced
  data (`data_2021-3/`), the figure scripts and the modules they share, and the
  beamline-side scripts that produced the data, including the averaging module
  `average_ranges.py` called by `reduce_babnigg202110.py`.
- **`Rad_Dam_Check/`** -- the flux-dependence control, Supplementary Fig. 3; see its
  README.
- **`environment.yml`** -- the conda environment of every figure and number
  script (`make env` from the repository root). matplotlib is pinned to 3.9.4
  so the layout of the figures does not move between releases.

The figures follow the house style set in `common/figure_style.py`: single-column
figures exactly 3.33 in wide and double-column exactly 7.0 in, 8 pt Arial for
every character, nothing thinner than 0.5 pt, and fonts embedded as TrueType.
`save_fig()` writes at the exact figure size, so the manuscript embeds each
figure unscaled and 8 pt drawn is 8 pt printed.

## Analysis choices

**Fits** (`xpcs_fit.py`). Every fit in the repository is a least-squares fit
with `scipy.optimize.curve_fit` and `absolute_sigma=False`: a quoted
uncertainty is one standard deviation from the covariance matrix, multiplied by
the reduced chi^2 of the fit. Straight lines with equal weights and no quoted
uncertainty go through `fit_line()`: the PIN-diode calibration, the Q exponent of the low-Q
excess of the earlier 6 °C measurement of loading D8, and the check that an
Arrhenius time is straight on the temperature axis of Fig. 5. The slope of the
flux control (`Rad_Dam_Check/`) is fitted through the origin the same way. On
the calibration, the slope from
`curve_fit` agrees with the closed-form least-squares slope to better than
1 part in 10^8.

**The waiting-time origin** (`series_2021_3.py`). t_w = 0 is the first
acquisition whose stage-RTD reading, as recorded in `trace_2021-3.csv`, has
reached its target; the reduction applies the same rule to the raw readings.
Acquisitions follow one another every 6 s, each at a fresh sample position, and
are averaged in groups of 100, with one group boundary placed at t_w = 0;
`series_2021_3.py` stops if no group starts there. A group is placed at the
midpoint of the acquisitions it averages. Placing it at its first acquisition
instead would put the first group at about 6 s rather than about 300 s, more
than a decade early on the logarithmic axes of Figs. 3 and 4, and would bias T_s low. Groups
that start before t_w = 0 belong to the ramp and are not fitted.

**Absolute intensity** (`abs_xsec.py`; Supplementary Note 3.2). I_abs(Q) = N_frames /
(t_exp F T L dOmega) x I(Q), following Sheyfer et al., Phys. Rev. Lett. 125,
125504 (2020), Eq. S1, with I(Q) in photons per pixel per frame, t_exp = 2 s,
L = 2 mm and dOmega = (76 um / 7.8 m)^2. Each averaged file carries the mean
upstream and downstream ion-chamber readings of its acquisitions, so every
curve is scaled by its own flux F and transmission T. F follows from the
upstream chamber through a PIN-diode calibration, a straight line fitted to
the eight points of the attenuation series; T is the ratio of the two chambers divided by the
transmission of the air path between them, 0.8680 +/- 0.0009. The calibration
was recorded in a separate beamtime on the same ion chambers; its eight points
are constants of `abs_xsec.py` and are drawn in Supplementary Fig. 5. Lengths are in
millimetres, so every absolute axis is in mm^-1, ten times smaller than the
cm^-1 the literature more often quotes.

**Background subtraction** (`series_2021_3.py`, `temperature_series_2021-3.py`;
Supplementary Note 3.2). The empty cell E0411 is subtracted on the absolute scale with
the coefficient `BG_COEF` = 0.80, which accounts for the difference between
the empty cell and a cell loaded with buffer. No buffer was
measured in this beamtime, so the subtraction removes the scattering of the
cell but not that of the solvent. I(Q) is drawn from the lowest fitted Q bin outward; below it
the points sit on the edge of the beamstop shadow. Loading D8 was measured at
6 °C before and after its isothermal experiment, and the earlier measurement
(H0402, the first of the beamtime) shows excess scattering at low Q, so D8's
reference is the later one, H0403. The excess of the earlier measurement over
the later one falls as Q^-2.7 over 0.0036-0.008 A^-1;
`temperature_series_2021-3.py` prints the exponent.

**Speckle contrast** (`xpcs_fit.measure_beta()`, `contrast_2021-3.py`; Supplementary
Note 2.3, Supplementary Fig. 4). beta is a property of the beam and the detector, so it is
measured once and held fixed in every fit. The correlation function of a
static sample is flat at 1 + beta. On the static standard B0005, the glassy-carbon
coupon NIST SRM 3600 (Allen et al., J. Appl. Cryst. 50, 462-474, 2017;
used here only as a static scatterer), a constant is fitted to g2 in every Q bin (`flat_level`, delays below
2 s), and a constant fitted to the values of the nine bins between 0.0085 and
0.0165 A^-1 gives beta = 0.1413 +/- 0.0004 (`fit_constant`); both steps use
`curve_fit` with `absolute_sigma=False`. Supplementary Fig. 4a shows g2 of the
standard at 0.0125 A^-1 with its constant, and Supplementary Fig. 4b the nine values with theirs. The nine values scatter by more than
their own uncertainties (reduced chi^2 71), so the scaling by the reduced
chi^2 sets the uncertainty of beta. A straight line through the nine values
changes by -1.0 +/- 1.1% across the band: beta does not fall with Q there,
whereas a finite longitudinal coherence length would lower it more and more
with Q. The five fitted bins read lower, 0.1226-0.1390: the standard is
scratched, and its static parasitic scattering depresses the apparent contrast
most at low Q. The band stops before two bins at 0.0175-0.0185 A^-1 that read
low and are not flat in delay, and before the bin of a stuck pixel at
0.0214 A^-1. One value of beta serves every bin and every group and is held
fixed in every g2 fit; its uncertainty, 0.3% of the value, is not carried into
the fits.

**The correlation-function fit** (`xpcs_fit.py`; Methods of the paper).
Equation 2 is fitted to the five lowest dynamic Q bins, 0.00359-0.00756 A^-1
(175-83 nm); above them the intensity has fallen by more than an order of
magnitude and g2 is dominated by counting noise. Within a group, f and
tau_slow are free in each bin, while D0, p_fast and p_slow are shared by the
five bins; groups are fitted independently. The fast time is tied to
tau_fast = 1/(D0 Q^2), a form imposed rather than fitted. At that delay the
fast term has fallen to 1/e of its amplitude whatever p_fast is, so D0 is the
rate of the fast decay and compares groups whose stretching differs (a mean
relaxation time would carry a further factor Gamma(1/p)/p, 1 at p = 1 but 120
at p = 0.2, set by the tail of the decay). The fit
minimises the error-weighted residuals with `scipy.optimize.curve_fit`, within
the bounds 0 <= f <= 1, 1 <= tau_slow <= 1e4 s, 0.2 <= p <= 3 and
1e2 <= D0 <= 1e10 A^2/s. Each point is weighted by the stored g2 uncertainty.
For one acquisition the correlator (boost_corr 0.1.7, recorded in each file)
gives the standard error of the pixel-wise g2 over the pixels of the Q bin;
`average_datasets` in `common/utils.py` combines the acquisitions of a group as
the uncertainty of their mean, sqrt(sum sigma_i^2)/N. Parameter uncertainties
are one standard deviation from the covariance matrix with
`absolute_sigma=False`, as in every fit of the repository: `curve_fit` takes the
pseudo-inverse of J^T J from a singular-value decomposition of the Jacobian J,
so a parameter that settles on a bound (f = 1 in some mobile groups) leaves the
others defined, and multiplies it by the reduced chi^2 of the fit (0.9-3.3).
tau_fast = 1/(D0 Q^2) carries the relative uncertainty of D0. With p_fast free the fit has local minima in which
the fast term imitates the slow one, so `fit_seeded()` first fits with p_fast
held at each of 0.20, 0.25, ..., 1.30, and then fits with p_fast free, starting
from the solution of the best of those. p_fast is free in
each group, because the fast relaxation broadens as a sample arrests
(Supplementary Fig. 10).

**Which groups are fitted, and what is drawn** (`temperature_series_2021-3.py`).
A group is fitted when the median g2 uncertainty at the lowest Q between 1e-4
and 1e-2 s is at most 0.016, a noise limit carried over from an earlier
analysis, and kept when its reduced chi^2 is below 10; 34 groups pass. Where f
at the lowest Q is below 0.25 the fit does not fix D0 (with p_fast held at 0.15
and at 0.25, on either side of its lower bound of 0.2, D0 differs four-fold or
more at nearly the same chi^2), so D0
and p_fast of those groups are not drawn and are left out of the quoted rate
ranges. Arrest
counts as under way once f at the lowest Q falls below 0.85. Panel a shows
the SAXS of every group at the target, 38 in all: circles where g2 was fitted,
triangles where it was too noisy to fit (the first three groups at 28.00 C and
the first at 28.25 C), with the 6 C reference and the ~20 C reference (the
earliest group of each run, its first 20 ramp acquisitions, the level the text
quotes ratios against). The colour scale spans every group at the target. When an isothermal experiment
has more than seven fitted groups, panels b and d-g show every second one
and panel c all of them; the key lists the groups drawn in panel b and the
triangles. The script prints the RTD range of each ~20 C reference
(20.0-20.2 C), when acquisitions start (79.5-87.0 min before t_w = 0, at
20.0 C), when the last one starts (2167-8478 s after t_w = 0, the length of
each isothermal experiment) and the number of groups at the target and fitted.

**The temperature collapse and the SAXS on the same rescaled time axis**
(`arrest_vs_temperature.py`; Methods of the paper). f at the lowest Q of all 34
groups is fitted with one master curve, f = f_0 / [1 + (t~/t~_c)^n] (f_0 is `A` in the script) with
t~ = t_w exp[(T - T0)/T_s], each point weighted by its fit uncertainty
(1/sigma_f^2, as in the g2 fits). This form is a generalized Lorentzian: a Lorentzian with a free
exponent n in place of 2 (Eq. 4 of the paper). T0 = 28.00 °C is an arbitrarily chosen reference temperature:
exp[(T - T0)/T_s] factorises, so T0 slides the curve along t~ and leaves T_s
unchanged. `fit_bin` fits with `scipy.optimize.curve_fit`, with t~_c fitted as
ln t~_c and no upper bound on n. The uncertainty of each of the four fitting parameters is one standard
deviation from the covariance matrix with `absolute_sigma=False`: the
covariance is multiplied by the reduced chi^2 (341 at the lowest Q), as in
every fit of the repository. The uncertainty of t~_c is
carried from that of ln t~_c as t~_c * s.d.(ln t~_c). Each higher Q bin is
collapsed on its own the same way; Supplementary Fig. 11 draws each one against
the t~ of its own T_s, with that T_s written in the panel. The low-Q
intensity, Ibar_lowQ in the paper, is the mean absolute I(Q) of each group over
0.004-0.008 A^-1, the length scales of the fitted bins, where I(Q) grows most;
every group at the target is used, fitted or not. The master curve of the
low-Q intensity is Ibar_lowQ = I_inf / [1 + (t_I/t~)^m] (Eq. 5 of the paper):
a generalized Lorentzian in 1/t~, i.e. the master curve of f with t~/t~_c
replaced by t_I/t~, so that it rises instead of falling, with plateau
I_inf, half-rise time t_I and steepness m. It is an empirical form with no
model behind it. `fit_saxs` fits it to log Ibar_lowQ of all four isothermal
experiments at once by unweighted least squares, with I_inf, t_I and m free.
T_s is not fitted to the low-Q intensity: it is held at the T_s of the collapse
of f, so that the fit tests whether the temperature scaling of the arrest also
describes the assembly. The script prints the root-mean-square scatter of
the data about the master curve (`scatter_percent`: exp of the rms residual in
ln I, with three parameters, minus 1) and the same scatter when the curve is
fitted without rescaling (T_s held at 1e4 K, where t~ = t_w): 19% against
90%. `fit_saxs` also uses `curve_fit`, with ln I_inf and ln t_I as
parameters. With no weights, `curve_fit` multiplies the covariance by the
variance of the residuals, so the uncertainties of I_inf, t_I and m come from
the scatter of the data about the master curve; T_s is held, so they leave out
the uncertainty of T_s. I_inf is an
extrapolation, because the master curve is still rising at the largest t~
measured, so I_inf and t_I
are strongly correlated and nothing is concluded from them; the script prints
their correlation from the covariance (0.97). Fig. 4a draws the master curve (gray line) over the range of the data
only. A sample is half arrested when f at the lowest Q falls to 0.5,
interpolated linearly between the two groups that bracket it.

**The time to half arrest against temperature, and arrest against structure**
(`arrest_vs_temperature.py`). Fig. 5 plots the three
measured half-arrest times on a logarithmic axis against T. Both bands of
slope pass through the mean temperature of the three points and the geometric
mean of their times, so only slopes are compared. The gray band spans the T_s
of the five Q bins, each widened by its s.d. (0.245-0.269 K, i.e.
an enthalpy barrier of 2.8-3.1 MJ/mol by dH = R T^2/T_s at 301.5 K); the purple band spans the
slopes that would follow if the barrier were the transition enthalpy of one
(VPAVG)30 chain, 172-462 kJ/mol (T_s = 1.64-4.39 K). The 28.00 °C sample never reached f = 0.5 and is left
out. Fig. 4b pairs f at the lowest Q of each fitted group with the low-Q
intensity of the same group, matched by the group midpoint; the script stops
if a midpoint matches more or fewer than one SAXS group. The gray line of
Fig. 4b is not fitted to that panel and adds no parameter: it pairs the master
curve of f (Fig. 3b) with the master curve of the low-Q intensity (Fig. 4a) at
the same t~ (Eq. 6 of the paper), over t~ = 1e2-1e7 s, so that it runs across the panel and
down to f = 0, which it approaches as the intensity approaches I_inf. Figs. 3 and 4 are drawn at
5.0 in rather than 7.0 in, so that their two panels come out square
(`DOUBLE_COL_NARROW` in `figure_style.py`); Fig. 5 is a single panel at the single-column width.

**The enthalpy barrier** (`arrest_vs_temperature.py`; Supplementary Notes 5.1 and 5.2).
Over the 0.75 K spanned, the rescaling exp[(T - T0)/T_s] and the rate of a
thermally activated step, k = kappa (k_B T/h) exp(dS/R) exp(-dH/RT) (Eq. 7
of the paper, with dG = dH - T dS), have the same slope d ln(rate)/dT when kappa is constant
and the 1/T from k_B T/h is neglected; changes of dH and dS with temperature
cancel in that slope. The enthalpy barrier is therefore dH = R T^2/T_s,
taken at the mean of the four temperatures, 301.5 K, with the uncertainty
propagated from T_s as s.d.(dH)/dH = s.d.(T_s)/T_s. An Arrhenius analysis reports the same number as the
activation energy E_a, which is why the script names these variables `EA`.
With the transition-state prefactor k_B T/h the barrier is RT smaller; the
script prints that value too. In Fig. 5 the band for the transition enthalpy
of one chain is purple, a hue none of the four temperatures uses.

**Repeatable fits.** The Makefile runs every script with one BLAS thread and `MKL_CBWR=COMPATIBLE`.
Some groups sit in flat minima of the two-mode fit, and without those settings
their f, reduced chi^2 and D0 move in the third digit from one run to the next
(for example f = 0.888 to 0.905 in the last 28.00 °C group); T_s and the
half-arrest times do not move. Run a script by hand with the same environment
variables to get the same numbers.

## How the committed data were produced

**NeXus conversion** (`nexus_convert_babnigg202110.py`, manifests alongside).
8-ID-I moved to NeXus around 2024 and `boost_corr_bin` reads only NeXus
metadata, so the 2021 Data Exchange records were converted. The frames are
symlinked, not copied. The ion chambers, ring current, times, geometry and
sample temperatures are read from the archive, and a field an acquisition did
not record is written as NaN, never as a placeholder. A few acquisitions
without a complete Data Exchange record are listed in the manifests and were
not converted. Data Exchange indexes the detector with `beam_center_x` along
its 512-pixel axis and NeXus with x along the 1024-pixel axis, so the
archive's centre (x=260.6, y=512.2) becomes (x=512.2, y=260.6); refined in
pySimpleMask against the measured scattering, it is (x=510.5, y=259.5).
`beam_center_position_x/y` are set equal to `position_x/y`, so the 8-ID-I
reader adds no offset to the centre. `restore_dx_metadata_2021-3.py` checks
that every metadata and result file carries the archive's monitors.

**The q-map** (`make_qmap_babnigg202110.py`). Geometry from the archive:
10.945 keV, 7.8 m, 76 um pixels, 512 x 1024. Mask: the union of the
hand-drawn 2021-3 beamstop, the detector blemish map, the pixels the 2021
Matlab mask excluded, and two stuck pixels, then q >= 0.0032 A^-1. Partition:
270 x 8 static and 27 x 1 dynamic bins, linear. The series is correlated
against `babnigg202110_nexus_Sq270_Dq27_Sphi8_Dphi1_Q0p0032_Lin_CrossRm2.hdf`.
CrossRm was built in the pySimpleMask 0.4.0 GUI, which adds the beamstop
cross arms and refines the beam centre; CrossRm2 is CrossRm with the second
stuck pixel masked, made by copying CrossRm and clearing that one pixel, so
every q value and bin edge is unchanged. The first stuck pixel, (30, 340),
reads about 0.75 photons per frame in every measurement. The second, (63, 166),
reads 1.5 photons per frame in every measurement from 17 Oct on, lies at
Q = 0.0214 A^-1, outside the five fitted bins, and was found by
`sweep_stuck_pixels_2021-3.py`, which compares every pixel with the median of
its q ring in every scan prefix of the beamtime.

**Correlation** (`run_babnigg202110_correlations.sh`). `boost_corr_bin`,
multi-tau, one GPU per process, with `--crop-ratio-threshold 0.5` (the default
of 1.0 crops whenever any pixel is masked, which returns all-NaN g2 for these
data) and `-w`, which overwrites a result in place. The six candidate
backgrounds were correlated separately (`run_empties_correlations_2021-3.sh`)
against `..._CrossRm.hdf`, the q-map before the second stuck pixel was masked;
the two maps share every q value and bin edge, and that pixel lies at
Q = 0.0214 A^-1, outside the fitted bins and the low-Q band.

**Reduction** (`reduce_babnigg202110.py`). Writes `trace_2021-3.csv`, one row
per acquisition with its start time, zone-3 RTD reading and setpoint, both ion
chambers and the mean of the stored I(Q) entries over 0.004-0.008 A^-1; the
groups of 100 acquisitions, anchored so that one starts at t_w = 0, with the
earliest group of each run replaced by its first 20 ramp acquisitions (the
~20 °C reference; the acquisitions between it and the first full group are not
averaged); each 6 °C reference and the static standard, averaged whole; and,
with the argument `empties`, the six candidate backgrounds. Run both calls
after a reprocessing. Every group passes two
outlier cuts (Supplementary Note 3.1). The first, `outlier_removal()` in
`common/utils.py`, compares the shape of each acquisition's g2, g2
uncertainty and log I(Q) with the rest of the group by cosine similarity and
drops the least similar 5% on each. The second, in `average_ranges.py`, drops
an acquisition whose mean I(Q) over 0.004-0.008 A^-1 exceeds the group median
by more than three robust standard deviations: a transient scatterer that the
shape score misses.

`average_ranges.py` is the reduction module of the companion repository
(PubCode-2021-IDPP-Reversibility, `analysis/SAXPCS_8id/average_ranges.py` at
commit 1dce2ec, MD5 80ee217f94330daed65add6f069c8cbe), copied here unchanged
on 29 Nov 2026 from `/home/8-id-i/QZ/Papers/`. It left this repository on
28 Oct 2026, and `reduce_babnigg202110.py` imports it from its own directory,
so a copy sat there when that script rebuilt `data_2021-3/` in November. This
is the copy that provides every function and constant the script calls (the
older `Archive/New/XPCS/average_ranges.py` does not); it was not rerun or
byte-compared against the one that ran. Its own `prefix`, `FILE_RANGES` and
`main()` describe the companion's 2022-1 data; `reduce_babnigg202110.py`
replaces `prefix` and `out_dir` and calls only `process_group()`, so do not
run `average_ranges.py` on its own. Each averaged file lists the acquisitions
that survived both cuts in `/xpcs/average/file_list`. Counted from those lists
(no script prints them): 77 to 91 of the 100 acquisitions of a full group at
the target temperature; 36 of 42, 54 of 63 and 58 of 66 in the shorter last
group at 28.25, 28.50 and 28.75 °C; 15 to 18 of the 20 of each 6 °C and ~20 °C
reference; 71 of the 100 of the static standard; and 42 of the 50 of the
empty cell E0411.

**Correlation of half acquisitions** (`run_halves_correlations_2021-3.sh`,
`reduce_halves_2021-3.py`, `g2_halves_2021-3.py`; Supplementary Note 2.2,
Supplementary Fig. 2). The first and the last half of each acquisition are
compared to test for a change of the sample during the 2 s of an acquisition. On
22 Dec 2026 the first 50,000 and the last 50,000 frames of the 1522
acquisitions of the 28.50 °C experiment (H0404_D7_285C10p) were correlated
separately on adamite, into `reprocess_results_part1` and
`reprocess_results_part2`. The q-map and the settings are those of the full
correlation, with `-b` and `-e` selecting the frames. In all 1522 result files
of each half, every dataset under `/xpcs/qmap` (the mask, the blemish map and
both Q partitions) is identical to that of the full-frame result. The
correlator build of that day (0.1.7.dev17+g394315d1c.d20261112) is later than
that of 26 Oct (0.1.7.dev17+g394315d1c): one acquisition correlated in full
with it agrees with its October result within 0.003 in g2, and within 0.2% of
the g2 uncertainty in the five fitted Q bins.

`reduce_halves_2021-3.py` averages each half in the seven groups at the target
temperature through `average_ranges.process_group()`, with the frame ranges of
the full-acquisition averages and the two outlier cuts applied to each half on
its own. It writes the averages into `data_2021-3/` under the name of the
full-acquisition average with `FirstHalf_` or `LastHalf_` in front. It
keeps 87 to 91 of the 100 acquisitions of a full group, and 54 and 53 of the
63 of the last group. The correlation of a half has 57 delays, to 0.82 s: the
first 57 of the 61 delays of the full acquisition. I(Q) of a half is put on
the absolute scale with the coefficient of the full acquisition: the stored
intensity is per frame, and the monitors are those of the whole acquisition.
`g2_halves_2021-3.py` draws I(Q) and g2 of the three and stops if the q-map of
a half average differs from that of the full average.

## Code that reads outside this repository

These scripts document how the committed data were produced. None of them is
on the path from the committed data to a figure, and `make figures` never runs
them. Every beamline data path is on `/gdata`, which APS backs up and which
mounts only on the beamline GPU hosts (amber, amazonite, adamite). They need
packages beyond `environment.yml`: `nexus_xpcs_aps`, the pySimpleMask source,
and `boost_corr`.

| Script | Out-of-repo location |
|---|---|
| `analysis/SAXPCS_8id/nexus_convert_babnigg202110.py` | `/gdata/s8id-dmdtn/2021-3/babnigg202110` (the Data Exchange archive) and `..._nexus` (the NeXus tree it writes) |
| `analysis/SAXPCS_8id/restore_dx_metadata_2021-3.py` | the same pair; checks that every file carries its monitors |
| `analysis/SAXPCS_8id/make_qmap_babnigg202110.py` | the same pair, the detector blemish map and the pySimpleMask source under `/home/beams*/8IDIUSER` |
| `analysis/SAXPCS_8id/sweep_stuck_pixels_2021-3.py` | the NeXus tree |
| `analysis/SAXPCS_8id/run_babnigg202110_correlations.sh`, `stop_babnigg202110_correlations.sh` | the NeXus tree; start `boost_corr_bin` on a GPU host, and stop that run before the beam returns |
| `analysis/SAXPCS_8id/run_empties_correlations_2021-3.sh` | the NeXus tree; the `boost_corr_bin` run of the six candidate backgrounds, copied verbatim from `correlation_run_empties/run.sh` there |
| `analysis/SAXPCS_8id/reduce_babnigg202110.py` | `/gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/reprocess_results`, the per-acquisition results `data_2021-3/` is averaged from. It averages through `average_ranges.py`, which uses `analysis/common/utils.py`. |
| `analysis/SAXPCS_8id/average_ranges.py` | the same `reprocess_results`; `reduce_babnigg202110.py` points it there |
| `analysis/SAXPCS_8id/run_halves_correlations_2021-3.sh` | the NeXus tree; the `boost_corr_bin` run of the two halves of the 28.50 °C acquisitions, into `reprocess_results_part1` and `reprocess_results_part2` there |
| `analysis/SAXPCS_8id/reduce_halves_2021-3.py` | those two directories, the per-acquisition results the `FirstHalf_` and `LastHalf_` files of `data_2021-3/` are averaged from. It averages through `average_ranges.py`. |

All paths are hard-coded at the top of each script. Every other script anchors
its input and output on its own directory and runs from any working directory.

## Where the 8-ID-I data live

| Path | What it holds |
|---|---|
| `/gdata/s8id-dmdtn/2021-3/babnigg202110` | Raw detector frames and the 2021 Data Exchange metadata. The archival copy, never written to. |
| `/gdata/s8id-dmdtn/2021-3/babnigg202110_nexus` | NeXus metadata rewritten for the current `boost_corr_bin`, the q-map, and `reprocess_results/`, the per-acquisition correlation results. `reprocess_results_part1/` and `reprocess_results_part2/` hold the results of the first and the last 50,000 frames of the 28.50 °C acquisitions. The `.bin` files are symlinks into the archive. |
| `/gdata/s8id-dmdtn/2025-1/qzhang202503/flux_control_results` | The four flux-control result files, E0171–E0174 (2025). Their raw frames are in the DM experiment qzhang202503, archived on 23 Aug 2025; see `analysis/Rad_Dam_Check/README.md`. |

## Numbers the scripts print

| Script | Prints | Run by |
|---|---|---|
| `analysis/SAXPCS_8id/temperature_series_2021-3.py` | the numbers quoted with Fig. 2, in the Methods and in Supplementary Note 3: fast fractions, D0, low-Q intensities of every group, background checks | `make figures` |
| `analysis/SAXPCS_8id/arrest_vs_temperature.py` | T_s and the master curve, the collapse at each Q, the SAXS on the same rescaled time axis and the half-arrest intensities; then the enthalpy barrier dH = k_B T^2/T_s (the enthalpy of activation; k_B T smaller with the transition-state prefactor k_B T/h), the transition enthalpy of one (VPAVG)30 chain and the bond number N from published calorimetry (Supplementary Note 5.3 and Supplementary Table 1; the bond number is printed only and is not quoted in the paper; the range of transition enthalpy combines the values of Luan et al. 1991, Reguera et al. 2003 and Ribeiro et al. 2009 with the salt dependence of Luan et al. 1991 and the chain-length dependence of Girotti et al. 2004, Fig. 4), the bands of slope of Fig. 5 and how far the middle half-arrest time lies off the line through the outer two, and the f and intensity pairs of Fig. 4b | `make figures` |
| `analysis/SAXPCS_8id/contrast_2021-3.py` | the speckle contrast with its uncertainty, beta = 0.1413 +/- 0.0004, its change across the band from a straight line, and the lower value of the five fitted bins (with Supplementary Fig. 4) | `make figures` |
| `analysis/Rad_Dam_Check/g2_SAXPCS_Rad_Cali.py` | the fluxes and ratios quoted with Supplementary Fig. 3 | `make figures` |
| `analysis/Rad_Dam_Check/Flux_Cal.py` | the raw flux for the recorded PIN-diode reading | by hand |

## Source data integrity

No data file is modified by producing a figure. The figure and number scripts
and the modules they import open every data file read-only. The scripts that
write (`make_qmap_babnigg202110.py`, `nexus_convert_babnigg202110.py`,
`restore_dx_metadata_2021-3.py --apply`, and `reduce_babnigg202110.py` and
`reduce_halves_2021-3.py` through `average_ranges.py`) write to beamline
storage or rebuild `data_2021-3/`, and `make` never runs them.

Nothing is rescaled between the calibration and the plot. `abs_xsec_coef()` is
built from millimetres, so every absolute intensity axis in this work is
**mm⁻¹**, plotted as the coefficient comes out. (The literature more often
quotes cm⁻¹, which is ten times larger.)
