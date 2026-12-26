# analysis

Data reduction and figure generation for the paper. The repository-root
`README.md` is the map: which script makes which figure, what each one reads
and writes, the order to run them, and the analysis in brief.

This file gives the settings of each step, and how the committed data were
produced from the raw frames. Paths are relative to the repository root
unless a folder is named; the scripts are in `analysis/SAXPCS_8id/`.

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

## From the committed data to the figures

`make figures` runs every step below from `data_2021-3/`.

**Fits.** Every fit uses `scipy.optimize.curve_fit` with
`absolute_sigma=False`: an uncertainty is one standard deviation from the
covariance matrix, multiplied by the reduced chi^2 of the fit. Straight lines
and constants go through `fit_line()` and `fit_constant()` of `xpcs_fit.py`.

**Repeatable numbers.** The Makefile sets one BLAS thread and
`MKL_CBWR=COMPATIBLE`. Without them f, the reduced chi^2 and D0 of some groups
move in the third digit from one run to the next; T_s and the half-arrest
times do not. Set the same variables to run a script by hand.

### Waiting time (`series_2021_3.py`)

- t_w = 0 is the first acquisition whose stage-RTD reading in
  `trace_2021-3.csv` has reached the target temperature.
- Acquisitions are averaged in groups of 100, with one group boundary at
  t_w = 0. A group is placed at the midpoint of its acquisitions.
- Groups that start before t_w = 0 belong to the ramp and are not fitted.

### Absolute intensity and background (`abs_xsec.py`, `series_2021_3.py`)

- I_abs(Q) = N_frames / (t_exp F T L dOmega) x I(Q), with I(Q) in photons per
  pixel per frame, t_exp = 2 s, L = 2 mm and dOmega = (76 um / 7.8 m)^2.
  Lengths are in millimetres, so I_abs is in mm^-1.
- F is the flux from the upstream ion chamber, through a straight line fitted
  to the eight points of the PIN-diode calibration (constants of
  `abs_xsec.py`, Supplementary Fig. 5).
- T is the ratio of the two ion chambers divided by the transmission of the
  air path between them, 0.8680 +/- 0.0009.
- The empty cell E0411 is subtracted on the absolute scale with
  `BG_COEF` = 0.80. No buffer was measured, so the scattering of the solvent
  is not subtracted.
- I(Q) is drawn from the lowest fitted Q bin outward; below it the points lie
  at the edge of the beamstop shadow.
- The 6 °C reference of loading D8 is H0403, measured after its isothermal
  experiment. H0402, measured before it, shows excess scattering at low Q.
- The low-Q intensity Ibar_lowQ is the mean of I_abs(Q) over
  0.004-0.008 A^-1 (`BAND`).

### Speckle contrast (`contrast_2021-3.py`, `xpcs_fit.measure_beta()`)

- Static standard B0005, the glassy-carbon coupon NIST SRM 3600.
- A constant is fitted to g2 in each Q bin over delays below 2 s. A constant
  fitted to the nine bins between 0.0085 and 0.0165 A^-1 (`BETA_BAND`) gives
  beta = 0.1413 +/- 0.0004.
- The five fitted bins are not used: the standard is scratched, and its
  parasitic scattering lowers the apparent contrast at low Q.
- beta is held fixed in every fit of g2. Its uncertainty is not propagated.

### Fit of the correlation functions, Eq. 2 (`xpcs_fit.fit_seeded()`)

- Data: g2 of the five lowest Q bins of a group, 0.00359-0.00756 A^-1
  (175-83 nm), fitted together and weighted by the g2 uncertainty. For a
  group of N acquisitions the uncertainty is sqrt(sum sigma_i^2)/N, where
  sigma_i is the standard error of g2 over the pixels of the Q bin.
- Free in each Q bin: f and tau_slow. Shared by the five bins: D0, p_fast and
  p_slow. The fast time is imposed as tau_fast = 1/(D0 Q^2).
- Bounds: 0 <= f <= 1, 1 <= tau_slow <= 1e4 s, 0.2 <= p <= 3,
  1e2 <= D0 <= 1e10 A^2/s.
- Start: the fit is first run with p_fast held at 0.20, 0.25, ..., 1.30
  (`P_GRID`). The final fit, with p_fast free, starts from the best of these.
  Without this step the fit can end in a minimum in which the fast term
  imitates the slow one.

### Which groups are fitted (`temperature_series_2021-3.py`)

- A group is fitted when the median g2 uncertainty at the lowest Q between
  1e-4 and 1e-2 s is at most 0.016 (`ERR_MAX`), and kept when its reduced
  chi^2 is below 10 (`CHI2_MAX`). 34 of the 38 groups pass.
- Not fitted: the first three groups at 28.00 °C and the first at 28.25 °C,
  where the sample still scatters weakly. Their I(Q) is used.
- Where f at the lowest Q is below 0.25 (`RATE_MIN_F`), the fit does not
  determine D0. D0 and p_fast of those groups are not drawn or quoted.

### Master curves and enthalpy barrier (`arrest_vs_temperature.py`)

- Rescaled time: t~ = t_w exp[(T - T0)/T_s], with T0 = 28.00 °C (`T_REF`).
- Arrest, Eq. 4 (`fit_bin`): f = f_0 / [1 + (t~/t~_c)^n], fitted to f at the
  lowest Q of the 34 groups with weights 1/sigma_f^2. Free: f_0 (`A` in the
  script), n (no upper bound), ln t~_c and T_s. The reduced chi^2 is 341:
  f scatters about the curve by more than its uncertainties, and the
  uncertainty of T_s carries this scatter. Each higher Q bin is fitted the
  same way on its own.
- Assembly, Eq. 5 (`fit_saxs`): Ibar_lowQ = I_inf / [1 + (t_I/t~)^m], fitted
  to ln Ibar_lowQ of all 38 groups with equal weights. Free: ln I_inf, ln t_I
  and m. T_s is held at the value of the fit of f.
- A parameter x fitted as ln x has the uncertainty x s.d.(ln x).
- Half arrest: f at the lowest Q = 0.5, interpolated linearly between the two
  groups that bracket it. The 28.00 °C sample does not reach it.
- Enthalpy barrier, Eq. 10: dH = R T^2/T_s at T = 301.5 K, the mean of the
  four temperatures, with s.d.(dH)/dH = s.d.(T_s)/T_s.
- Fig. 5: both bands pass through the mean temperature and the geometric mean
  of the three half-arrest times. One band spans the T_s of the five Q bins
  with their uncertainties, 0.245-0.269 K (2.8-3.1 MJ/mol). The other spans
  the transition enthalpy of one chain, 172-462 kJ/mol (T_s = 1.64-4.39 K).

## From the raw frames to the committed data

These scripts were run at the beamline, in the order below. `make` never runs
them. They read `/gdata`, with every path set at the top of the script, and
need `nexus_xpcs_aps`, the pySimpleMask source and `boost_corr`, which are not
in `environment.yml`.

### 1. NeXus metadata (`nexus_convert_babnigg202110.py`)

- `boost_corr_bin` reads only NeXus metadata, so the 2021 Data Exchange
  records were converted. The frames are symlinked, not copied.
- A field that an acquisition did not record is written as NaN. Acquisitions
  without a complete record are listed in the manifests and were not
  converted.
- Data Exchange gives the beam centre as (x=260.6, y=512.2), with x along the
  512-pixel axis. NeXus has x along the 1024-pixel axis: (x=512.2, y=260.6),
  refined in pySimpleMask to (x=510.5, y=259.5).
- `beam_center_position_x/y` are set equal to `position_x/y`, so the reader
  adds no offset to the centre.
- `restore_dx_metadata_2021-3.py` checks that every file carries the monitors
  of the archive.

### 2. q-map (`make_qmap_babnigg202110.py`)

- Geometry: 10.945 keV, 7.8 m, 76 um pixels, 512 x 1024.
- Mask: the hand-drawn 2021-3 beamstop, the detector blemish map, the pixels
  excluded by the 2021 Matlab mask and two stuck pixels, (30, 340) and
  (63, 166); then q >= 0.0032 A^-1.
- Partition: 270 x 8 static and 27 x 1 dynamic bins, linear.
- File: `babnigg202110_nexus_Sq270_Dq27_Sphi8_Dphi1_Q0p0032_Lin_CrossRm2.hdf`.
  `CrossRm` was built in the pySimpleMask 0.4.0 GUI, which adds the cross arms
  of the beamstop and refines the beam centre. `CrossRm2` is `CrossRm` with
  the second stuck pixel masked; every q value and bin edge is unchanged.
- `sweep_stuck_pixels_2021-3.py` found the second stuck pixel, at
  Q = 0.0214 A^-1, by comparing every pixel with the median of its q ring.

### 3. Correlation (`run_babnigg202110_correlations.sh`)

- `boost_corr_bin` 0.1.7, multi-tau, one GPU per process, one result per
  acquisition, with `-w` to overwrite a result in place.
- `--crop-ratio-threshold 0.5`: the default of 1.0 crops whenever a pixel is
  masked, which returns all-NaN g2 for these data.
- The six candidate backgrounds were correlated with
  `run_empties_correlations_2021-3.sh` against `CrossRm`. The pixel in which
  the two q-maps differ lies outside the fitted bins and the low-Q band.

### 4. Reduction (`reduce_babnigg202110.py`)

- Writes `trace_2021-3.csv`: one row per acquisition with its start time, the
  zone-3 RTD reading and setpoint, both ion chambers and the mean I(Q) over
  0.004-0.008 A^-1.
- Writes the group averages: groups of 100 acquisitions anchored at t_w = 0.
  The earliest group of each run is its first 20 ramp acquisitions, the
  ~20 °C reference. Each 6 °C reference and the static standard are averaged
  whole. With the argument `empties` it averages the six candidate
  backgrounds; run both calls after a reprocessing.
- First outlier cut (`outlier_removal()` in `common/utils.py`): the shape of
  g2, of the g2 uncertainty and of log I(Q) of each acquisition is compared
  with the rest of the group by cosine similarity, and the least similar 5%
  on each is dropped.
- Second outlier cut (`average_ranges.py`): an acquisition is dropped when its
  mean I(Q) over 0.004-0.008 A^-1 exceeds the group median by more than three
  robust standard deviations.
- Each averaged file lists the acquisitions it kept in
  `/xpcs/average/file_list`: 77 to 91 of the 100 in a full group, and 71 of
  the 100 of the static standard.
- `average_ranges.py` is the reduction module of the companion repository
  (PubCode-2021-IDPP-Reversibility, commit 1dce2ec), unchanged. It was not
  byte-compared with the copy that ran. `reduce_babnigg202110.py` sets its
  `prefix` and `out_dir` and calls only `process_group()`; do not run
  `average_ranges.py` on its own.

### 5. Half acquisitions (`run_halves_correlations_2021-3.sh`, `reduce_halves_2021-3.py`)

- The first and the last 50,000 frames of the 1522 acquisitions of the
  28.50 °C experiment (H0404_D7_285C10p) were correlated separately, with the
  q-map and the settings of step 3 and `-b` and `-e` selecting the frames.
- Each half is averaged in the seven groups at the target temperature, with
  the frame ranges and the two outlier cuts of step 4. The files are named
  after the full-acquisition average, with `FirstHalf_` or `LastHalf_` in
  front.
- A half has 57 delays, to 0.82 s. Its I(Q) is put on the absolute scale with
  the coefficient of the full acquisition.

### Where the data are

| Path | Holds |
|---|---|
| `/gdata/s8id-dmdtn/2021-3/babnigg202110` | Raw frames and the 2021 Data Exchange metadata. The archival copy, never written to. |
| `/gdata/s8id-dmdtn/2021-3/babnigg202110_nexus` | NeXus metadata, the q-map, and `reprocess_results/` with one correlation result per acquisition. `reprocess_results_part1/` and `reprocess_results_part2/` hold the two halves of step 5. |
| `/gdata/s8id-dmdtn/2025-1/qzhang202503/flux_control_results` | The four flux-control results, E0171-E0174; see `analysis/Rad_Dam_Check/README.md`. |

`/gdata` is mounted only on the beamline GPU hosts.
