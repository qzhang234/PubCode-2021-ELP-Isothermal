# Data and code for a manuscript under review

Everything needed to reproduce the manuscript: the reduced experimental data,
the analysis code that turns it into every data-derived figure, the
beamline-side code that produced the reduced data, and the LaTeX sources for
the manuscript and the Supplementary Information.

The measurement is small-angle X-ray photon correlation spectroscopy (SA-XPCS)
at APS beamline **8-ID-I**, October 2021 (beamtime 2021-3): four loadings of
the elastin-like polypeptide (VPAVG)30 held at 28.00, 28.25, 28.50 and
28.75 °C. Correlating the detector frames gives the fast and arrested
fractions at five length scales; averaging the same frames gives I(Q).

```
make env        # create the conda environment, once
make figures    # regenerate every data-derived figure from the reduced data
make papers     # compile main.pdf and si.pdf into manuscript/build/
make submission # standalone LaTeX sources with embedded references and figures, as one zip
make all        # figures + papers
make check      # report undefined citations / references / missing figures
make robustness # recompute the robustness numbers of Supplementary Notes 3.4 and 4.3 (no figure)
make clean      # remove LaTeX aux files, keep the PDFs
```

## Which code makes which figure

The figure files keep the names of an earlier figure order. The manuscript
cites them by label, so the printed number is the one in the first column.
`make figures` runs every script below from the committed data. `make papers`
then finds each PDF where its script wrote it, because the Makefile puts those
directories on `TEXINPUTS`.

| Printed figure | File | Made by | Reads |
|---|---|---|---|
| Fig. 1 | `manuscript/figures/Setup.pdf` | not generated: the approved illustrator schematic | -- |
| Fig. 2 | `analysis/SAXPCS_8id/Figure3_Isothermal_SAXPCS.pdf` | `analysis/SAXPCS_8id/temperature_series_2021-3.py` | `data_2021-3/` |
| Fig. 3 | `analysis/SAXPCS_8id/Figure4_Arrest_vs_Temperature.pdf` | `analysis/SAXPCS_8id/arrest_vs_temperature.py` | `data_2021-3/` |
| Fig. 4 | `analysis/SAXPCS_8id/Figure5_Shared_Temperature_Scaling.pdf` | `arrest_vs_temperature.py` | `data_2021-3/` |
| Fig. 5 | `analysis/SAXPCS_8id/Figure6_Enthalpy_Barrier.pdf` | `arrest_vs_temperature.py` | `data_2021-3/` |
| Supplementary Fig. 1 | panel a typeset in `si.tex`; panel b `manuscript/figures/FigureS1b_SDS_PAGE.png` | not generated: primer and template sequences, and a gel photograph | -- |
| Supplementary Fig. 2 | `analysis/Rad_Dam_Check/FigureS6_Flux_Control.pdf` | `analysis/Rad_Dam_Check/g2_SAXPCS_Rad_Cali.py` | `Rad_Dam_Check/cluster_results/`, `Pind_calibration.csv` |
| Supplementary Fig. 3 | `analysis/SAXPCS_8id/FigureS2_Calibration.pdf` | `analysis/SAXPCS_8id/calibration_figure.py` | constants in `abs_xsec.py`; no data file |
| Supplementary Fig. 4 | `analysis/SAXPCS_8id/FigureS3_Contrast.pdf` | `analysis/SAXPCS_8id/contrast_2021-3.py` | the static standard in `data_2021-3/` |
| Supplementary Figs. 5-8 | `analysis/SAXPCS_8id/FigureS7_Temperature_2800.pdf` to `FigureS10_Temperature_2875.pdf`, one per temperature | `temperature_series_2021-3.py` | `data_2021-3/` |
| Supplementary Fig. 9 | `analysis/SAXPCS_8id/FigureS12_Fast_Mode.pdf` | `temperature_series_2021-3.py` | `data_2021-3/` |
| Supplementary Fig. 10 | `analysis/SAXPCS_8id/FigureS11_Collapse_AllQ.pdf` | `arrest_vs_temperature.py` | `data_2021-3/` |
| Supplementary Fig. 11 | `analysis/SAXPCS_8id/FigureS13_Half_Arrest_Ramp.pdf` | `arrest_vs_temperature.py` | `data_2021-3/` |

Fig. 2 is the top row of Supplementary Fig. 7: the same 28.50 °C fits, drawn twice by one
script. Every correlation-function fit behind Figs. 2 to 5 and Supplementary Figs. 5-11 is Equation
2 of the main text, fitted by one function, `fit_seeded()` in
`analysis/SAXPCS_8id/xpcs_fit.py`, in both figure scripts.

Some numbers in the text come from scripts that print them rather than draw:

| Script | Prints | Run by |
|---|---|---|
| `analysis/SAXPCS_8id/temperature_series_2021-3.py` | the numbers quoted with Fig. 2 and in Supplementary Notes 3 and 4: fast fractions, D0, low-Q intensities of every group, background checks | `make figures` |
| `analysis/SAXPCS_8id/arrest_vs_temperature.py` | T_s and the master curve, the collapse at each Q, the SAXS on the same rescaled time axis, the half-arrest intensities, and the checks on the half-arrest threshold and the Q band; then the enthalpy barrier dH = k_B T^2/T_s (the enthalpy of activation; k_B T smaller with the transition-state prefactor k_B T/h), D0, the fast relaxation time 1/(D0 Q^2) and the waiting time t_w compared at the same rescaled time across temperatures, the transition enthalpy of one (VPAVG)30 chain and the bond number N from published calorimetry (Supplementary Notes 6.4 and 6.9 and Supplementary Table 1; the range of transition enthalpy combines the values of Luan et al. 1991, Reguera et al. 2003 and Ribeiro et al. 2009 with the salt dependence of Luan et al. 1991 and the chain-length dependence of Girotti et al. 2004, Fig. 4), the bands of slope of Fig. 5 and the T_s of the three half-arrest times alone, the time the ramp adds before t_w = 0 with T_s, the enthalpy barrier and the half-arrest times refitted to include it (Supplementary Fig. 11), and the f and intensity pairs of Fig. 4b | `make figures` |
| `analysis/SAXPCS_8id/general_model_check.py` | how far T_s and f move under five versions of the g2 fit (Supplementary Notes 3.4 and 4.3); about six minutes | `make robustness` |
| `analysis/SAXPCS_8id/contrast_2021-3.py` | the speckle contrast with its uncertainty, beta = 0.1413 +/- 0.0004, its change across the band from a straight line, and the lower value of the five fitted bins (with Supplementary Fig. 3) | `make figures` |
| `analysis/Rad_Dam_Check/g2_SAXPCS_Rad_Cali.py` | the fluxes and ratios quoted with Supplementary Fig. 2 | `make figures` |
| `analysis/Rad_Dam_Check/Flux_Cal.py` | the raw flux for the recorded PIN-diode reading | by hand |

## Code structure

```
.
├── Makefile              the whole build: figures, the three PDFs, make check, make robustness
├── README.md             this file
├── analysis/
│   ├── environment.yml   the conda environment env-2021-LLDP, matplotlib pinned
│   ├── common/
│   │   ├── figure_style.py  house figure style: column widths, 8 pt Arial, line widths, save_fig()
│   │   └── utils.py      the first outlier cut and the group average, used by the reduction
│   ├── SAXPCS_8id/       the 2021-3 temperature series
│   │   ├── data_2021-3/                  committed reduced data (127 MB): 85 averaged NeXus files
│   │   │                                 and trace_2021-3.csv, one row per acquisition
│   │   ├── temperature_series_2021-3.py  figure script: Fig. 2, Supplementary Figs. 5-9
│   │   ├── arrest_vs_temperature.py      figure script: Figs. 3 to 5, Supplementary Figs. 10 and 11
│   │   ├── calibration_figure.py         figure script: Supplementary Fig. 3
│   │   ├── general_model_check.py        robustness numbers, no figure
│   │   ├── contrast_2021-3.py            figure script: Supplementary Fig. 4, the speckle contrast
│   │   ├── xpcs_fit.py       shared: Equation 2, the seeded fit, beta from the static standard
│   │   ├── series_2021_3.py  shared: the t_w origin and the absolute, background-subtracted I(Q)
│   │   ├── nexus_read.py     shared: readers for the averaged NeXus files
│   │   ├── abs_xsec.py       shared: the ion-chamber calibration to absolute intensity (mm^-1)
│   │   ├── reduce_babnigg202110.py, average_ranges.py, nexus_convert_babnigg202110.py,
│   │   │   restore_dx_metadata_2021-3.py, make_qmap_babnigg202110.py,
│   │   │   sweep_stuck_pixels_2021-3.py, run_ and stop_babnigg202110_correlations.sh,
│   │   │   run_empties_correlations_2021-3.sh
│   │   │                     beamline-side code that produced data_2021-3/, never run by make (see below)
│   │   ├── *_manifest.csv, nexus_manual.txt   records of the NeXus conversion
│   │   └── Figure*.pdf       the generated figures
│   └── Rad_Dam_Check/        the flux-dependence control; see its README.md
│       ├── g2_SAXPCS_Rad_Cali.py   figure script: Supplementary Fig. 2
│       ├── Flux_Cal.py             PIN-diode current to photon flux
│       ├── Pind_calibration.csv, PINdiode_Calibration_DP00429_2024-02-01.pdf
│       └── cluster_results/        the four committed result files, E0171-E0174
├── manuscript/           LaTeX sources and compiled PDFs; see manuscript/README.md
│   ├── main.tex, si.tex
│   ├── reference.bib
│   ├── figures/          artwork that is not generated: Setup.pdf (Fig. 1),
│   │                     FigureS1b_SDS_PAGE.png (Supplementary Fig. 1b), anl.png (letterhead logo);
│   │                     SDS-PAGE.png is the gel image that panel was prepared from
│   ├── build/            main.pdf and si.pdf, tracked; aux files, ignored
│   └── texmf/            vendored naturemag.bst and captdef, so the build needs no root install
└── tools/
    ├── check_refs.py     checks every cited reference against CrossRef
    ├── pdf_comments.py   matches exported PDF review comments to the text they mark
    └── package_submission.py  make submission: main.tex and si.tex with references and
                          cross-document numbers inlined, plus their figures, in one zip
```

`data_2021-3/` holds the group averages of the four loadings and their 6 °C
references, the empty-cell and air measurements, and the static standard used
for the speckle contrast. The earliest group of each loading is its ~20 °C
reference: the average of the first 20 acquisitions of its heating ramp (RTD
20.0-20.2 °C).

Kept locally and gitignored: `reference/`, the PDFs of cited papers used for
the citation audit. `.loglogin` and `analysis/.loglogin` are beamline
login logs carried over from the acquisition account; nothing here uses them.

### Data flow

```
/gdata/s8id-dmdtn/2021-3/babnigg202110         raw frames and 2021 metadata (beamline only)
    --> nexus_convert_babnigg202110.py, restore_dx_metadata_2021-3.py
/gdata/s8id-dmdtn/2021-3/babnigg202110_nexus   NeXus metadata
    --> make_qmap_babnigg202110.py, sweep_stuck_pixels_2021-3.py     the q-map and its mask
    --> boost_corr_bin (run_babnigg202110_correlations.sh; the backgrounds:
        run_empties_correlations_2021-3.sh)                         one result per acquisition
    --> reduce_babnigg202110.py + average_ranges.py   groups of 100 acquisitions, two outlier cuts
analysis/SAXPCS_8id/data_2021-3/               committed; everything below runs from here
    --> contrast_2021-3.py            --> Supplementary Fig. 4
    --> temperature_series_2021-3.py  --> Fig. 2, Supplementary Figs. 5-9
    --> arrest_vs_temperature.py      --> Figs. 3 to 5, Supplementary Figs. 10 and 11
    --> general_model_check.py        --> numbers on stdout
abs_xsec.py constants                 --> calibration_figure.py   --> Supplementary Fig. 3
analysis/Rad_Dam_Check/cluster_results/ --> g2_SAXPCS_Rad_Cali.py --> Supplementary Fig. 2
manuscript/*.tex and the figures above --> make papers --> manuscript/build/*.pdf
```

The figure scripts share their building blocks instead of copying them:
`xpcs_fit.py` holds the model and the fit, `series_2021_3.py` the waiting-time origin and
the SAXS, `nexus_read.py` the file readers, and `abs_xsec.py` the absolute
scale. Every figure script imports `common/figure_style.py`, so all the figures
share one style. Each script is a plain top-to-bottom program; run it from any
directory, and it reads and writes next to itself.

The scripts are written to be read with basic Python: ordinary loops and
functions, no classes or decorators. Comments in the code are short; the
reasons behind each analysis choice are collected below, under "How the
figures are computed". Only the figures the manuscript uses are kept in the
repository.

## How the figures are computed

The analysis choices, and where each lives in the code. The Supplementary Information gives
the evidence for them; the numbers quoted here are ones the scripts print.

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
seven of eight attenuation points (the unattenuated point lies off the line
the others define); T is the ratio of the two chambers divided by the
transmission of the air path between them, 0.8679 +/- 0.0009. The calibration
was recorded in a separate beamtime on the same ion chambers; its eight points
are constants of `abs_xsec.py` and are drawn in Supplementary Fig. 3. Lengths are in
millimetres, so every absolute axis is in mm^-1, ten times smaller than the
cm^-1 the literature more often quotes. The implementation reproduces the
original beamline notebooks (not in this repository) to 2% when the thickness
is set to their 1 mm.

**Background subtraction** (`series_2021_3.py`, `temperature_series_2021-3.py`;
Supplementary Note 3.3). The empty cell E0411 is subtracted on the absolute scale with
the coefficient `BG_COEF` = 0.80. Six candidate background measurements exist,
and their beamline labels do not reliably say what was in the cell, so the
choice rests on the monitors and on I(Q): E0411 is the only one with material
in the beam that the chambers see, and none holds a liquid column of the
sample thickness. The coefficient trades the flatness of the 6 °C references
against a subtraction dip near 0.004-0.005 A^-1. To compare coefficients, each
reference is reduced to its median in nine logarithmic Q bins over
0.0036-0.0305 A^-1 and divided by its plateau over 0.012-0.0305 A^-1, so every
decade of Q counts equally; least squares on I itself would be dominated by
the lowest Q, where the empty cell is several times the 6 °C signal. The
flattest coefficient is 0.847-0.882 for the four references; at 0.80 they rise
1.26- to 1.45-fold toward low Q and turn back up by at most 4%. No buffer was
measured in this beamtime, so the subtraction cannot remove windows, solvent
and parasitic scattering together: at 0.004 A^-1 the subtracted background is
2.4-3.0 times the 6 °C signal. The fitted groups average 54-322 times the
subtracted background over 0.004-0.008 A^-1, so this limit bears on the 6 °C
references alone. I(Q) is drawn from the lowest fitted Q bin outward; below it
the points sit on the edge of the beamstop shadow. Loading D8 was measured at
6 °C before and after its isothermal experiment, and the earlier measurement
(H0402, the first of the beamtime) still holds undissolved material, so D8's
reference is the later one, H0403.

**Speckle contrast** (`xpcs_fit.measure_beta()`, `contrast_2021-3.py`; Supplementary
Note 3.4, Supplementary Fig. 4). beta is a property of the beam and the detector, so it is
measured once and held fixed in every fit. The correlation function of a
static sample is flat at 1 + beta. On the static standard B0005, the glassy-carbon
coupon NIST SRM 3600 (Allen et al., J. Appl. Cryst. 50, 462-474, 2017;
used here only as a static scatterer), a constant is fitted to g2 in every Q bin (`flat_level`, delays below
2 s), and a constant fitted to the values of the nine bins between 0.0085 and
0.0165 A^-1 gives beta = 0.1413 +/- 0.0004 (`fit_constant`); both steps use
`curve_fit` with `absolute_sigma=False`. Supplementary Fig. 4a shows g2 of the
standard at 0.0125 A^-1 with its constant, and Fig. 4b the nine values with theirs. The nine values scatter by more than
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

**The correlation-function fit** (`xpcs_fit.py`; Supplementary Notes 4.1-4.3).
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
held at each of 0.20, 0.25, ..., 1.30, then releases it from the best of those
and keeps the released fit only if its chi^2 is no worse. p_fast is free in
each group, because it falls from about 1 to about 0.2 as a sample arrests.

**Which groups are fitted, and what is drawn** (`temperature_series_2021-3.py`).
A group is fitted when the median g2 uncertainty at the lowest Q between 1e-4
and 1e-2 s is at most 0.016, a noise limit carried over from an earlier
analysis, and kept when its reduced chi^2 is below 10; 34 groups pass. Where f
at the lowest Q is below 0.25 the fit does not fix D0 (holding p_fast anywhere
from 0.15 to 0.25 changes D0 four-fold or more at nearly the same chi^2), so D0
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
(`arrest_vs_temperature.py`; Supplementary Notes 5.1 and 5.2). f at the lowest Q of all 34
groups is fitted with one master curve, f = f_0 / [1 + (t~/t~_c)^n] (f_0 is `A` in the script) with
t~ = t_w exp[(T - T0)/T_s], each point weighted by its fit uncertainty
(1/sigma_f^2, as in the g2 fits). This form is a generalized Lorentzian: a Lorentzian with a free
exponent n in place of 2 (Eq. 4 of the paper). T0 = 28.00 °C is an arbitrarily chosen reference temperature:
exp[(T - T0)/T_s] factorises, so T0 slides the curve along t~ and leaves T_s
unchanged. `fit_bin` fits with `scipy.optimize.curve_fit`, with t~_c fitted as
ln t~_c and no upper bound on n. The uncertainty of each of the four fitting parameters is one standard
deviation from the covariance matrix with `absolute_sigma=False`: the
covariance is multiplied by the reduced chi^2 (876 at the lowest Q), as in
every fit of the repository. The uncertainty of t~_c is
carried from that of ln t~_c as t~_c * s.d.(ln t~_c). Each higher Q bin is
collapsed on its own the same way. The low-Q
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
only. The Q band is a choice, so the script repeats the fit, at the same T_s,
for the mean intensity over 0.0031-0.0081 A^-1, the full width of the five
fitted Q bins. A sample is half arrested when f at the lowest Q falls to 0.5,
interpolated linearly between the two groups that bracket it. The script also
prints the same reading for thresholds of 0.3 to 0.7.

**The time to half arrest against temperature, and arrest against structure**
(`arrest_vs_temperature.py`; Supplementary Notes 6.5 and 5.3). Fig. 5 plots the three
measured half-arrest times on a logarithmic axis against T. Both bands of
slope pass through the mean temperature of the three points and the geometric
mean of their times, so only slopes are compared. The gray band spans the T_s
of the five Q bins, each widened by its s.d. (0.247-0.287 K, i.e.
an enthalpy barrier of 2.6-3.1 MJ/mol by dH = R T^2/T_s at 301.5 K); the purple band spans the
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

**The enthalpy barrier** (`arrest_vs_temperature.py`; Supplementary Notes 6.1 to 6.3).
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

**The ramp before t_w = 0** (`arrest_vs_temperature.py`; Supplementary Note 6.6,
Supplementary Fig. 11). t_w counts from arrival at the target, but the
0.1 °C/min ramp from 20 °C comes first. `ramp_time(T, T_s)` integrates
exp[(T_RTD - T)/T_s] over the RTD readings of `trace_2021-3.csv` up to
t_w = 0 (trapezoid rule, one reading per acquisition): the time, counted at the
target temperature, that the rescaled time would advance on the ramp if the same T_s
held there. It comes to T_s divided by the heating rate, 160-161 s at
T_s = 0.269 K, and does not depend on T0. With `ramp=True`, `fit_bin` adds that
time to every t_w at each T_s it tries, so T_s and the added time are fitted
together and no parameter is added; the uncertainties come from the scaled
covariance as without the ramp. With `ramp=True`, `fit_saxs` adds the same time
to the waiting times of the low-Q intensity, at the T_s refitted to f.
Supplementary Fig. 11 redraws Fig. 5 with both readings. Its gray band runs
from the lowest per-bin T_s less its s.d. to the highest plus its s.d., over
both readings (0.247-0.297 K), and both bands pass through the mean
temperature of the three samples and the geometric mean of their six
half-arrest times.

**Robustness** (`general_model_check.py`, `make robustness`). The collapse is
repeated with f from five versions of the fit, listed in the script's
docstring: Equation 2 as used; the general two-mode form with tau_fast free in
every bin, seeded and unseeded; p_fast fixed at 0.5; and the lower contrast of
the fitted bins.

## Reproducibility

The reduced data every figure is drawn from are committed:
`analysis/SAXPCS_8id/data_2021-3/` (127 MB: one averaged NeXus file per group
of acquisitions, plus the per-acquisition trace of time, RTD temperature,
monitors and low-Q intensity) and `analysis/Rad_Dam_Check/cluster_results/`.
**`make figures` and `make papers` therefore run from a clone of this
repository alone** -- no beamline account, no network, no raw data.

The Makefile runs every script with one BLAS thread and `MKL_CBWR=COMPATIBLE`.
Some groups sit in flat minima of the two-mode fit, and without those settings
their f, reduced chi^2 and D0 move in the third digit from one run to the next
(for example f = 0.888 to 0.905 in the last 28.00 °C group); T_s and the
half-arrest times do not move. Run a script by hand with the same environment
variables to get the same numbers.

### Code that reads outside this repository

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

All paths are hard-coded at the top of each script. Every other script anchors
its input and output on its own directory and runs from any working directory.

### How the committed data were produced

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
that survived both cuts in `/xpcs/average/file_list`.

### Where the 8-ID-I data live

| Path | What it holds |
|---|---|
| `/gdata/s8id-dmdtn/2021-3/babnigg202110` | Raw detector frames and the 2021 Data Exchange metadata. The archival copy, never written to. |
| `/gdata/s8id-dmdtn/2021-3/babnigg202110_nexus` | NeXus metadata rewritten for the current `boost_corr_bin`, the q-map, and `reprocess_results/`, the per-acquisition correlation results. The `.bin` files are symlinks into the archive. |
| `/gdata/s8id-dmdtn/2025-1/qzhang202503/flux_control_results` | The four flux-control result files, E0171–E0174 (2025). Their raw frames are in the DM experiment qzhang202503, archived on 23 Aug 2025; see `analysis/Rad_Dam_Check/README.md`. |

## Source data integrity

No data file is modified by producing a figure. The figure and number scripts
and the modules they import open every data file read-only. The scripts that
write (`make_qmap_babnigg202110.py`, `nexus_convert_babnigg202110.py`,
`restore_dx_metadata_2021-3.py --apply` and `reduce_babnigg202110.py` through
`average_ranges.py`) write to beamline storage or rebuild `data_2021-3/`, and
`make` never runs them.

Nothing is rescaled between the calibration and the plot. `abs_xsec_coef()` is
built from millimetres, so every absolute intensity axis in this work is
**mm⁻¹**, plotted as the coefficient comes out. (The literature more often
quotes cm⁻¹, which is ten times larger.)
