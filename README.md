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
make clean      # remove LaTeX aux files, keep the PDFs
```

This file is the map of the repository and an outline of the analysis. The
reason for each analysis choice, and how the committed data were produced from
the raw frames, are in [`analysis/README.md`](analysis/README.md).

## The analysis in brief

Equation and figure numbers are those of the paper. An acquisition is 100,000
frames recorded in 2 s; t_w is the waiting time at the target temperature.

### Flow of the data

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
    --> temperature_series_2021-3.py  --> Fig. 2, Supplementary Figs. 6-10
    --> arrest_vs_temperature.py      --> Figs. 3 to 5, Supplementary Fig. 11
abs_xsec.py constants                 --> calibration_figure.py   --> Supplementary Fig. 5
babnigg202110_nexus, the 28.50 °C acquisitions
    --> boost_corr_bin on the first and on the last 50,000 frames
        (run_halves_correlations_2021-3.sh)
    --> reduce_halves_2021-3.py + average_ranges.py   the same groups and outlier cuts
analysis/SAXPCS_8id/data_2021-3/, the FirstHalf_ and LastHalf_ files   committed
    --> g2_halves_2021-3.py           --> Supplementary Fig. 2
analysis/Rad_Dam_Check/cluster_results/ --> g2_SAXPCS_Rad_Cali.py --> Supplementary Fig. 3
manuscript/*.tex and the figures above --> make papers --> manuscript/build/*.pdf
```

### Flow of the analysis

1. **Groups of acquisitions** (`reduce_babnigg202110.py`, beamline side). Each
   acquisition is correlated on its own, which gives its I(Q) and, in every Q
   bin, its g2 with an uncertainty. Consecutive acquisitions are averaged in
   groups of 100, about 10 min, after two outlier cuts that leave 77 to 91 of
   the 100. One group is one t_w, and its file holds both the I(Q) and the g2,
   so the SAXS and the dynamics of a group come from the same acquisitions.
   The four isothermal experiments give 38 groups.
2. **Speckle contrast** (`contrast_2021-3.py`; Supplementary Fig. 4). g2 of a
   static standard is flat at 1 + beta. A constant fitted to g2 in each Q bin,
   then a constant fitted to the beta of nine Q bins, gives
   beta = 0.1413 +/- 0.0004. beta is held fixed in every fit of step 3.
3. **Correlation functions, Eq. 2** (`fit_seeded()` in `xpcs_fit.py`; Fig. 2).
   One fit per group: g2 of the five lowest Q bins, 0.00359-0.00756 A^-1,
   fitted together and weighted by its uncertainty. f and tau_slow are free in
   each Q bin; D0, p_fast and p_slow are shared by the five bins. This gives
   f(Q, t_w) with its uncertainty for 34 groups. The other four (the first
   three at 28.00 °C and the first at 28.25 °C) are not fitted: their
   scattering is still too weak for g2.
4. **Master curve of the arrest, Eqs. 3 and 4** (`arrest_vs_temperature.py`;
   Fig. 3b). One fit to f at the lowest Q of the 34 groups, all four
   temperatures together, weighted by the uncertainty of f, with f_0, n, t~_c
   and T_s free: T_s = 0.251 +/- 0.006 K. Each of the four higher Q bins,
   fitted the same way on its own, gives T_s between 0.251 and 0.262 K
   (Supplementary Fig. 11). These values are a check and are not averaged into
   the quoted T_s.
5. **Low-Q intensity, Eqs. 5 and 6** (same script; Fig. 4). Ibar_lowQ is the
   mean of the absolute, background-subtracted I(Q) of a group over
   0.004-0.008 A^-1. Eq. 5 is fitted to ln Ibar_lowQ of all 38 groups,
   unweighted, with T_s held at the value of step 4, so the fit tests whether
   the temperature scaling of the arrest also describes the assembly. The line
   of Fig. 4b is Eq. 6 with the parameters of steps 4 and 5; it is not fitted.
6. **Enthalpy barrier, Eq. 10** (same script; Fig. 5). dH = R T^2/T_s at the
   mean temperature, 301.5 K, gives 3.01 +/- 0.07 MJ/mol. The gray band of
   Fig. 5 is wider than this uncertainty: it spans the T_s of the five Q bins
   of step 4 with their uncertainties, 2.8-3.1 MJ/mol.

**Fits and uncertainties.** Every fit is a least-squares fit with
`scipy.optimize.curve_fit` and `absolute_sigma=False`, so each quoted
uncertainty is one standard deviation from the covariance matrix multiplied by
the reduced chi^2 of the fit. Uncertainties are propagated along one chain:
g2 -> f -> T_s -> dH. Not propagated: the uncertainty of beta (0.3%) into the
fits of g2, and the uncertainty of T_s into the fit of step 5. I(Q) and
Ibar_lowQ have no error bars.

## Which code makes which figure

The figure files are named for what they show and carry no figure number, so
a figure keeps its file name when the figures are renumbered. The table below
is the map from each printed figure to its file; update it whenever a figure
is added, removed or moved.
`make figures` runs every script below from the committed data. `make papers`
then finds each PDF where its script wrote it, because the Makefile puts those
directories on `TEXINPUTS`.

| Printed figure | File | Made by | Reads |
|---|---|---|---|
| Fig. 1 | `manuscript/figures/Setup.pdf` | not generated: the approved illustrator schematic | -- |
| Fig. 2 | `analysis/SAXPCS_8id/Figure_Isothermal_SAXPCS.pdf` | `analysis/SAXPCS_8id/temperature_series_2021-3.py` | `data_2021-3/` |
| Fig. 3 | `analysis/SAXPCS_8id/Figure_Arrest_vs_Temperature.pdf` | `analysis/SAXPCS_8id/arrest_vs_temperature.py` | `data_2021-3/` |
| Fig. 4 | `analysis/SAXPCS_8id/Figure_Shared_Temperature_Scaling.pdf` | `arrest_vs_temperature.py` | `data_2021-3/` |
| Fig. 5 | `analysis/SAXPCS_8id/Figure_Enthalpy_Barrier.pdf` | `arrest_vs_temperature.py` | `data_2021-3/` |
| Supplementary Fig. 1 | panel a typeset in `si.tex`; panel b `manuscript/figures/Figure_SDS_PAGE.png` | not generated: primer and template sequences, and a gel photograph | -- |
| Supplementary Fig. 2 | `analysis/SAXPCS_8id/Figure_Half_Exposure.pdf` | `analysis/SAXPCS_8id/g2_halves_2021-3.py` | the 28.50 °C groups in `data_2021-3/`, with their `FirstHalf_` and `LastHalf_` files |
| Supplementary Fig. 3 | `analysis/Rad_Dam_Check/Figure_Flux_Control.pdf` | `analysis/Rad_Dam_Check/g2_SAXPCS_Rad_Cali.py` | `Rad_Dam_Check/cluster_results/`, `Pind_calibration.csv` |
| Supplementary Fig. 4 | `analysis/SAXPCS_8id/Figure_Contrast.pdf` | `analysis/SAXPCS_8id/contrast_2021-3.py` | the static standard in `data_2021-3/` |
| Supplementary Fig. 5 | `analysis/SAXPCS_8id/Figure_Calibration.pdf` | `analysis/SAXPCS_8id/calibration_figure.py` | constants in `abs_xsec.py`; no data file |
| Supplementary Figs. 6-9 | `analysis/SAXPCS_8id/Figure_Temperature_2800.pdf` to `Figure_Temperature_2875.pdf`, one per temperature | `temperature_series_2021-3.py` | `data_2021-3/` |
| Supplementary Fig. 10 | `analysis/SAXPCS_8id/Figure_Fast_Mode.pdf` | `temperature_series_2021-3.py` | `data_2021-3/` |
| Supplementary Fig. 11 | `analysis/SAXPCS_8id/Figure_Collapse_AllQ.pdf` | `arrest_vs_temperature.py` | `data_2021-3/` |

Fig. 2 is the top row of Supplementary Fig. 8: the same 28.50 °C fits, drawn
twice by one script.

Some numbers in the text come from scripts that print them rather than draw:

| Script | Prints | Run by |
|---|---|---|
| `analysis/SAXPCS_8id/temperature_series_2021-3.py` | the numbers quoted with Fig. 2, in the Methods and in Supplementary Note 3 | `make figures` |
| `analysis/SAXPCS_8id/arrest_vs_temperature.py` | T_s and the master curves, the half-arrest times, the enthalpy barrier and its comparison with published calorimetry (Supplementary Note 5, Supplementary Table 1) | `make figures` |
| `analysis/SAXPCS_8id/contrast_2021-3.py` | the speckle contrast and its uncertainty (Supplementary Note 2.3) | `make figures` |
| `analysis/Rad_Dam_Check/g2_SAXPCS_Rad_Cali.py` | the fluxes and ratios quoted with Supplementary Fig. 3 | `make figures` |
| `analysis/Rad_Dam_Check/Flux_Cal.py` | the raw flux for the recorded PIN-diode reading | by hand |

## Code structure

```
.
├── Makefile              the whole build: figures, the three PDFs, make check
├── README.md             this file
├── analysis/
│   ├── README.md         the reason for each analysis choice; how the committed data were produced
│   ├── environment.yml   the conda environment env-2021-LLDP, matplotlib pinned
│   ├── common/
│   │   ├── figure_style.py  house figure style: column widths, 8 pt Arial, line widths, save_fig()
│   │   └── utils.py      the first outlier cut and the group average, used by the reduction
│   ├── SAXPCS_8id/       the 2021-3 temperature series
│   │   ├── data_2021-3/                  committed reduced data (146 MB): 85 averaged NeXus files,
│   │   │                                 trace_2021-3.csv with one row per acquisition, and 14
│   │   │                                 FirstHalf_ and LastHalf_ files (Supplementary Fig. 2)
│   │   ├── temperature_series_2021-3.py  figure script: Fig. 2, Supplementary Figs. 6-10
│   │   ├── arrest_vs_temperature.py      figure script: Figs. 3 to 5, Supplementary Fig. 11
│   │   ├── calibration_figure.py         figure script: Supplementary Fig. 5
│   │   ├── contrast_2021-3.py            figure script: Supplementary Fig. 4, the speckle contrast
│   │   ├── g2_halves_2021-3.py           figure script: Supplementary Fig. 2, I(Q) and g2 from
│   │   │                                 each half of the acquisitions
│   │   ├── xpcs_fit.py       shared: Equation 2, the seeded fit, beta from the static standard,
│   │   │                     the straight-line fit
│   │   ├── series_2021_3.py  shared: the t_w origin and the absolute, background-subtracted I(Q)
│   │   ├── nexus_read.py     shared: readers for the averaged NeXus files
│   │   ├── abs_xsec.py       shared: the ion-chamber calibration to absolute intensity (mm^-1)
│   │   ├── reduce_babnigg202110.py, average_ranges.py, nexus_convert_babnigg202110.py,
│   │   │   restore_dx_metadata_2021-3.py, make_qmap_babnigg202110.py,
│   │   │   sweep_stuck_pixels_2021-3.py, run_ and stop_babnigg202110_correlations.sh,
│   │   │   run_empties_correlations_2021-3.sh, run_halves_correlations_2021-3.sh,
│   │   │   reduce_halves_2021-3.py
│   │   │                     beamline-side code that produced data_2021-3/, never run by make
│   │   ├── *_manifest.csv, nexus_manual.txt   records of the NeXus conversion
│   │   └── Figure_*.pdf      the generated figures
│   └── Rad_Dam_Check/        the flux-dependence control; see its README.md
│       ├── g2_SAXPCS_Rad_Cali.py   figure script: Supplementary Fig. 3
│       ├── Flux_Cal.py             PIN-diode current to photon flux
│       ├── Pind_calibration.csv, PINdiode_Calibration_DP00429_2024-02-01.pdf
│       └── cluster_results/        the four committed result files, E0171-E0174
├── manuscript/           LaTeX sources and compiled PDFs; see manuscript/README.md
│   ├── main.tex, si.tex
│   ├── reference.bib
│   ├── figures/          artwork that is not generated: Setup.pdf (Fig. 1),
│   │                     Figure_SDS_PAGE.png (Supplementary Fig. 1b), anl.png (letterhead logo);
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
reference: the average of the first 20 acquisitions of its heating ramp.
The files named `FirstHalf_` and `LastHalf_` are the seven 28.50 °C groups at
the target temperature, correlated from the first and from the last 50,000
frames of every acquisition (Supplementary Note 2.2).

Each figure script is a plain top-to-bottom program, written to be read with
basic Python. It reads and writes next to itself and runs from any directory.

Kept locally and gitignored: `reference/`, the PDFs of cited papers.
`.loglogin` and `analysis/.loglogin` are beamline login logs carried over from
the acquisition account; nothing here uses them.

## Reproducibility

The reduced data every figure is drawn from are committed:
`analysis/SAXPCS_8id/data_2021-3/` and `analysis/Rad_Dam_Check/cluster_results/`.
**`make figures` and `make papers` therefore run from a clone of this
repository alone** -- no beamline account, no network, no raw data.

The Makefile runs every script with one BLAS thread and `MKL_CBWR=COMPATIBLE`.
Some groups sit in flat minima of the two-mode fit, and without those settings
their f, reduced chi^2 and D0 move in the third digit from one run to the next;
T_s and the half-arrest times do not move. Run a script by hand with the same
environment variables to get the same numbers.

The beamline-side scripts (NeXus conversion, q-map, correlation, reduction)
document how `data_2021-3/` was produced from the raw frames. They read
`/gdata` at the beamline, need packages beyond `environment.yml`
(`nexus_xpcs_aps`, the pySimpleMask source, `boost_corr`), and `make` never
runs them. `analysis/README.md` describes each step and lists the data paths.

No data file is modified by producing a figure: the figure and number scripts
open every data file read-only. Nothing is rescaled between the calibration and
the plot. Lengths are in millimetres, so every absolute intensity axis is in
**mm⁻¹**, ten times smaller than the cm⁻¹ the literature more often quotes.
