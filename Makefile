# Build everything for the ELP gelation paper: figures from data, then PDFs.
#
#   make env        create the conda environment (once)
#   make figures    regenerate every data-derived figure in analysis/
#   make papers     compile main.pdf and si.pdf into manuscript/build/
#   make submission package standalone LaTeX sources with embedded references
#   make all        figures + papers
#   make check      report undefined citations / references / missing figures
#   make robustness recompute the robustness numbers of the Supplementary Notes (no figure)
#   make clean      remove LaTeX aux files (keeps the PDFs)
#
# Figure 1 (Setup.pdf) is the approved illustrator schematic and is NOT
# generated here. Every other figure is produced from the experimental data by
# the scripts under analysis/, and is named exactly as main.tex / si.tex
# reference it -- only the directory differs, which TEXINPUTS below resolves.

SHELL := /bin/bash
ROOT  := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))

MS    := $(ROOT)/manuscript
ANA   := $(ROOT)/analysis
BUILD := $(MS)/build

CONDA_ENV := env-2021-LLDP
PY        := conda run --no-capture-output -n $(CONDA_ENV) python

# Vendored TeX files, so the build needs no root install: naturemag.bst (the
# bibliography style of main.tex and si.tex; missing from older TeX Live
# installs such as Kouga's 2020) and captdef.sty.
export TEXMFHOME := $(MS)/texmf
# Bare figure names in the .tex resolve through here; that is what lets the
# manuscript keep short names while the files live under analysis/.
# kpathsea separates search paths with ';' on Windows, where every absolute
# path ("C:/...") already contains a ':'.  With ':' there, TeX Live on Windows
# reads the list as one broken path and cannot even find article.cls.
PATHSEP := $(if $(filter Windows_NT,$(OS)),;,:)
export TEXINPUTS := .$(PATHSEP)$(MS)/figures$(PATHSEP)$(ANA)/SAXPCS_8id$(PATHSEP)$(ANA)/Rad_Dam_Check$(PATHSEP)
export BIBINPUTS := .$(PATHSEP)$(MS)$(PATHSEP)$(BUILD)$(PATHSEP)
export MPLBACKEND := Agg
# Repeatable fits.  Some groups sit in flat minima of the two-mode fit, and a
# multithreaded or alignment-dependent BLAS moves their f, chi^2 and D0 in the
# third digit from one run to the next.  One thread and MKL's conditional
# numerical reproducibility make every run of a script return the same numbers
# on a given machine (MKL is what conda-forge resolves on Windows).
export OMP_NUM_THREADS := 1
export MKL_NUM_THREADS := 1
export OPENBLAS_NUM_THREADS := 1
export MKL_CBWR := COMPATIBLE

# --- data-derived figures: script -> outputs --------------------------------
# The file names keep an earlier numbering; the printed numbers come from the
# labels in main.tex and si.tex.  Figure3_* is Fig. 2, Figure4_* Fig. 3,
# Figure5_* Fig. 4, Figure6_* Fig. 5, FigureS6 Fig. S2, FigureS2 Fig. S3, FigureS3 Fig. S4,
# FigureS7-S10 Figs. S5-S8, FigureS12 Fig. S9, FigureS11 Fig. S10 and FigureS13 Fig. S11.
F_CALIB   := $(ANA)/SAXPCS_8id/FigureS2_Calibration.pdf
F_CONTRAST := $(ANA)/SAXPCS_8id/FigureS3_Contrast.pdf
F_RAD     := $(ANA)/Rad_Dam_Check/FigureS6_Flux_Control.pdf
F_TSERIES := $(ANA)/SAXPCS_8id/Figure3_Isothermal_SAXPCS.pdf \
             $(ANA)/SAXPCS_8id/FigureS7_Temperature_2800.pdf \
             $(ANA)/SAXPCS_8id/FigureS8_Temperature_2825.pdf \
             $(ANA)/SAXPCS_8id/FigureS9_Temperature_2850.pdf \
             $(ANA)/SAXPCS_8id/FigureS10_Temperature_2875.pdf \
             $(ANA)/SAXPCS_8id/FigureS12_Fast_Mode.pdf
F_ARREST  := $(ANA)/SAXPCS_8id/Figure4_Arrest_vs_Temperature.pdf \
             $(ANA)/SAXPCS_8id/Figure5_Shared_Temperature_Scaling.pdf \
             $(ANA)/SAXPCS_8id/Figure6_Enthalpy_Barrier.pdf \
             $(ANA)/SAXPCS_8id/FigureS11_Collapse_AllQ.pdf \
             $(ANA)/SAXPCS_8id/FigureS13_Half_Arrest_Ramp.pdf

FIGURES :=$(F_CALIB) $(F_CONTRAST) $(F_RAD) $(F_TSERIES) $(F_ARREST)

RAD_DATA  := $(wildcard $(ANA)/Rad_Dam_Check/cluster_results/*.hdf)
TSERIES_DATA := $(wildcard $(ANA)/SAXPCS_8id/data_2021-3/*.hdf) \
                $(ANA)/SAXPCS_8id/data_2021-3/trace_2021-3.csv
COMMON    := $(ANA)/common/figure_style.py
XFIT      := $(ANA)/SAXPCS_8id/xpcs_fit.py
# nexus_read.py is imported by both temperature-series scripts, so a change to
# it has to rebuild their figures; without it here they would go quietly stale.
NEXUS     := $(ANA)/SAXPCS_8id/nexus_read.py
# The 2021-3 waiting-time origin (group midpoints) and background subtraction, shared by both
# temperature-series scripts.
SERIES    := $(ANA)/SAXPCS_8id/series_2021_3.py

.PHONY: all figures papers submission main si cover check robustness clean distclean env

all: figures papers

# --- environment ------------------------------------------------------------
env:
	conda env create -f $(ANA)/environment.yml

# --- figures ----------------------------------------------------------------
figures: $(FIGURES)
	@echo "all figures up to date"

# one script, six figures: Fig. 2 and Figs. S5-S9

$(F_TSERIES) &: $(ANA)/SAXPCS_8id/temperature_series_2021-3.py $(ANA)/SAXPCS_8id/abs_xsec.py \
                $(TSERIES_DATA) $(COMMON) $(XFIT) $(NEXUS) $(SERIES)
	cd $(ANA)/SAXPCS_8id && $(PY) temperature_series_2021-3.py

# Figs. 3 to 5 and Figs. S10 and S11, from the four isothermal experiments
$(F_ARREST) &: $(ANA)/SAXPCS_8id/arrest_vs_temperature.py $(ANA)/SAXPCS_8id/abs_xsec.py \
             $(TSERIES_DATA) $(COMMON) $(XFIT) $(NEXUS) $(SERIES)
	cd $(ANA)/SAXPCS_8id && $(PY) arrest_vs_temperature.py

# Reads no data: every point is a constant of abs_xsec.py.  See its docstring.
# abs_xsec.py fits the calibration line with fit_line() of xpcs_fit.py.
$(F_CALIB): $(ANA)/SAXPCS_8id/calibration_figure.py $(ANA)/SAXPCS_8id/abs_xsec.py $(XFIT) $(NEXUS) $(COMMON)
	cd $(ANA)/SAXPCS_8id && $(PY) calibration_figure.py

# The speckle contrast of the static standard, with its uncertainty (Fig. S4)
$(F_CONTRAST): $(ANA)/SAXPCS_8id/contrast_2021-3.py $(XFIT) $(NEXUS) $(COMMON) \
               $(ANA)/SAXPCS_8id/data_2021-3/Average_B0005_12IDB_Standard_006C_att00_Rq0_00001_00100_results.hdf
	cd $(ANA)/SAXPCS_8id && $(PY) contrast_2021-3.py

$(F_RAD): $(ANA)/Rad_Dam_Check/g2_SAXPCS_Rad_Cali.py $(ANA)/Rad_Dam_Check/Pind_calibration.csv $(RAD_DATA) $(COMMON)
	cd $(ANA)/Rad_Dam_Check && $(PY) g2_SAXPCS_Rad_Cali.py

# --- documents --------------------------------------------------------------
# bibtex runs only when the .aux actually declares a bibliography, so a
# document without one does not fail the build.  The test is a fixed
# string (grep -F): GNU grep 3.0, shipped with Git for Windows, never matches
# the regex '\\bibdata', which silently skipped bibtex on the laptop.
# Everything LaTeX produces -- aux files and the finished PDFs alike -- lands in
# build/.  Source (.tex, .bib, figures/, texmf/) stays outside it, because
# `make distclean` deletes build/ wholesale.
define compile
	@mkdir -p $(BUILD)
	@cd $(MS) && pdflatex -interaction=nonstopmode -halt-on-error \
	    -file-line-error -output-directory=build $(1).tex >/dev/null
	@cd $(MS) && if grep -qF '\bibdata' build/$(1).aux 2>/dev/null; then \
	    bibtex build/$(1) >/dev/null; \
	    pdflatex -interaction=nonstopmode -halt-on-error \
	        -file-line-error -output-directory=build $(1).tex >/dev/null; \
	fi
	@cd $(MS) && pdflatex -interaction=nonstopmode -halt-on-error \
	    -file-line-error -output-directory=build $(1).tex >/dev/null
	@echo "  -> manuscript/build/$(1).pdf ($$(pdfinfo $(BUILD)/$(1).pdf | awk '/^Pages/{print $$2}') pages)"
endef

# The xr package makes each document read the other's .aux for cross-document figure
# numbers, so on a clean tree the pair has to be run si -> main -> si before
# both directions resolve.  `make main` / `make si` alone stay available for
# iterating on one document; `make check` reports anything still unresolved.
#
# cover_letter.tex is a local file that is not part of the repository.  When it
# is present, `make papers` compiles it too; a clone without it builds the two
# documents and nothing else.
COVER := $(wildcard $(MS)/cover_letter.tex)

papers: $(FIGURES) $(MS)/main.tex $(MS)/si.tex $(MS)/reference.bib $(COVER)
	$(call compile,si)
	$(call compile,main)
	$(call compile,si)
ifneq ($(COVER),)
	$(call compile,cover_letter)
endif

submission: papers
	$(PY) "$(ROOT)/tools/package_submission.py"

main: $(FIGURES) $(MS)/main.tex $(MS)/reference.bib
	$(call compile,main)

si: $(FIGURES) $(MS)/si.tex $(MS)/reference.bib
	$(call compile,si)

cover: $(MS)/cover_letter.tex $(MS)/cover_letter_header.tex
	$(call compile,cover_letter)

# --- verification -----------------------------------------------------------
# NB: LaTeX writes  Reference `key' on page N undefined on input line M.
# The "undefined" does NOT follow the closing quote directly, so the pattern
# has to allow the page clause in between.  An earlier version anchored on
# "' undefined" and therefore matched nothing, reporting every build clean.
check:
	@echo "== undefined citations / references =="
	@grep -hoE "(Citation|Reference) \`[^']+'.*undefined" \
	    $(BUILD)/main.log $(BUILD)/si.log 2>/dev/null | sort -u || true
	@echo "== bibtex database/entry problems =="
	@grep -hE "couldn't open|I didn't find a database entry" \
	    $(BUILD)/*.blg 2>/dev/null | sort -u | head -20 || true
	@echo "== missing figures =="
	@grep -hE "No file|not found" $(BUILD)/*.log 2>/dev/null | grep -iE '\.pdf|\.png' || true
	@echo "== done (no lines under a heading means clean) =="

# --- the robustness check of Supplementary Notes 3.4 and 4.3 -----------------
# Numbers only; this one draws nothing, so it is a prerequisite of nothing and
# `make all` does not run it.  It refits all 34 groups five ways (listed in its
# docstring) and takes about six minutes.  Run it when those Supplementary
# Notes are rewritten or the 2021-3 data are reprocessed, and paste its output
# into them.
robustness:
	cd $(ANA)/SAXPCS_8id && $(PY) general_model_check.py

# --- cleaning ---------------------------------------------------------------
clean:
	rm -f $(BUILD)/*.aux $(BUILD)/*.log $(BUILD)/*.out $(BUILD)/*.bbl \
	      $(BUILD)/*.blg $(BUILD)/*.toc $(BUILD)/*.spl $(BUILD)/*.fls

# NB: removes the compiled PDFs too.  They are regenerable by `make papers`.
distclean:
	rm -rf $(BUILD)
