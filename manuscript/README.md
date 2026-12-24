# Manuscript sources

LaTeX sources for the manuscript and its Supplementary Information. Build
everything from the repository root:

```
make papers     # -> build/main.pdf, build/si.pdf
make check      # report undefined citations/references or missing figures
```

| Source | Class | Output |
|---|---|---|
| `main.tex` | `article` + `natbib` (superscript), `naturemag` bibliography style | `build/main.pdf` |
| `si.tex` | `article` + `natbib` (superscript) + `titlesec`, `naturemag` bibliography style | `build/si.pdf`, the Supplementary Information |

Everything LaTeX produces goes to `build/`: the finished PDFs, which are kept
in git so collaborators can read them without a TeX installation, and the aux
files, which `manuscript/.gitignore` excludes. Source -- the `.tex` files,
`reference.bib`, `figures/` and the vendored `texmf/` tree -- stays outside
`build/`, because `make distclean` deletes that directory wholesale.

## Where the figures come from

The `.tex` files use short figure names, and the build puts the data-derived
figure directories on `TEXINPUTS`, so those names resolve even though the files
live under `analysis/`:

| Figure name in `.tex` | Actual location |
|---|---|
| `Setup.pdf` (Fig. 1), `Figure_SDS_PAGE.png` | `manuscript/figures/` |
| `Figure_Isothermal_SAXPCS.pdf`, `Figure_Arrest_vs_Temperature.pdf`, `Figure_Shared_Temperature_Scaling.pdf`, `Figure_Enthalpy_Barrier.pdf`, `Figure_Half_Exposure.pdf`, `Figure_Contrast.pdf`, `Figure_Calibration.pdf`, `Figure_Temperature_*.pdf` (one per temperature), `Figure_Fast_Mode.pdf`, `Figure_Collapse_AllQ.pdf` | `analysis/SAXPCS_8id/` |
| `Figure_Flux_Control.pdf` | `analysis/Rad_Dam_Check/` |

The file names carry no figure number; the table in the root `README.md` maps
each printed figure to its file. Figure 1 is the approved illustrator schematic; every other `.pdf`
figure is regenerated from the experimental data by `make figures`.

## Referring to figures

No figure number is ever typed by hand. Each figure carries a label, and the
text cites it through `\ref`, appending any panel letter literally. `main.tex`
uses the forms `Fig.~\ref{fig:xpcs}c` and `Eq.~\ref{eq:twomode}`;
`si.tex` writes `Supplementary Fig.~\ref{...}` and `Supplementary Note~\ref{sec:...}`
for its own items, and its section headings print as "Supplementary Note N".
The two documents cite each other's figures,
so each loads `xr` and imports the other under a prefix:
`\externaldocument[SI-]{build/si}` in `main.tex` and
`\externaldocument[MT-]{build/main}` in `si.tex`. A reference across documents
therefore reads `Supplementary Fig.~\ref*{SI-fig:collapse}` or
`Supplementary Note~\ref*{SI-sec:ea}` in the main text, or
`Fig.~\ref*{MT-fig:xpcs}a` in the SI. The starred `\ref*` prints the number
without a hyperlink: the target lives in the other PDF, so a link would point
nowhere, and pdfTeX warns about each one.
Because each document then depends on the other's `.aux`, `make papers` runs
si -> main -> si; `make check` reports anything left unresolved.

## TeX dependencies

`texmf/` vendors what a standard TeX Live may lack, and the Makefile exposes it
as `TEXMFHOME`, so the build needs no root install: `naturemag.bst` (from the
CTAN `nature` package, LPPL; Kouga's TeX Live 2020 does not have it) and
`captdef.sty`. Both documents use BibTeX and need
three `pdflatex` passes around one `bibtex` pass.

Run `make submission` from the repository root to create `manuscript/build/manuscript-sources.zip`. It contains standalone copies of both LaTeX sources with embedded references and their figure files. Edit the working sources and rebuild the archive after changes.
