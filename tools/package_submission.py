"""Bundle the journal LaTeX sources using the bibliographies and labels from make papers."""

from pathlib import Path
import re
from zipfile import ZIP_DEFLATED, ZipFile


ROOT = Path(__file__).resolve().parents[1]
MS = ROOT / "manuscript"
BUILD = MS / "build"
FIGURE_DIRS = [MS / "figures", ROOT / "analysis/SAXPCS_8id", ROOT / "analysis/Rad_Dam_Check"]


def upload_source(name, companion, prefix):
    source = (MS / f"{name}.tex").read_text(encoding="utf-8")
    source = re.sub(r"(?m)^\s*%[^\n]*\n", "\n", source)
    bibliography = (BUILD / f"{name}.bbl").read_text(encoding="utf-8")
    source = source.replace("\\bibliographystyle{naturemag}\n\\bibliography{reference}", bibliography)
    if "\\begin{thebibliography}" not in source:
        raise ValueError(f"Missing embedded references in {name}")

    # Each uploaded document must compile even if the other is supplied only as a PDF.
    aux = (BUILD / f"{companion}.aux").read_text(encoding="utf-8")
    labels = dict(re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", aux))
    source = source.replace(f"\\externaldocument[{prefix}-]{{build/{companion}}}", "")
    return re.sub(r"\\ref\*\{" + prefix + r"-([^}]+)\}", lambda match: labels[match[1]], source)


def main():
    destination = BUILD / "nature-communications-sources.zip"
    temporary = destination.with_suffix(".tmp")
    with ZipFile(temporary, "w", compression=ZIP_DEFLATED) as bundle:
        figures = set()
        for name, companion, prefix in [("main", "si", "SI"), ("si", "main", "MT")]:
            source = upload_source(name, companion, prefix)
            bundle.writestr(f"{name}.tex", source.encode("utf-8"))
            figures.update(re.findall(r"\\(?:includegraphics(?:\[[^\]]*\])?|paperfig|acsfig)\{([^{}#]+\.(?:pdf|png))\}", source))
        for filename in sorted(figures):
            paths = [directory / filename for directory in FIGURE_DIRS if (directory / filename).is_file()]
            if len(paths) != 1:
                raise ValueError(f"Expected one figure named {filename}, found {paths}")
            bundle.write(paths[0], f"figures/{filename}")
    temporary.replace(destination)
    print(destination)


if __name__ == "__main__":
    main()
