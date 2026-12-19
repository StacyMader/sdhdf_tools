# INSPECTA documents

| Document | Source | Build (in the folder) |
|---|---|---|
| `spectral_line_examples/sdhdf_spectral_line_examples.pdf`: SDHDF spectral line processing (v2) | `spectral_line_examples/sdhdf_spectral_line_examples.tex` (+ `figures/`, `scripts/`) | `latexmk -pdf sdhdf_spectral_line_examples.tex` |
| `developer_guide/inspecta_guide.pdf`: guide for developers (v2) | `developer_guide/inspecta_guide.tex` (+ `commands.tex`) | `pdflatex inspecta_guide.tex` (twice) |

- `commands.tex` (the command reference) is generated from the tools' `-h` output:
  `python3 make_command_reference.py` in `developer_guide/`. Edit the tools' help, not this file.
- The listings and figures of the spectral-line document come from `scripts/ex*.sh` and
  `scripts/make_figures.py` (see "Reproducing this document" at its end).

The overview, tutorial and earlier developer guide (April 2025) are in `../../docs/`.
