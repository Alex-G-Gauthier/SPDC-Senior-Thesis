# Diagnosing a Null Result in Type-I SPDC in β-BBO

Senior thesis, Department of Physics, California State University, San Bernardino (2026).
Authors: Alex G. Gauthier and Matthew Lua.

We built a Type-I spontaneous parametric down-conversion (SPDC) source with a diode pumped
β-barium borate crystal and searched for signal–idler coincidences with two single photon
counting modules and an oscilloscope. No pairs were detected, the thesis sets upper limits and
diagnoses why. The full text is in [`Senior_Thesis.pdf`](Senior_Thesis.pdf).

## Contents

| Folder | Contents |
|---|---|
| `Senior_Thesis.pdf` | Senior Thesis Lab Report Paper |
| `thesis/` | LaTeX source (REVTeX 4.2). Compile `main.tex` with pdfLaTeX + BibTeX, or upload the folder to Overleaf |
| `thesis/figures/python/` | One Python script per figure, plus `make_all.py` to rebuild them all |
| `thesis/figures/python/data/` | CSV data  |
| `acquisition/` | `spdc_capture.py`: Controlled the Keysight DSO6104A over USB (PyVISA) and saves one record per trigger with `analyze_g2.py`: quick second order cross-correlation function check |
| `analysis/` | Detector pulse and statistics from the raw records (`extract_pulses.py`, `stats_*.py`, `wave_analysis.py`) and their JSON results |

The raw oscilloscope records (about 4 GB) are not included, available from the authors on request.

## Rebuilding The Figures

```
cd thesis/figures/python
pip install numpy scipy matplotlib
python make_all.py
```
Figures use LaTeX for text (`text.usetex`) a TeX installation with `cm-super` is needed.

## Acknowledgment of AI Assistance

The automized data acquisition and figure scripts were written with the assistance of
Claude Opus 5.5 (Anthropic). The authors directed this work and checked the analysis and
figures against the data.
