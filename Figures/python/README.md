# Editing the figures

Every figure in the paper is drawn by one Python script in this folder, and each writes a
PDF (used by LaTeX) and an SVG (for Inkscape touch-ups) into `figures/`.

| Figure | Script | Data |
|---|---|---|
| 1 Setup schematic | `fig_setup.py` | positions in `LAYOUT` |
| 2 Energy diagram + momentum | `fig_spdc_physics.py` | none |
| 3 Cone-measurement sketch | `fig_cone_geometry.py` | none |
| 4 Pump spectrum | `fig_pump_spectrum.py` | `data/pump_spectrum_grating*.csv` |
| 5 Filter acceptance (calculated) | `fig_filter.py` | `bbo.py` → `data/filter_acceptance.csv` |
| 6 Detection chain | `fig_detector.py` | `data/results_waveforms.csv`, `data/results_autocorr.csv` |
| 7 Singles by condition, every run | `fig_origin.py` | `data/results_singles_by_run.csv` |
| 8 Cross-correlation, all data sets | `fig_crosscorr.py` | `data/results_crosscorr_full.csv`, `data/results_crosscorr.csv` |

The `results_*.csv` files were exported from the pulse cache in `Senior_Thesis/Data_Type1_BBO/analysis/cache`
by `export_results_data.py` and `export_more.py`; rerun it only if that cache changes.

## Quick start
```bash
pip install numpy scipy matplotlib
cd figures/python
python3 make_all.py          # or run any single fig_*.py
```
LaTeX-quality labels need a TeX installation. If you do not have one, set `USE_TEX = False`
in `thesis_style.py`; the figures still build with a close-looking font.

## Where to change things
- **Colors, font sizes, line widths, figure width:** `thesis_style.py` (applies to every figure).
- **Move or relabel a component in the schematic:** edit its entry in `LAYOUT` in `fig_setup.py`.
- **BBO model (cut angle, Sellmeier equations):** `bbo.py`.
- **New data:** drop a CSV in `data/` and point the script at it.

Send the edited `.py` file back and it can be dropped straight into the project.
