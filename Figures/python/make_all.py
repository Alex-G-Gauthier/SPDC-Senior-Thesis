"""Rebuild every figure:  python3 make_all.py
(export_results_data.py only needs to be rerun if the raw analysis cache changes.)"""
import runpy
for f in ("fig_setup.py", "fig_spdc_physics.py", "fig_filter.py", "fig_cone_geometry.py",
          "fig_pump_spectrum.py", "fig_detector.py", "fig_origin.py", "fig_crosscorr.py", "fig_coinc.py", "fig_crystal.py", "fig_photo.py"):
    print("->", f)
    runpy.run_path(f, run_name="__main__")
