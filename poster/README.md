# ISEF poster figures

The poster itself is a design in Aditya's Blob Space ("DentiFlow ISEF poster", one 48 × 36 inch board). This folder holds the figures on it and the scripts that draw them from the repository's results.

* `make_figs.py` draws the figures updated on 18 December 2026 (crown-tip fix, extra seeds, round 4): `platelet_bars_1218.png` (Fig. 1), `crush_1218.png` (Fig. 3), `strength_vs_platelets_1218.png` (Fig. 4), `mesh_1218.png` (Fig. 5), `tolerance_1218.png` (Fig. 7), `strut_profiles_1218.png`, and the cross-section grid of all 13 strut designs tested, `strut_gallery_poster.png` (poster, 4 columns) and `strut_gallery.png` (slides, 7 columns), from `gallery_poster()` and `gallery_slides()`. Run `python3 poster/make_figs.py` (matplotlib, pandas, scipy, trimesh, shapely; fonts in `fonts/`, Source Sans 3, SIL Open Font License).
* `make_figs_17dec.py` drew the figures that did not change: `maps2.png` (Fig. 2, wall shear maps of bare and R2; it reads per-face CSVs from `cfd/results/3_lad_waveform/platelet_comparison_medium_lad/`), `forest_final.png` (Fig. 6, sensitivity) and `stent_hero.png` (title image). It was written for a 17 December checkout at `/workspace/stent` and reads some inputs from the run branches with `git show`; its paths need editing to run again.

Every number on the poster is in the results READMEs; the matching poster and slide exports are in `presentation/`; the deck in `deck/` still shows 4 December numbers.
