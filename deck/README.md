# Results deck

> Superseded: the current talk and poster (18 December results) are in `../presentation/`.

`DentiFlow_results_deck.pptx` (and its PDF export) presents the medium-mesh results with the real LAD waveform (all seven strut designs, five platelet runs each) and the strength test of one stent crown for every design. Every chart is a native PowerPoint chart with its numbers embedded (right-click a chart, then Edit Data). `DentiFlow_deck_figure_data.xlsx` has the same numbers, one sheet per chart.

## Rebuilding

1. Build the strut STL files once: `cd cfd && python3 run.py --geometry-only --only bare,F1_rounded,F2_faired,H1_hybrid,R2_big_round,H2_round_bigfillet,T2_long_taper`.
2. Draw the pictures: `python deck/make_figures.py` (add `--geometry-dir` if the STL files are elsewhere).
3. Draw the strength pictures: `python deck/make_strength_figures.py` (reads `cfd/strength/runs/`).
4. Build the deck: `python deck/build_deck.py`. It stops if any headline number no longer matches the result tables.
5. Export the PDF with PowerPoint on a Mac: `deck/export_pdf.sh`.

`figures/mesh_cross_section.png` and `figures/mesh_flow_longitudinal.png` were rendered from the bare stent's OpenFOAM case (peak flow, t = 1.485 s) on its cloud machine with pyvista, since the raw fields are not kept in the repo. All other pictures come from files in `cfd/`.

Python packages: python-pptx, openpyxl, lxml, pandas, numpy, matplotlib, pillow, trimesh, manifold3d, shapely, gmsh (only imported by make_strength_figures.py for the crown geometry helpers).
