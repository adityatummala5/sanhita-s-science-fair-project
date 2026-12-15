# Mesh convergence, bare and R2 (step 1C)

Run 14-15 December 2026 by Blobbert. No three-grid Grid Convergence Index (GCI) was possible within budget: this folder compares the coarse and medium meshes only.

## What happened to the fine mesh

* Fine preset (3.1 um cells at the stent, 12.5 um at the wall): bare 4.36 million cells, R2 3.98 million. A cold two-cycle run projected to about 24 h on 32 cores per design (about $75 each).
* Bare was then restarted for cycle 2 only, from the medium solution at t = 1.8 s mapped onto the fine mesh (`tools/map_to_fine.py`, nearest-cell mapping). It reached t = 1.166 s of 1.8 s after 4.8 h, projecting about 16 h for the cycle, and was stopped for budget. Mesh size and timings are in `fine_attempt.json`.
* `tools/gci.py` implements the Celik et al. 2008 procedure for unequal refinement ratios (checked against the paper's Table 1) and is ready for a fine-mesh result. The ratios here would be r21 = 1.90 and r32 = 1.22 (from cell counts); the paper asks for r above 1.3, so the coarse-medium step is on the small side.

## Coarse vs medium (`coarse_vs_medium.csv`, from `tools/mesh_compare.py`)

| Quantity | bare: coarse to medium | R2: coarse to medium | R2 vs bare, coarse | R2 vs bare, medium |
|---|---|---|---|---|
| Wall TAWSS (time-averaged wall shear stress) | 0.600 to 0.638 Pa (+6.3%) | 0.634 to 0.668 Pa (+5.4%) | +5.6% | +4.7% |
| Slow-flow area, wall + strut | 3.40 to 3.37 mm2 (-1.1%) | 2.83 to 2.78 mm2 (-1.9%) | -16.8% | -17.5% |
| Wall area below 0.4 Pa | 23.6 to 23.0% (-2.3%) | 19.9 to 19.1% (-4.2%) | -15.3% | -17.0% |
| Adhered platelets (3 coarse, 10 medium seeds) | 18,904 ± 180 to 15,755 ± 409 (-16.7%) | 15,371 ± 995 to 12,318 ± 275 (-19.9%) | -18.7% (p = 0.02) | -21.8% (p < 0.001) |

Cells: bare 349,000 coarse, 635,000 medium; R2 330,000 and 599,000.

* Flow quantities change by 1 to 6% between the two meshes; adhered platelets fall by 17 to 20%, so platelet counts are not mesh-converged in absolute terms.
* The R2 vs bare difference barely moves with the mesh: -18.7% coarse, -21.8% medium for platelets; -16.8% and -17.5% for slow-flow area.
* Two grids cannot give a formal discretization uncertainty. As a rough guide: the mesh change in absolute platelet counts (17 to 20%) is as large as the bare-R2 gap, so absolute counts should not be quoted as converged; the relative R2-vs-bare difference shifts by about 3 percentage points between meshes, far less than the 22% gap.

## Reference

Celik IB, Ghia U, Roache PJ, Freitas CJ, Coleman H, Raad PE. Procedure for estimation and reporting of uncertainty due to discretization in CFD applications. J Fluids Eng 2008;130(7):078001. https://asmedigitalcollection.asme.org/fluidsengineering/article/130/7/078001/444689/Procedure-for-Estimation-and-Reporting-of (read 14 December 2026).
