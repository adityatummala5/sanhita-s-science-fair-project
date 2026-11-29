# EVAR helical ridge (design G1) vs smooth graft

Idealised bifurcated stent-graft (Ø26 mm body, Ø13 mm limbs), half model with
a symmetry plane, laminar Carreau blood, rigid wall, Womersley inlet (generic
triphasic infrarenal waveform, mean 17.5 mL/s, peak 90, minimum −23).
Three cardiac cycles, metrics averaged over the last. Both runs: inflow
17.51 mL/s, cycle-to-cycle wall-shear change < 0.2%.

| | smooth | ridge 1.0 mm, pitch 78 mm | change |
|---|---|---|---|
| Limb TAWSS (Pa) | 0.588 | 0.595 | +1.1% |
| Limb 5th-percentile TAWSS (Pa) | 0.573 | 0.544 | −5.1% |
| Limb area TAWSS < 0.4 Pa | 0.00% | 1.01% | +1.0 pp |
| Limb OSI | 0.299 | 0.295 | −1.3% |
| Limb RRT, 95th percentile (1/Pa) | 4.57 | 5.81 | +27% |
| Bifurcation area TAWSS < 0.4 Pa | 41.1% | 41.6% | +0.5 pp |
| Limb helicity intensity h2 (m/s²) | 0.033 | 0.173 | +423% |
| Limb LNH | 0.029 | 0.073 | +155% |
| Pressure drop, cycle mean (Pa) | 18.3 | 18.8 | +2.6% |
| Displacement force, flow part (mN) | 7.72 | 7.95 | +3.0% |

## Result

The ridge does what it is supposed to do to the **flow**: it makes the limb flow
swirl about 4–5× more than in the smooth graft. It does **not** improve the **wall**:
- **Mean shear:** limb TAWSS and OSI change by about 1%, which is below any
  realistic numerical uncertainty (no mesh-independence study yet).
- **Ridge edges:** the ridge adds two thin low-shear strips, one along each
  edge. The smooth limb had no area below 0.4 Pa; the ridged limb has 1%, and
  its worst-case residence time (RRT, 95th percentile) rises 27%. Those strips
  are where clot would be expected to start.
- **Swirl:** it stays weak (LNH 0.07) and close to the wall.

The hypothesis fails decision-rule criterion 3 in `EVAR_TEXTURE_PLAN.md`
(relative low-shear area not worse than smooth). It passes criterion 5
(pressure drop and force each under +5%).

**The limb was not the problem.** The smooth limb already has almost no
low-shear area. The low-shear wall is in the main body (100% of its area below
0.4 Pa) and the bifurcation (41%). Both are upstream of the ridge and unchanged
by it.

## Caveats

- **Geometry:** one idealised geometry, one ridge design. The 39 mm pitch run
  was skipped.
- **Waveform:** generic, not digitised. Its strong reverse flow puts OSI near
  0.3 everywhere, so the "OSI > 0.1 area" endpoint saturates at 100% and cannot
  tell the designs apart.
- **Mesh:** no mesh-independence check.
- **Model:** rigid wall, Newtonian Womersley inlet profile, no platelet model.
- **Outlet:** the outlet carries a prescribed Womersley profile about 4 limb
  diameters past the ridge. The analysis region stops 25 mm after the ridge.
