# RESULTS: medium mesh with the real LAD waveform (bare, F1, F2, H1)

These runs repeat the medium-mesh faired-strut comparison (`../../2_mesh_check_generic_waveform/platelet_comparison_medium/`) with one change: the inlet uses the **real LAD flow waveform** instead of the generic coronary shape. Everything else is the same: geometry, medium mesh, Carreau blood, 2 cardiac cycles, the platelet model, and the random seed.

Run on 2026-12-02, with each design on its own 8-core cloud machine (OpenFOAM v2406 in Docker).

## The waveform

- **Source:** Chiastra et al. 2013, *J R Soc Interface* 10:20130193 (PMC3673154). This is the paper the Case A/B flow numbers in `sf27.docx` come from.
- **How it was digitised:** from the waveform inset in the paper's Figure 3, pixel by pixel, with the axes calibrated on the tick marks. The image is in `../../../config/waveform_source/chiastra2013_fig3_inset.png`.
- **Accuracy check:** the raw digitised curve has a mean of 45.1 mL/min and a peak of 84.7 mL/min. These are the paper's Case B values, so the inset is plotted at Case B scale, and the digitisation matches it to within 0.1 mL/min.
- **What was simulated:** the pipeline rescales the curve to Case A (mean 42.2, peak 79.1 mL/min). The file is `../../../config/waveform_LAD_Chiastra2013_caseA.csv`, and `config/experiment.json` points to it.
- **Applied correctly:** the inlet flow recorded in the F1 run peaks at t = 0.567 s into the cycle, with a peak/mean ratio of 1.86 (target 1.87) and a minimum/mean ratio of 0.24 (target 0.23).
- **Comparison plot:** `../../../config/waveform_source/waveform_comparison.png` shows the old and new waveforms together.

## Platelets

Platelets directly adhered to the struts. z is the counting-noise z-score vs bare, as in the earlier READMEs.

| Design | Adhered | vs bare | z | Aggregated | Deposits per mm² of stent | Old generic waveform, adhered vs bare |
|---|---|---|---|---|---|---|
| bare | 6,227 | | | 717 | 1,695 | |
| F1 rounded edges | 4,665 | **−25%** | −2.6 | 163 | 1,276 (−25%) | −38% |
| F2 full taper | 4,315 | **−31%** | −3.3 | 425 | 1,494 (−12%) | −42% |
| H1 hybrid | 3,719 | **−40%** | −4.4 | 228 | 902 (−47%) | −43% |

H1 vs F1: adhesion −20% (z = −1.8) and deposit density −29%.

## Artery-wall flow metrics

These are for the wall under the stent.

| Design | Wall TAWSS (Pa) | Wall area with TAWSS < 0.4 Pa | Wall RRT (1/Pa) | Recirculation volume | Pressure drop (Pa) |
|---|---|---|---|---|---|
| bare | 0.638 | 23.0% | 4.26 | 0.00281 mm³ | 11.40 |
| F1 | 0.650 (+2%) | 21.1% (−8%) | 3.93 (−8%) | −37% | −0.3% |
| F2 | 0.689 (+8%) | 13.4% (−42%) | 2.12 (−50%) | −62% | −1.0% |
| H1 | 0.704 (+10%) | 10.7% (−54%) | 1.82 (−57%) | −51% | −0.3% |

## What changed with the real waveform

- **Flow metrics barely moved.** Every TAWSS, low-WSS and recirculation number is within about 1% of the generic-waveform run. The mean flow is the same, and in this small vessel the time-averaged wall metrics are set mostly by the mean flow. The design ranking for flow is unchanged: F2 and H1 clearly ahead, and F1 a small gain.
- **The platelet advantage shrank for F1 and F2, and held for H1.**
  - The bare stent's adhesion fell 11%, from 6,973 to 6,227.
  - The faired designs' adhesion rose slightly.
  - F1 is now −25% and F2 −31%, down from about −40%. H1 stays at −40%.
  - The real waveform has a deep low-flow dip early in the cycle (about 10 mL/min) and a sharp diastolic peak. That changes when, and how close to the struts, platelets are carried.
- **H1 is now the clear best design for platelets.** It beats bare at z = −4.4 and has the lowest deposit density. Its edge over F1 (z = −1.8) is suggestive but not yet significant.
- **Aggregation counts are small and clustered** (5–22 simulated parcels). Treat them as qualitative.

## Bottom line

> **Update (5-seed check, `../seeds_medium_lad/README.md`):** the seed-to-seed spread is 11–18%. Across 5 seeds, F1, F2 and H1 all sit about 40% below bare (p ≈ 0.001), but they are indistinguishable from each other on adhesion per stent. The H1 lead below is a single-seed result. H1 is still lowest per mm² of stent, and clearly so only against F2.

With the paper's real LAD waveform, every faired strut still beats the sharp-edged bare strut on platelet adhesion and on every artery-wall flow metric, at no pressure cost.

- **H1** (rounded top edges plus base fillets) is best on platelets: −40% adhesion, −47% deposits per mm².
- **F2** (full taper) and H1 are best on wall flow.
- The size of the platelet effect depends on the waveform: 25–40% here, vs about 40% for every design with the generic waveform.
- **Next:** several random seeds per design. That would show whether H1's lead over F1 and F2 is real.

## Files

| File | Contents |
|---|---|
| `comparison.csv`, `comparison.png` | Every metric for the four designs |
| `pairwise_textured_vs_control.csv` | F1, F2 and H1 vs bare, and H1 vs F1, with z-scores |
| `mesh_comparison.csv` | Written automatically by the summary stage. It compares against the **coarse, generic-waveform** runs, so it mixes a mesh change with a waveform change. Don't use it as a mesh check. |
| `pair_*.gif` | Side-by-side platelet animations |
| `<design>/` | Per-design platelet results |
| `../medium-pulsatile_lad/` | Flow metrics (`metrics.csv`) and wall-shear maps |

The raw OpenFOAM fields and `frames.npz` aren't kept. They regenerate with:

```bash
python3 compare_platelets.py --preset medium --designs <design> --stage cfd --np 8
python3 compare_platelets.py --preset medium --designs <design> --stage platelets
```
