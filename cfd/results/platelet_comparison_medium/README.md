# Medium-mesh check: faired struts vs the bare stent (pulsatile flow + platelets)

The faired-strut result in `../platelet_comparison/README.md` (table 3) was run on the coarse mesh. The platelet model's shear-induced diffusion grows with local shear rate, which spikes at the bare strut's sharp corners and depends on cell size. So the faired designs' platelet advantage could have been partly a mesh artifact. This folder repeats `bare`, `F1_rounded` and `F2_faired` on the medium mesh with everything else unchanged: same geometry, waveform, two cycles, platelet model and random seed.

| | Coarse | Medium |
|---|---|---|
| Background cell | 0.080 mm | 0.060 mm |
| Cells at the stent | ~10 µm | ~7.5 µm |
| Cells (bare) | 349k | 635k |

Both meshes report one failed `checkMesh` quality check (a few skewed cells at the strut–wall junction). The solution was unaffected: mass balance closes to < 1e-5 %.

## Files

| File | Contents |
|---|---|
| `mesh_comparison.csv` | Every metric, coarse vs medium, with the mesh change and each design vs bare on each mesh |
| `comparison.csv`, `comparison.png` | Medium-mesh metrics for the three designs |
| `pairwise_textured_vs_control.csv` | F1 and F2 vs bare, including counting-noise z-scores |
| `pair_*_vs_bare.gif` | Side-by-side platelet animations |
| `<design>/` | Per-design platelet results, as in the coarse folder |
| `../medium-pulsatile/` | Flow metrics and wall-shear maps |

## 1. What the finer mesh changed

Direct adhesion to the stent (platelets; "z" is the counting-noise z-score vs bare, as in the coarse README):

| | Coarse | Medium | Change with mesh | vs bare, coarse | vs bare, medium |
|---|---|---|---|---|---|
| bare | 12,134 | 6,973 | **−43%** | | |
| F1 rounded | 4,929 | 4,336 | −12% | −59% (z = −9.7) | **−38% (z = −4.3)** |
| F2 full taper | 6,213 | 4,051 | −35% | −49% (z = −7.7) | **−42% (z = −4.9)** |

- **The concern was right.** The coarse mesh roughly doubled the bare stent's adhesion. The drop is concentrated where the sharp corners are: strut sides −51% and upstream ring −53%, vs −25% on the luminal face.
- F1 barely changed (−12%), because its rounded edges have no corner shear spike to under-resolve. F2 sits in between (−35%): its taper ends in a sharp edge at the wall and a narrow crest.
- **Both faired designs still beat bare clearly**, by ~40% rather than ~50–60%. A gap of z ≈ −4 to −5 is well beyond counting noise.

## 2. Faired vs bare on the medium mesh

| | **F1 rounded edges** vs bare | **F2 full taper** vs bare |
|---|---|---|
| Directly adhered to struts | 4,340 vs 6,970: **−38%** (z = −4.3) | 4,050 vs 6,970: **−42%** (z = −4.9) |
| Aggregated onto deposits | 390 vs 590: −33% (z = −1.1) | 460 vs 590: −22% (z = −0.7) |
| Deposits per mm² of stent | 1,250 vs 1,850: **−32%** | 1,420 vs 1,850: −23% |
| Wetted stent area | −8% | −23% |
| Artery-wall TAWSS | 0.652 vs 0.639 Pa: +2% | 0.684 vs 0.639 Pa: **+7%** |
| Wall area with TAWSS < 0.4 Pa | 21.1 vs 22.9%: −8% | 13.5 vs 22.9%: **−41%** |
| Wall RRT | −8% | −50% |
| Stent TAWSS | +6% | −1% |
| Recirculation volume | −36% | −63% |
| Pressure drop | −0.3% | −1.0% |

- **Flow metrics are mesh-independent.** Each design-vs-bare change is within a few percentage points of its coarse value. The one exception is F2's wall TAWSS gain, which halved (+13% → +7%) but is still clearly positive.
- Aggregation differences are now within counting noise (|z| ≈ 1). With only 12–18 aggregated parcels per design, treat aggregation as inconclusive.
- Wall OSI is tiny on both meshes (< 0.003, vs the usual concern level of ≥ 0.1). Its percentage changes are not meaningful.

## 3. What changed in the conclusions

- **The coarse result "F1 is best for platelets, F2 for the wall" now only half holds.** On the medium mesh the two faired designs are indistinguishable on adhesion per stent: 133 vs 124 simulated parcels, z = −0.6.
- F1 is still better **per mm² of stent** (−32% vs −23%). Part of F2's per-stent advantage comes from having 23% less surface and 40% less metal, not a better shape.
- **F2 is clearly better for the artery wall:** about 5× F1's reduction in low-shear area, and nearly twice the reduction in recirculation.
- **Headline for the project:** shaping the strut (rounding or tapering) reduces platelet adhesion by about 40% vs a sharp-edged strut of the same footprint and peak height. It also improves every artery-wall flow metric, at no pressure cost. That holds on both meshes. The size of the platelet effect is mesh-sensitive: ~40%, not the coarse mesh's 50–60%.

## 4. H1 decision

The rule set beforehand was: run H1 only if, on the medium mesh, **both** F1 and F2:
1. have lower direct adhesion than bare with z < −2, and
2. have lower wall low-WSS area, and
3. have higher wall TAWSS than bare.

| | Adhesion z < −2 | Lower low-WSS area | Higher wall TAWSS |
|---|---|---|---|
| F1 | yes (−4.3) | yes (−8%) | yes (+2%) |
| F2 | yes (−4.9) | yes (−41%) | yes (+7%) |

**Both pass, so H1 runs.** It is being run on the **medium** mesh, not the coarse one as originally planned, because section 1 shows the coarse mesh distorts sharp-cornered designs' adhesion. Medium lets H1 be compared directly with the three runs above.

## Reproduce

From `cfd/`:

```bash
python3 compare_platelets.py --preset medium --designs bare,F1_rounded,F2_faired --stage cfd --np 4
python3 compare_platelets.py --preset medium --designs bare,F1_rounded,F2_faired --stage platelets --wait
python3 compare_platelets.py --preset medium --designs bare,F1_rounded,F2_faired --stage summary
```

`--designs` takes a comma-separated list. Each design takes ~2–3 h of CFD on 3–4 cores, plus ~50 min of platelet tracking.
