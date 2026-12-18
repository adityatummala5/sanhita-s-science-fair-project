# Medium-mesh check: faired struts vs the bare stent (pulsatile flow + platelets)

The animated GIFs and the per-face `surface_tawss_osi_rrt.csv` files listed below were removed from the repository on 18 December 2026 to keep it small. These runs used the platelet model from before the 7 and 14 December fixes, so their platelet numbers are superseded. `compare_platelets.py` writes the files again, and git history has the originals.

The faired-strut result in `../../1_denticles_generic_waveform/platelet_comparison/README.md` (table 3) was run on the coarse mesh. The platelet model's shear-induced diffusion grows with local shear rate, which spikes at the bare strut's sharp corners and depends on cell size. So the faired designs' platelet advantage could have been partly a mesh artifact. This folder repeats `bare`, `F1_rounded` and `F2_faired` on the medium mesh with everything else unchanged: same geometry, waveform, two cycles, platelet model and random seed. It then adds the hybrid design `H1_hybrid` (section 5).

| | Coarse | Medium |
|---|---|---|
| Background cell | 0.080 mm | 0.060 mm |
| Cells at the stent | ~10 µm | ~7.5 µm |
| Cells (bare) | 349k | 635k |

Every case, on both meshes, reports one failed `checkMesh` quality check. The solutions were unaffected: mass balance closes to < 1e-5 % in all of them.

## Files

| File | Contents |
|---|---|
| `mesh_comparison.csv` | Every metric, coarse vs medium, with the mesh change and each design vs bare on each mesh |
| `comparison.csv`, `comparison.png` | Medium-mesh metrics for all four designs |
| `pairwise_textured_vs_control.csv` | F1, F2 and H1 vs bare, and H1 vs F1, including counting-noise z-scores |
| `pair_*.gif` | Side-by-side platelet animations |
| `faired_cross_sections.png` | One strut cut across, for all four designs |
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

**Both pass, so H1 was run (section 5).** It was run on the **medium** mesh, not the coarse one as originally planned, because section 1 shows the coarse mesh distorts sharp-cornered designs' adhesion. Medium lets H1 be compared directly with the three runs above.

## 5. H1 hybrid: F1's rounded top plus a 30 µm concave base fillet

H1 removes the last sharp corner, where the strut meets the artery wall, by adding a concave fillet outside the footprint on every side (see `faired_cross_sections.png`). It has the same peak height, 4.4% more metal than bare, and a 65% larger footprint on the wall.

| Medium mesh | bare | F1 | F2 | **H1** |
|---|---|---|---|---|
| Directly adhered to struts | 6,973 | 4,336 (−38%) | 4,051 (−42%) | **3,978 (−43%, z = −5.0)** |
| Aggregated onto deposits | 587 | 391 (−33%) | 457 (−22%) | 163 (−72%, z = −2.7) |
| Deposits per mm² of stent | 1,845 | 1,250 (−32%) | 1,421 (−23%) | **947 (−49%)** |
| Wetted stent area (mm²) | 4.10 | 3.78 | 3.17 | 4.37 |
| Artery-wall TAWSS (Pa) | 0.639 | 0.652 (+2%) | 0.684 (+7%) | **0.710 (+11%)** |
| Wall area with TAWSS < 0.4 Pa | 22.9% | 21.1% | 13.5% | **10.7%** |
| Exposed artery wall in the stented zone (mm²) | 6.96 | 6.96 | 7.03 | 6.10 (−12%) |
| Low-WSS area, wall + stent surface (mm²) | 3.36 | 3.09 (−8%) | **2.06 (−39%)** | 2.41 (−28%) |
| Stent area with TAWSS < 0.4 Pa | 39.7% | 39.4% | 34.2% | 41.5% |
| Recirculation volume | — | −36% | **−63%** | −49% |
| Pressure drop | 11.43 Pa | −0.3% | −1.0% | −0.3% |

**What it shows:**
- **H1 beats bare on platelets**, by −43% (z = −5.0). But it is **not distinguishable from F1 or F2** on adhesion per stent (z = −0.7 vs F1, −0.1 vs F2).
- **H1 has the lowest deposit density of any design (−49% vs bare).** It has the most surface of the faired designs, but no more deposits than they do. Per unit of metal surface, it is the least thrombogenic shape tested.
- **Aggregation is lowest on H1** (−72%). The count is small, though (5 vs 18 simulated parcels), and aggregation is clustered. Treat it as suggestive, not established.
- **The wall percentages flatter H1.** Its fillet covers 12% of the artery wall, specifically the slow-flow strip right beside each strut. So "10.7% of the exposed wall" partly reflects moving the worst wall under the fillet. Counting the low-shear area on the wall and the stent surface together, F2 is still best (−39%), then H1 (−28%), then F1 (−8%).
- **Ranking:**
  - On platelets, the three faired designs tie per stent, and H1 is best per mm².
  - On flow, F2 ranks first, H1 second and F1 third.
  - On metal, F2 removes 40% of the strut volume, while H1 adds 4%. That matters for radial strength, which none of these runs model.
- **Bottom line:** removing sharp corners is what helps. Each extra corner removed (top edges → top edges plus base) gives a further gain in flow, but with diminishing returns on platelet count. The remaining differences between the three faired designs are within this model's noise. Separating them would need several random seeds (see "One random realisation" in the coarse README).

## Reproduce

From `cfd/`:

```bash
python3 compare_platelets.py --preset medium --designs bare,F1_rounded,F2_faired,H1_hybrid --stage cfd --np 4
python3 compare_platelets.py --preset medium --designs bare,F1_rounded,F2_faired,H1_hybrid --stage platelets --wait
python3 compare_platelets.py --preset medium --designs bare,F1_rounded,F2_faired,H1_hybrid --stage summary
```

`--designs` takes a comma-separated list. Each design takes ~2–3 h of CFD on 3–4 cores, plus ~50 min of platelet tracking.
