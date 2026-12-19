# Round 4: thin struts and crown-to-arm variable width

Round 4 tried new strut ideas aimed at beating R2 on platelets while still crimping to 1.1 mm and keeping at least bare's crush resistance. Work by Blobbert (Aditya's agent) on 18 December 2026, branch `blob/new-designs-2026-12-18`. Exact steps to repeat every number are in `docs/REPRODUCE_ROUND4.md`.

## Ideas tried

All shapes have rounded shoulders, no side taper and no base fillet, so none has a feature below 25 µm.

* Variable width (VW). The crown's bending moment is largest at the crown and falls to zero at the middle of the arm, so the arm needs less width there for the same stress. The crowns are widened and each arm narrows linearly to its middle. Thickness 100 µm, shoulders 45 µm. Variable strut width along a ring is used in scaffold design, for example Hoddy et al. 2022 (Cardiovasc Eng Technol 13:899, ArterioSorb) and Jang et al. 2010 (J Mech Sci Technol, doi:10.1007/s12206-010-0335-2).
* Thin plus variable width (TVW). Thinner struts are less thrombogenic: Kolandaivelu et al. 2011 (Circulation 123:1400) found 162 µm struts 1.5 times as thrombogenic as otherwise identical 81 µm struts. Thickness 85 µm (protrudes 75 µm into the lumen instead of 90), shoulders 38 µm, crowns widened to get strength back.
* Thin, uniform width (TW and T70, T90). Thickness 70, 80 or 90 µm with a wider uniform strut.
* Dome plus variable width (DVW). 50 µm shoulders, so the 90 µm mid-arm is a full half-round dome; thickness 100 µm.

Left out, with the reason:

* Teardrop (flow-wise asymmetric) sections. The arms run within 18 degrees of the flow, so a teardrop changes only the crowns, and the trailing-edge taper it needs costs crush resistance (round 3: tapers longer than about 12 µm failed crush).
* Riblets and denticles. Coronary flow is laminar (Re about 85) and every denticle design in round 1 made the wall flow worse than bare.

## Code added

* `pipeline/geometry.py`: `FairingParams.thickness_um` (default 100) and `FairingParams.width_arm_um` (default 0, uniform width). With `width_arm_um` set, `width_um` is the crown width and the footprint is drawn by `variable_width_footprint`: a point belongs to the strut if its signed distance to the CAD footprint's edge is at most (w(x) − 100)/2, with w(x) from `strut_width_at_x`. Crown apexes on the strut centreline were measured on `stent fr.stl` at x = 1.3249 mm (left) and 2.4357 mm (right) for the ring starting in the sector, ring pitch 1.2530 mm. Width is the crown width within u < 0.08 or u > 0.92 of a ring (u = 0 to 1 apex to apex) and at the connectors, falling linearly to `width_arm_um` at u = 0.5. Any shape with non-default thickness or width goes through `widened_sector` (radial side walls; metal compared with bare rebuilt the same way).
* `strength/crown_fea.py`: the same thickness and the same width rule (`variable_footprint`, u measured apex to apex across the crown unit), drawn as a 1 µm level set.
* Existing designs are unchanged by these two parameters: bare, R2 and O3b_02 build the same flow geometry and crown mesh volumes as before.

## Crown-model fix (affects all earlier crown and crimp numbers)

The crown unit's two crown-tip cuts are symmetry planes. `build_mesh` moved outline vertices within 0.01 µm of a plane onto it, but shapely's buffer leaves the outer corner of each cut about 0.5 µm off the plane. The outer half of each crown-tip face was therefore left free in every crown and crimp run before 18 December, which softened the crowns. The tolerance is 1 µm, and the outline is rebuilt as a valid polygon after the snap (`APEX_SNAP_UM`; `DENTIFLOW_APEX_SNAP_UM=0.01` reproduces the earlier runs).

The effect is large and not uniform across designs (standard crown test, h 0.015 mm, 3 layers):

| Design | Crush, old constraint (kPa) | Crush, fixed (kPa) | vs bare, old | vs bare, fixed |
|---|---|---|---|---|
| bare | 92.0 | 142.5 | | |
| R2 | 72.6 | 116.6 | −21% | −18% |
| O3b_02 | 97.0 | 163.5 | +5% | +15% |

A check with O3b_02's exact shape drawn by the level-set outline (which happened to put its vertices on the planes) gave 165 kPa against 99 kPa from the buffer outline on the coarse mesh, which is how the bug was found. The first round 4 screen ran with the old constraint and is kept in `screen_apexsnap_0.01um/` for the record; every number below uses the fixed constraint. The whole-ring model (`ring_fea.py`) builds its ring from the same crown mesh, so it had the same fault (see the confirmation section, where it is rerun). O3b_02's tolerance study (±2.5 µm width) was run with the old constraint; it was redone with the fix on 18 December (`../round3/tolerance/README.md`): O3b_02 and every variant then fail the crimp-strain rule.

## Strength screen (26 shapes, fixed constraint)

Standard crown test (crimp to 2.0 mm, expand to 3.5, release, 10% crush) and crimp test (crimp to 1.1 mm, expand to 3.4, release) for every shape, with bare, R2 and O3b_02 rerun as references by the same code. Crimp rule as before: no measure more than 10% worse than bare (half a point of slack on recoil and foreshortening). Full table: `summary_strength.csv`.

| Design | Crown, arm width (µm) | Thickness (µm) | Crush vs bare | Crown metal vs bare | Crimps to 1.1 mm | Crimp strain vs bare | Balloon pressure vs bare |
|---|---|---|---|---|---|---|---|
| bare | 100 | 100 | 142.5 kPa | | yes | | |
| R2 | 100 | 100 | −18.2% | −9.6% | yes | +7.5% | −16.6% |
| O3b_02 | 115.4 | 100 | +14.7% | +4.3% | yes | +14.6% | +14.5% |
| VW104_90 | 104, 90 | 100 | −10.0% | −10.9% | yes | −5.8% | −8.5% |
| VW108_90 | 108, 90 | 100 | −1.6% | −8.5% | yes | −3.6% | −0.4% |
| VW112_90 | 112, 90 | 100 | +7.1% | −6.1% | yes | −1.8% | +8.0% |
| VW116_90 | 116, 90 | 100 | +16.2% | −3.6% | yes | −0.4% | +16.8% |
| VW120_90 | 120, 90 | 100 | +25.7% | −1.2% | yes | −1.3% | +25.8% |
| VW120_80 | 120, 80 | 100 | +22.1% | −5.2% | yes | −6.9% | +23.1% |
| TVW110_90 | 110, 90 | 85 | −11.1% | −20.0% | yes | +0.4% | −10.4% |
| TVW115_90 | 115, 90 | 85 | −1.3% | −17.4% | yes | +1.7% | −1.1% |
| TVW120_90 | 120, 90 | 85 | +8.8% | −14.9% | yes | +0.5% | +8.6% |
| TVW125_90 | 125, 90 | 85 | +19.3% | −12.3% | yes | −0.3% | +18.7% |
| TVW130_90 | 130, 90 | 85 | +30.4% | −9.7% | yes | −0.3% | +29.2% |
| TW116 | 116 | 80 | +2.5% | −11.7% | yes | +15.6% | +1.1% |
| TW118 | 118 | 80 | +6.9% | −10.1% | yes | +15.6% | +5.2% |
| TW122 | 122 | 80 | +16.0% | −6.9% | yes | +17.7% | +13.8% |
| TW126 | 126 | 80 | +25.9% | −3.7% | yes | +17.3% | +22.5% |
| TW128 | 128 | 80 | +30.8% | −2.1% | yes | +14.1% | +27.1% |
| T70W126 | 126 | 70 | +11.6% | −15.0% | yes | +18.7% | +8.7% |
| T70W130 | 130 | 70 | +20.3% | −12.2% | yes | +17.7% | +16.7% |
| T70W134 | 134 | 70 | +29.3% | −9.4% | yes | +14.2% | +25.0% |
| T90W108 | 108 | 90 | −8.8% | −10.5% | yes | +13.7% | −8.5% |
| T90W112 | 112 | 90 | 0.0% | −6.9% | yes | +14.9% | −0.2% |
| DVW118_90 | 118, 90 | 100 | +16.8% | −4.5% | yes | −1.3% | +17.5% |
| DVW122_90 | 122, 90 | 100 | +26.3% | −2.1% | yes | −2.2% | +26.5% |

Recoil in the crimp test is 5.6 to 7.0% for every shape (bare 6.65%) and foreshortening 4.7 to 5.2% (bare 4.9%), all within the rule.

* Every shape crimps to 1.1 mm in the crown-unit model, up to 134 µm wide.
* Narrowing the arms costs almost no crush resistance: VW and TVW shapes keep crimp strain at bare's level (−7 to +2%), while uniformly wider struts raise it 14 to 19% (O3b_02 +15%), past the 10% rule.
* Balloon pressure rises with crush resistance; every shape with more than about 10% crush margin, O3b_02 included, fails the 10% pressure rule. That rule penalizes strength margin, so it is reported but not used to drop shapes.
* Crush sensitivity to crown width: about 3.0 kPa per µm for TVW and 3.4 kPa per µm for DVW, so TVW120_90 holds bare's crush down to about 4 µm narrower crowns and DVW118_90 down to about 7 µm narrower. These are interpolations between screened widths, not a tolerance study.

## Flow and platelets (4 finalists)

Finalists: the narrowest passing shape of each family with a few percent crush margin, preferring the smallest exposed strut area (computed from the flow geometry before any flow run): TVW120_90, TW118, T70W126 and DVW118_90. Each got the medium-mesh pulsatile flow with the LAD waveform (2 cycles, metrics from the last) and 10 platelet seeds with the fixed model (edge distance, reflecting walls, k_rs 3.7e-5 m/s, parcel weight 8), exactly the settings of the bare, R2 and O3b_02 runs they are compared with (10 seeds each, `fixed_model_medium/`). Full tables: `summary_platelets.csv`, `summary_flow.csv`. Confidence intervals are Fieller 95% intervals for the ratio of means; p-values are Welch t-tests.

| Design | Platelets adhered (mean ± SD, 10 seeds) | vs bare (95% CI) | vs R2 (95% CI) | Slow-flow area (mm²) | vs bare | Wall shear (Pa) |
|---|---|---|---|---|---|---|
| bare | 15,755 ± 409 | | | 3.365 | | 0.638 |
| R2 | 12,318 ± 274 | −21.8% (−23.6 to −20.0) | | 2.777 | −17.5% | 0.668 |
| O3b_02 | 13,186 ± 375 | −16.3% (−18.4 to −14.1) | +7.0% (4.5 to 9.6) | 2.569 | −23.7% | 0.675 |
| TVW120_90 | 11,063 ± 469 | −29.8% (−32.1 to −27.4) | −10.2% (−13.1 to −7.2), p = 3e-6 | 2.314 | −31.2% | 0.686 |
| TW118 | 11,494 ± 352 | −27.0% (−29.0 to −25.1) | −6.7% (−9.0 to −4.3), p = 2e-5 | 2.268 | −32.6% | 0.699 |
| T70W126 | 10,694 ± 320 | −32.1% (−33.9 to −30.3) | −13.2% (−15.3 to −11.0), p = 5e-10 | 2.007 | −40.4% | 0.718 |
| DVW118_90 | 12,320 ± 495 | −21.8% (−24.3 to −19.3) | 0.0% (−3.1 to 3.2), p = 0.99 | 2.594 | −22.9% | 0.680 |

Pressure drop is 11.20 to 11.34 Pa for every design (bare 11.40).

* TVW120_90 is the best shape that passes every strength rule: 10% fewer platelets than R2 and 16% fewer than O3b_02, crush +8.8%, crimps to 1.1 mm, crimp strain and balloon pressure within 10% of bare. Its slow-flow area is 31% below bare's.
* T70W126 (70 µm thick, 126 µm wide) has the fewest platelets, 13% below R2, and 40% less slow-flow area than bare, with crush +11.6%. Its crimp strain is 18.7% above bare's, past the 10% rule, so it fails the crimp rule as drawn.
* TW118 is next among the uniform thin shapes (6.7% below R2, slow-flow area −33%), but its crimp strain is 15.6% above bare's, past the 10% rule.
* DVW118_90 matches R2 on platelets (difference 0.0%, CI −3.1 to 3.2) while holding 17% more crush resistance than bare, where R2 is 18% below. It beats O3b_02 by 6.6% on platelets.
* Platelets follow the exposed strut area: the thin shapes cut it 20 to 22% against bare (R2 18%, O3b_02 12%), mostly from shorter side walls. Thin struts put fewer platelets on the strut sides (T70W126 3,038 and TVW120_90 3,710, against bare's 8,982 and R2's 5,172), while the luminal face count stays near R2's.

## Confirmation of TVW120_90 (18 December, evening)

Run after the finalists, with the crown-tip fix throughout. Summaries: `summary_mesh_platelets.csv` (`tools/round4_mesh_summary.py`), `summary_strength.csv` (tolerance rows `R4t_*`), `cfd/results/4_structural/ring_round4/` and `fatigue_round4/`.

### Mesh check (coarse, medium, 5 µm fine)

Run A's settings: coarse re-solved from scratch; fine5 (5 µm at the stent, 20 µm at the wall) started from one medium cycle mapped at t = 0.9 s, cycle 2 solved on fine5. 15 seeds per design on coarse and fine5, parcel weight 8. The references use the 18 December extra seeds: bare, R2 and O3b_02 have 10 seeds on coarse, 10 on medium and 15 on fine5 (`../../../results/3_lad_waveform/mesh_convergence/README.md`). `python3 tools/round4_mesh_summary.py` rebuilds the table; `python3 tools/seed_ratio_ci.py` gives the trend tests.

| Mesh | Design | Seeds | Platelets vs bare (95% CI) | vs R2 (95% CI, p) | vs O3b_02 (95% CI) | Slow-flow area vs bare |
|---|---|---|---|---|---|---|
| coarse | TVW120_90 | 15 | −27.7% (−29.1 to −26.2) | −11.8% (−14.9 to −8.7, p = 5e-6) | −12.2% (−14.4 to −9.9) | −31.1% |
| medium | TVW120_90 | 10 | −29.8% (−32.1 to −27.4) | −10.2% (−13.1 to −7.2, p = 3e-6) | −16.1% (−18.9 to −13.2) | −31.2% |
| fine5 | TVW120_90 | 15 | −24.4% (−26.2 to −22.5) | −8.5% (−11.0 to −5.8, p = 2e-6) | −13.8% (−16.0 to −11.6) | −28.3% |
| coarse | DVW118_90 | 15 | −18.4% (−20.2 to −16.7) | −0.6% (−4.0 to 3.1, p = 0.74) | −0.9% (−3.5 to 1.7) | −22.6% |
| medium | DVW118_90 | 10 | −21.8% (−24.3 to −19.3) | 0.0% (−3.1 to 3.2, p = 0.99) | −6.6% (−9.6 to −3.5) | −22.9% |
| fine5 | DVW118_90 | 15 | −18.6% (−21.1 to −16.1) | −1.5% (−4.8 to 1.8, p = 0.36) | −7.3% (−10.1 to −4.3) | −18.4% |

For reference, R2 against bare is −18.0%, −21.8% and −17.4% and O3b_02 −17.7%, −16.3% and −12.2% on coarse, medium and fine5.

* TVW120_90 has the fewest platelets and the least slow-flow area on every mesh.
* Its advantage over bare narrows somewhat with refinement, like O3b_02's: the ratio rises 4.6% from coarse to fine5 (95% CI 1.5 to 7.9%, p = 0.005). Its margin over R2 goes −11.8, −10.2, −8.5%; that narrowing is not significant (fine5 against coarse p = 0.09), and on the finest mesh it still has 8.5% fewer platelets than R2 (95% CI 5.8 to 11.0%).
* DVW118_90 ties R2 on every mesh (within 1.5%), shows no trend with mesh (p = 0.91), and beats O3b_02 by 1 to 7%.
* (Rebuilt on 18 December with the extra reference seeds; the first version of this table used 5 reference seeds on coarse and fine5.)

### Whole ring with contact (40 µm, 2 layers)

`strength/ring_fea.py`, crimp to 1.1 mm, expand to 3.4 mm, release, then 12% radial crush read at 10%, with the crown-tip fix. The fix matters more here: with the old 0.01 µm snap the outer half of every crown-tip cut was left unmerged between neighbouring units (154,800 nodes in the bare ring against 154,080 merged), so the 17 December ring results ran with a slit at each crown tip.

| Design | Crimps to 1.1 mm with contact | Closest gap at 1.1 mm | Ring crush at 10% (kPa) | vs bare | Recoil | Foreshortening |
|---|---|---|---|---|---|---|
| bare | yes | 15.6 µm | 182.8 | | 6.09% | 4.98% |
| R2 | yes | 15.1 µm | 147.2 | −19.5% | 6.26% | 4.81% |
| O3b_02 | yes | 12.2 µm | 207.3 | +13.4% | 5.68% | 4.78% |
| TVW120_90 | yes | 12.8 µm | 193.0 | +5.6% | 5.98% | 4.67% |

The ring agrees with the crown unit on the ranking (crown unit: TVW120_90 +8.8%, O3b_02 +14.7%, R2 −18.2%). No arm touches its neighbour while crimping.

### Fatigue (crown unit, vessel mode)

`strength/fatigue.py --mode vessel` (crimp, expand, deploy in a 3.0 mm artery with 6% per 100 mmHg compliance, 80/160 mmHg cycles), Goodman with the run's defaults (fatigue limit 207 MPa, 1,449 MPa). Safety factor from the tensor-based Goodman measure:

| Design | Worst 0.1% of metal | Worst 1% | Single worst node | Diameter change per beat |
|---|---|---|---|---|
| bare | 2.23 | 2.70 | 1.09 | 0.39% |
| R2 | 1.99 | 2.58 | 0.76 | 0.48% |
| O3b_02 | 1.93 | 2.68 | 0.77 | 0.32% |
| TVW120_90 | 2.19 | 2.72 | 0.96 | 0.35% |
| F1 | 2.24 | 2.65 | 1.00 | |
| O3b_01 | 1.46 | 2.60 | 0.50 | |

F1 and O3b_01 were added the same evening with the same command and fix (`opt/jobs_snapfix_ring_fat.txt`; files in `cfd/results/4_structural/fatigue_round4/`, both loading modes). TVW120_90 is within 2% of bare at the worst 0.1% of metal and above R2 and O3b_02. These factors are about twice the 0.89 to 0.94 reported on 15 December. The crown-tip fix is the likely reason (the earlier runs had half of each crown-tip face free), but the earlier summary also used a different ultimate strength (1,103 MPa) and recomputed the factors from per-node files that were not kept here, so the two sets should not be compared directly; compare designs within one set.

### Tolerance (TVW120_90, crown test and crimp test)

| Variant | Crown, arm (µm) | Thickness | Shoulder | Crush vs bare | Crimp strain vs bare | Balloon pressure vs bare |
|---|---|---|---|---|---|---|
| nominal | 120, 90 | 85 | 38 | +8.8% | +0.5% | +8.6% |
| crown −2.5 | 117.5, 90 | 85 | 38 | +3.7% | +0.8% | +3.7% |
| crown +2.5 | 122.5, 90 | 85 | 38 | +14.0% | +1.9% | +13.6% |
| crown −5 (TVW115_90) | 115, 90 | 85 | 38 | −1.3% | +1.7% | −1.1% |
| arm −5 | 120, 85 | 85 | 38 | +7.3% | −2.1% | +7.5% |
| arm +5 | 120, 95 | 85 | 38 | +10.1% | +1.9% | +9.5% |
| thickness −5 | 120, 90 | 80 | 38 | +1.3% | +1.3% | +1.2% |
| thickness +5 | 120, 90 | 90 | 38 | +16.2% | 0.0% | +16.0% |
| shoulder −5 | 120, 90 | 85 | 33 | +12.3% | +0.9% | +11.8% |
| shoulder +5 | 120, 90 | 85 | 43 | +4.9% | +1.1% | +5.1% |
| all widths −2.5 | 117.5, 87.5 | 85 | 38 | +3.0% | +0.3% | +3.2% |
| 2.5 µm off every face | 115, 85 | 80 | 40.5 | −11.1% | −0.2% | −10.4% |

Every variant crimps to 1.1 mm and keeps crimp strain within 2.1% of bare. Crush stays at or above bare's for crown width down to about 4 µm under nominal, any arm width from 85 to 95 µm, thickness down to 80 µm and shoulders from 33 to 43 µm, against ±2.5 µm width for O3b_02 in the 17 December study (old constraint). Uniform metal loss of 2.5 µm on every face fails by 11%, so the nominal shape should be specified as the finished size after polishing. Oversized variants (crown +2.5, thickness +5, shoulder −5) pass crush but exceed the 10% balloon-pressure rule, which penalizes extra strength.

## Caveats

* Only TVW120_90 and DVW118_90 were run on the coarse and fine5 meshes; TW118 and T70W126 are medium-mesh results.
* The crown-unit model has no contact; "crimps to 1.1 mm" means no strut passed 3 µm through a neighbour's mirror plane. The whole-ring model with contact was run for TVW120_90 only among the new shapes.
* Thin struts need a different tube wall (85 µm or 80 µm instead of 100 µm). Commercial cobalt-chromium stents are made at 80 µm and thinner, but electropolishing removes metal from every face, and crush resistance is roughly proportional to thickness (about 1.8 kPa per µm for TVW120_90, an estimate from beam theory, not simulated).
* Fatigue was checked for TVW120_90 only among the new shapes.
* Absolute platelet counts are not mesh-converged; compare designs only.

## Cost

About $95 of Blob spend for this session, including the agent's model calls: about $43 for the screens and the four finalists (two strength screens and reruns, then four 32-vCPU workers for 2.4 to 2.7 hours each), and about $52 for the confirmation (five 32-vCPU workers for 2.3 to 4.8 hours and one 16-vCPU ring worker for 4.9 hours). Every worker was destroyed as soon as its job list finished.
