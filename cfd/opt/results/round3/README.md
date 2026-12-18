# Optimizer round 3: strut width

Round 3 adds strut width as a design variable and drops the base fillet. Round 2 showed that a fillet carved inside the 100 µm strut costs too much strength (crush resistance 11 to 62 kPa against bare's 92.7), and a rough beam-theory estimate said R2 about 10% wider would get bare's strength back. Work by Blobbert (Aditya's agent) on 14 December 2026, branch `blob/s12-opt3`.

## Width code

* `pipeline/geometry.py`: `FairingParams.width_um` (default 100). At 100 µm the strut is the CAD strut reshaped in place, as before, so every earlier design keeps its surface. At any other width `widened_sector` offsets the CAD footprint by (width − 100)/2 on each side, rounded at corners, and rebuilds the strut as a height field over it: thickness 100 µm at the centreline, the shoulder and taper profile measured from the new edge, radial side walls.
* `strength/crown_fea.py`: `strut_width(d)` reads `params.width_um` (default 100) and widens the crown footprint about the crown path. `strength/crimp_expand.py` uses it unchanged and reports `strut_width_um`. Function signatures are unchanged.
* Metal change for a widened shape is measured against bare rebuilt by the same builder. The CAD struts keep about the same width in mm through their thickness, while the rebuilt walls are radial (as a laser cut through a tube makes them); that alone adds 2.7% metal at 100 µm.
* `geometry.py` also needed a fix for manifold3d 4.0, which dropped `FillRule` and broke every design with an outside base fillet (H1, H2, round 1 shapes). Fresh workers install 4.0 because `requirements.txt` asks for manifold3d >= 3.0.

Checks (`opt/check_width.py`, `width_check.json`):

* Crown model: R2's entry and the same shape written as a round 3 entry with width 100 give the identical mesh (same node coordinates, md5 e8d43c27…), footprint 0.14151 mm² and volume 0.012797 mm³. In the screen, bare's and R2's crown volumes match round 1 to every digit.
* Flow geometry: bare's metal change is 0 by definition. R2's is −9.2129% with manifold3d 3.5.5, exactly round 1's value, and −9.2258% with 4.0.0, which the workers ran. The code path is unchanged; the 0.013-point gap comes from the library's refine and simplify steps.
* The width builder at 100 µm gives R2 −9.95% against bare rebuilt the same way, 0.7 points from the in-place result. That is the size of error to expect from the builder itself.
* Rerunning bare and R2 through the whole screen reproduced round 1 within 0.5%: crush 93.5 against 93.1 kPa (bare) and 73.3 against 73.3 kPa (R2), slow-flow area 3.400 against 3.400 mm² and 2.823 against 2.818 mm².

## Screen

24 Sobol points (scrambled, seed 13) over width 90 to 130 µm, shoulder radius 0 to 50 µm and side taper 0 to 40 µm (edge thickness 25 µm), no fillets (`opt/make_round3.py`, `opt/round3_candidates.json`), plus R2 widened to 110 µm (`O3_R2w110`, the beam-theory guess) and bare and R2 as references. Each shape got the screen (steady mean flow on the coarse mesh plus the coarse crown test, `opt/evaluate.py screen`) and the crimp test (`opt/evaluate.py crimp`, crimp to 1.1 mm, expand to 3.4 mm, release). Three dedicated 32-vCPU workers, 70 to 96 minutes. All 54 jobs finished.

Constraints: crimps to 1.1 mm with no strut passing more than 3 µm through a neighbour's mirror plane; crush resistance at least 92.7 kPa (bare, standard crown test); metal at most +10% against bare. "Predicted full" is the screen slow-flow area through round 1's straight-line fit of screen against full-fidelity values on the seven earlier designs (full = 0.978 × screen + 0.031 mm²). Strain is the 99.9th percentile of permanent strain after crimping and after expansion.

| Shape | Width, shoulder, taper (µm) | Slow-flow area, screen (mm²) | Predicted full (mm²) | Crush (kPa) | Metal vs bare | Crimps to 1.1 mm | Crimp / expand strain (99.9th pct) | Pressure to 3.2 mm (kPa) | Passes all |
|---|---|---|---|---|---|---|---|---|---|
| O3_16 | 112.4, 49.0, 39.6 | 2.05 | 2.04 | 44.7 (fail) | -19.2%  | yes | 0.30 / 0.59 | 52 | no |
| O3_23 | 101.7, 12.8, 37.8 | 2.10 | 2.09 | 35.8 (fail) | -29.7%  | yes | 0.29 / 0.56 | 41 | no |
| O3_02 | 106.7, 36.3, 36.5 | 2.16 | 2.14 | 41.5 (fail) | -22.9%  | yes | 0.29 / 0.58 | 48 | no |
| O3_11 | 93.6, 6.3, 34.9 | 2.18 | 2.17 | 30.5 (fail) | -36.4%  | yes | 0.28 / 0.52 | 35 | no |
| O3_20 | 122.9, 30.1, 33.1 | 2.26 | 2.25 | 64.6 (fail) | -1.8%  | yes | 0.31 / 0.63 | 73 | no |
| O3_05 | 128.1, 19.3, 31.8 | 2.31 | 2.29 | 74.4 (fail) | +5.1%  | yes | 0.32 / 0.64 | 83 | no |
| O3_04 | 121.0, 41.1, 29.9 | 2.35 | 2.33 | 66.0 (fail) | -1.5%  | yes | 0.31 / 0.64 | 74 | no |
| O3_14 | 95.5, 28.2, 26.8 | 2.46 | 2.43 | 38.0 (fail) | -27.5%  | yes | 0.27 / 0.53 | 44 | no |
| O3_21 | 126.1, 8.2, 26.2 | 2.49 | 2.46 | 80.6 (fail) | +7.5%  | yes | 0.32 / 0.66 | 90 | no |
| O3_18 | 109.8, 47.2, 20.9 | 2.53 | 2.51 | 62.4 (fail) | -8.6%  | yes | 0.31 / 0.63 | 71 | no |
| O3_07 | 105.0, 0.0, 24.7 | 2.54 | 2.52 | 50.8 (fail) | -15.0%  | yes | 0.30 / 0.57 | 59 | no |
| O3_06 | 92.4, 45.1, 19.3 | 2.57 | 2.55 | 41.8 (fail) | -26.8%  | yes | 0.28 / 0.56 | 48 | no |
| O3_09 | 119.2, 14.7, 21.4 | 2.64 | 2.62 | 77.7 (fail) | +3.8%  | yes | 0.33 / 0.65 | 89 | no |
| O3_12 | 126.6, 32.1, 17.4 | 2.72 | 2.69 | 100.6  | +15.0% (fail) | yes | 0.33 / 0.68 | 112 | no |
| O3_R2w110 | 110.0, 45.0, 0.0 | 2.73 | 2.70 | 91.5 (fail) | +1.4%  | yes | 0.33 / 0.66 | 105 | no |
| O3_24 | 118.7, 38.5, 10.3 | 2.73 | 2.70 | 98.5  | +9.4%  | yes | 0.33 / 0.68 | 113 | yes |
| O3_10 | 101.0, 40.5, 9.0 | 2.74 | 2.71 | 67.1 (fail) | -10.3%  | yes | 0.31 / 0.62 | 80 | no |
| R2_big_round | 100.0, 45.0, 0.0 | 2.82 | 2.79 | 73.3 (fail) | -9.2%  | yes | 0.31 / 0.65 | 85 | no |
| O3_19 | 97.3, 5.9, 15.6 | 2.83 | 2.80 | 54.2 (fail) | -16.0%  | yes | 0.30 / 0.58 | 63 | no |
| O3_15 | 108.0, 24.9, 12.1 | 2.85 | 2.82 | 77.2 (fail) | -1.5%  | yes | 0.31 / 0.62 | 90 | no |
| O3_01 | 113.5, 12.0, 14.0 | 2.86 | 2.82 | 83.6 (fail) | +3.5%  | yes | 0.32 / 0.65 | 97 | no |
| O3_08 | 115.5, 27.7, 7.1 | 2.90 | 2.87 | 100.0  | +10.2% (fail) | yes | 0.33 / 0.68 | 118 | no |
| O3_17 | 110.4, 22.9, 8.4 | 2.91 | 2.88 | 89.2 (fail) | +4.0%  | yes | 0.33 / 0.64 | 106 | no |
| O3_22 | 94.4, 34.1, 0.0 | 2.91 | 2.88 | 71.5 (fail) | -12.1%  | yes | 0.30 / 0.63 | 84 | no |
| O3_13 | 124.9, 0.0, 4.2 | 3.12 | 3.08 | 129.1  | +24.1% (fail) | yes | 0.32 / 0.63 | 152 | no |
| O3_03 | 99.1, 17.0, 0.0 | 3.12 | 3.09 | 87.7 (fail) | -2.6%  | yes | 0.31 / 0.65 | 103 | no |
| bare | 100.0, 0.0, 0.0 | 3.40 | 3.36 | 93.5  | +0.0%  | yes | 0.30 / 0.66 | 109 | yes |

Findings:

* Every shape crimps to 1.1 mm, up to 128 µm wide. Wider struts do sit closer, but the crown-unit model shows no collision anywhere in the range. Strain after crimping rises with width, from 0.27 to 0.33 (bare 0.30); after expansion it is 0.52 to 0.68 (bare 0.66), within the 10% the crimp rule allows.
* Crush resistance and metal move together. Every shape at bare's strength or above needs about as much metal as bare: O3_24 (+9.4%, 98.5 kPa), O3_08 (+10.2%, 100.0 kPa), O3_12 (+15.0%, 100.6 kPa), O3_13 (+24.1%, 129.1 kPa). Side tapers remove the edge metal the crown bends with, so every shape with a taper longer than about 12 µm fails crush (30 to 84 kPa).
* Only O3_24 (118.7 µm wide, 38.5 µm shoulders, 10.3 µm taper) meets all three constraints. Its predicted slow-flow area is 2.70 mm², 20% below bare's 3.37 and 3% below R2's 2.78.
* R2 widened to 110 µm gets crush to 91.5 kPa with only +1.4% metal, 1.3% short of the limit. Rounded shoulders cost little strength per unit metal, because crown bending in the hoop direction loads the side faces, not the top corners.
* The shapes with the least slow flow (2.0 to 2.3 mm², long tapers) have 31 to 76 kPa crush resistance. Within these constraints the best slow-flow area round 3 can reach is about 2.6 to 2.7 mm².

## Choosing shapes for full evaluation

`opt/propose.py --round 3` applies the three constraints exactly to the screened shapes (each one was screened and crimped, so no model is needed for them) and runs qLogNEHVI (BoTorch) on the feasible ones. Objectives: least slow-flow area, from a Gaussian process on the calibrated screen values; and fewest platelets, from a Gaussian process over (width, shoulder, taper) fitted to every design in this space with at least 2 fixed-model seeds at the shared parcel weight, each with its mean's run-to-run variance as noise. Bare, F1 and R2 are points of the space at 100 µm, so the step 1 rerun gives the first platelet data, and round 3's full runs add to it.

How platelets were handled before any full run existed: at proposal time no fixed-model platelet result existed for any design (the step 1 rerun was still solving its flows), so there was nothing to fit. The platelet objective was left out and the proposal used slow-flow area alone. Platelets are measured in the full runs, and the winners are chosen on both.

With only O3_24 feasible, the screened pool could not fill a batch, so `opt/propose.py --round 3b` proposed new shapes from models of the screen. Gaussian processes on the 27 screened shapes model slow-flow area, crush resistance and metal (leave-one-out error: crush 2.7 kPa root mean square, 11.6 kPa at worst; metal 1.1 points; slow flow 0.06 mm²). In a 4,096-point Sobol pool, 85 shapes have at least 0.8 probability of meeting both the crush and metal limits (posterior spread plus leave-one-out error), and qLogNEI with both constraints picked 6 of them (`proposal_3b.json`, `opt/round3b_candidates.json`):

| Shape | Width, shoulder, taper (µm) | Predicted slow-flow area, full (mm²) | Predicted crush (kPa) | Predicted metal | Probability feasible |
|---|---|---|---|---|---|
| O3b_01 | 118.6, 48.9, 9.5 | 2.64 | 95.8 ± 2.9 | +7.1 ± 1.3% | 0.85 |
| O3b_02 | 115.4, 48.6, 0.0 | 2.68 | 99.6 ± 3.0 | +6.3 ± 1.3% | 0.99 |
| O3b_03 | 117.2, 49.4, 4.9 | 2.65 | 98.5 ± 3.0 | +6.9 ± 1.3% | 0.97 |
| O3b_04 | 118.1, 47.9, 4.1 | 2.67 | 101.8 ± 3.0 | +8.6 ± 1.3% | 0.86 |
| O3b_05 | 117.2, 45.6, 6.9 | 2.68 | 97.7 ± 2.9 | +7.4 ± 1.2% | 0.94 |
| O3b_06 | 117.5, 43.9, 6.4 | 2.69 | 99.8 ± 2.8 | +8.5 ± 1.2% | 0.89 |

They cluster near 115 to 119 µm wide with 44 to 49 µm shoulders and 0 to 10 µm tapers: R2 widened by about 17%, with a short taper at most. The feasible region is that narrow. O3b_05 was left out as a near copy of O3b_03 and O3b_06, which leaves 6 shapes for full evaluation: O3_24 and O3b_01, 02, 03, 04, 06. The 3b shapes were not screened. Their full runs give the standard crown test and the metal directly, and each one got the crimp test too.

## Full evaluation

Each of the 6 shapes got: medium-mesh pulsatile flow with the LAD waveform (Case A, 2 cycles, metrics from the last; `opt/evaluate.py fullflow`), the standard crown test (h 0.015 mm, 3 layers), the crimp test, and 5 platelet seeds with the fixed model (edge distance, reflecting walls), resting adhesion constant k_rs = 3.7e-5 m/s (Sorensen 1999, corrected on 14 December) and the shared parcel weight of 8 platelets per parcel (`opt/evaluate.py fullplatelets`, which builds the shared flow-field cache with `seeds.py --prepare 8` and then runs the seeds). Seeds are in `cfd/results/3_lad_waveform/fixed_model_medium/<shape>/seed1` to `seed5`, where `tools/fixed_model_summary.py` reads them. Seeds 4 and 5 ran for all 6 shapes at the same time as seeds 1 to 3: the workers had idle cores, so this cost no extra time and gave the winners their 5 seeds. Two dedicated 32-vCPU workers, 3 shapes each: flow 3.3 to 4.2 hours (three solves sharing a worker), seeds 2.5 to 2.9 hours each.

| Shape | Width, shoulder, taper (µm) | Slow-flow area (mm²) | Wall shear, mean (Pa) | Exposed wall below 0.4 Pa | Recirculation (mm³) | Platelets adhered, 5 seeds (mean ± SD) | Deposits per mm² | Crush (kPa) | Metal vs bare | Crimps to 1.1 mm | Strain after crimp / expand | Recoil (crimp test) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| O3b_01 | 118.6, 48.9, 9.5 | 2.56 | 0.688 | 18.0% | 0.00125 | 13,410 ± 455 | 4,198 | 93.0 | +6.7% | yes | 0.34 / 0.68 | 5.1% |
| O3b_03 | 117.2, 49.4, 4.9 | 2.57 | 0.682 | 18.0% | 0.00114 | 13,366 ± 459 | 4,195 | 93.2 | +6.1% | yes | 0.34 / 0.66 | 5.1% |
| O3b_02 | 115.4, 48.6, 0 | 2.59 | 0.672 | 18.3% | 0.00118 | 13,205 ± 335 | 4,154 | 97.0 | +5.8% | yes | 0.32 / 0.68 | 5.2% |
| O3b_04 | 118.1, 47.9, 4.1 | 2.60 | 0.674 | 18.2% | 0.00115 | 13,424 ± 599 | 4,137 | 96.4 | +7.8% | yes | 0.33 / 0.67 | 5.2% |
| O3_24 | 118.7, 38.5, 10.3 | 2.65 | 0.681 | 18.6% | 0.00141 | 13,979 ± 192 | 4,249 | 95.8 | +9.4% | yes | 0.33 / 0.68 | 5.1% |
| O3b_06 | 117.5, 43.9, 6.4 | 2.67 | 0.683 | 18.7% | 0.00136 | 13,784 ± 536 | 4,227 | 96.6 | +8.5% | yes | 0.33 / 0.65 | 5.2% |

Earlier medium-mesh LAD runs (flow is unaffected by the platelet fix): bare 3.37 mm² slow-flow area and 0.638 Pa wall shear, R2 2.78 mm² and 0.673 Pa. Crimp test: bare 0.30 / 0.66 strain, recoil 5.8%. Pressure drop is 11.35 to 11.37 Pa for every round 3 shape. The standard crown test gives 4.4 to 4.5% recoil for every round 3 shape (bare 5.0%).

* All 6 meet every constraint. The four 3b shapes predicted at 94 to 102 kPa came out at 93.0 to 97.0 kPa on the standard crown test; O3b_01 and O3b_03 clear bare's 92.7 kPa by only 0.3 to 0.5%, inside the screen's error.
* Slow-flow area is 21 to 24% below bare's earlier 3.37 mm² and 4 to 8% below R2's 2.78 mm².
* Platelets: the five 3b shapes cannot be told apart (pairwise Welch t-tests, p = 0.08 to 0.97, 15 tests with no correction). O3_24, with smaller shoulders and the longest taper, has 4 to 6% more platelets than O3b_01, O3b_02 and O3b_03 (p = 0.004 to 0.046, uncorrected). Platelet counts at k_rs = 3.7e-5 and parcel weight 8 are about 3 times the pre-fix numbers in `PROJECT_CONTEXT.md`, so only comparisons made with the same settings mean anything.
* The tables above are rebuilt by `python3 tools/build_tables.py round3` (from `cfd/`), which writes `screen_summary.csv` and `full_summary.csv`. On 18 December 2026 this corrected four rounded cells (O3b_03 and O3_24 slow-flow area and crimp recoil) and the p range above.
* 58 to 63% of adhered platelets sit on the luminal face and the rest on the strut sides (7,931 to 8,803 against 5,142 to 5,853).

## Winners

O3b_02 and O3b_01 are the two ends of the trade-off among the full runs. Neither beats the other on slow-flow area or platelets by more than the noise.

* O3b_02: 115.4 µm wide, 48.6 µm shoulders, no taper. This is R2 made about 15% wider. It has the fewest platelets (13,205 ± 335), 2.59 mm² slow-flow area, the largest crush margin (97.0 kPa, +4.6% over bare) and the least metal (+5.8%). With no taper it is also the simplest to make: no feature below 25 µm and no fillet.
* O3b_01: 118.6 µm wide, 48.9 µm shoulders, 9.5 µm taper to a 25 µm edge. It has the least slow-flow area (2.56 mm²), 13,410 ± 455 platelets, metal +6.7%, and crush 93.0 kPa, only 0.3% over bare.

Comparison with bare and R2 under the fixed model is not in this README: helper A's fixed-model results for them (same weight and kinetics) were not on any branch when this was written. `tools/fixed_model_summary.py` puts the round 3 shapes beside them once both are merged. Both winners were handed to the fatigue and whole-ring work (helper D) with commit afb049d (width code).

## Caveats

* The feasible region is narrow: every shape that meets the constraints is about 115 to 119 µm wide with 39 to 49 µm shoulders and a taper of 10 µm or less. Tapers long enough to cut slow flow further (O3_16, O3_23: about 2.05 mm²) fail crush by half or more.
* Crush margins of 0.3 to 0.5% (O3b_01, O3b_03) are within the crown model's own uncertainty: rerunning bare's screen gave 93.5 against round 1's 93.1 kPa, and screen-to-standard differences were up to 3%.
* The crown model has no contact. "No collision" means no strut passed more than 3 µm through a neighbour's mirror plane. The whole-ring model with contact (helper D) is the real check for wide struts.
* Platelets were not modelled when the 3b shapes were picked; the batch was chosen on slow-flow area with the crush and metal constraints. The winners were chosen on both objectives from the full runs.
* The widened flow geometry has radial side walls, while the CAD's walls lean slightly; metal is compared with bare rebuilt the same way (see Width code). Wall shear and slow-flow area depend on the luminal shape, which the builder reproduces at 100 µm.
* Workers used manifold3d 4.0.0. It changes the in-place reshaping by about 0.01 points of metal against round 1 (3.5.5).
* The first screen's result files were not pushed (a bug in the worker script's `git add`); every file was rebuilt from the complete JSON each job printed to its log, which was pushed. The script is fixed and the later runs pushed normally.
* Cost: about $60 of Blob compute for round 3 (3 workers for 1.2 to 1.6 hours, then 2 workers for about 7.5 hours).

