# Optimizer round 1: strut shapes around H2

Round 1 searched for strut cross-sections that beat H2 (45 µm rounded shoulders and a 50 µm base fillet). It used multi-objective Bayesian optimization in two steps: a fast screen of many shapes, then full runs of the eight the optimizer picked. Run on 5 and 6 December 2026 on 8 cloud computers.

## What was varied

Three numbers, with the edge thickness of any taper held at 25 µm, the smallest feature taken as cuttable by laser and electropolishing (`opt/designs.py`):

* shoulder radius, 20 to 50 µm (H2: 45);
* base fillet radius, 20 to 60 µm (H2: 50);
* side taper length, 0 to 40 µm (H2: 0).

A shape with both a rounded shoulder and a taper uses the thinner of the two profiles at each point (`style: combo` in `pipeline/geometry.py` and `strength/crown_fea.py`).

## Step 1: screen

The 7 existing designs and 25 new shapes spread over the ranges (a scrambled Sobol sequence) each got a steady blood-flow run at mean flow on the coarse mesh and a coarse crown strength test, about 12 minutes per shape (`opt/evaluate.py screen`). 14 of the 25 new shapes finished; the rest failed or hung in the strength test. Results are in `screen/`.

On the 7 existing designs, the screen's slow-flow area ranked them exactly as the full runs do (Spearman 1.0, Pearson 0.999), and its crush resistance was within 4% of the standard strength test.

## Step 2: batch selection and full runs

`opt/propose.py` fitted Gaussian-process models (BoTorch) to the screen and to the full-run platelet counts of the existing designs, then chose 8 screened shapes with qLogNEHVI. The goals were less slow flow, fewer platelets and more crush resistance. The hard limits were crush resistance at least bare's and metal at most 10% above bare. The choice and the model fits are in `proposal.json`.

Each of the 8 got the full pipeline (`opt/evaluate.py full`): pulsatile flow on the medium mesh with the real LAD waveform, 3 platelet runs, and the standard crown strength test. 7 finished. O1_09 (a pure H2-style shape with no taper) stalled in its flow run and was stopped after 10 hours with no result.

## Results against H2

H2's numbers are its full-run results: slow-flow area 1.86 mm², 4,230 ± 690 platelets (5 runs), 1,005 platelets per mm² of stent, crush resistance 233 kPa, metal +6.6% against bare.

| Shape | Shoulder, fillet, taper (µm) | Slow-flow area | Platelets (3 runs) | Platelets per mm² | Crush resistance | Metal vs bare |
|---|---|---|---|---|---|---|
| O1_15 | 26, 60, 37 | 1.04 mm² (−44%) | 4,992 ± 406 (+18%, p = 0.10) | 832 (−17%) | 278 kPa (+19%) | −0.5% |
| O1_17 | 35, 58, 28 | 1.16 mm² (−38%) | 4,251 ± 168 (0%, p = 0.95) | 774 (−23%) | 266 kPa (+14%) | +4.5% |
| O1_05 | 43, 56, 19 | 1.33 mm² (−29%) | 5,490 ± 719 (+30%, p = 0.07) | 1,240 (+23%) | 261 kPa (+12%) | +7.2% |
| O1_01 | 37, 50, 39 | 1.34 mm² (−28%) | 3,829 ± 388 (−9%, p = 0.33) | 743 (−26%) | 206 kPa (−12%) | −10.5% |
| O1_03 | 29, 52, 21 | 1.62 mm² (−13%) | 5,228 ± 690 (+24%, p = 0.11) | 1,177 (+17%) | 232 kPa (0%) | +4.4% |
| O1_25 | 40, 44, 13 | 1.85 mm² (0%) | 4,206 ± 492 (−1%, p = 0.96) | 1,010 (+1%) | 199 kPa (−14%) | +2.1% |
| O1_14 | 30, 38, 8 | 2.19 mm² (+18%) | 4,607 ± 213 (+9%, p = 0.31) | 1,132 (+13%) | 180 kPa (−23%) | +3.4% |

Percentages are against H2; p is a Welch t-test on platelets stuck per stent slice against H2's 5 runs. All seven are well above bare's crush resistance (92.7 kPa) and below bare's platelet count (6,827). `full_summary.csv` has every column, and `full_runs/` has the per-shape flow metrics, platelet summaries and strength results.

## Best candidate

O1_17 (35 µm shoulders, a 58 µm base fillet and a 28 µm side taper) is the best all-round shape of the round. Against H2 it has:

* 38% less slow-flow area on wall and strut (1.16 against 1.86 mm²), with wall shear 0.766 against 0.750 Pa and 29% less backward flow;
* the same platelet count (4,251 against 4,230, p = 0.95) and 23% fewer platelets per mm² of stent;
* 14% more crush resistance (266 against 233 kPa);
* less extra metal (+4.5% against +6.6%).

O1_15 has the biggest flow and strength gains (44% less slow flow, 19% more crush resistance, no extra metal), but its platelet mean is 18% above H2's. That difference is not significant with 3 runs (p = 0.10), so O1_15 and O1_17 are both worth carrying into round 2.

The pattern across the round is consistent: a large base fillet (about 55 to 60 µm) combined with a side taper of about 25 to 40 µm gives the least slow flow, and the fillet keeps crush resistance high even with the taper.

## Caveats

* Each shape has one flow run and 3 platelet runs. Platelet differences under about 15% between shapes can't be separated with this many runs.
* All of these shapes have base fillets, which end in a 10 µm lip at the artery wall. As far as I know, electropolishing cannot make a concave fillet, so fabrication is an open question for every shape in this round. Filled crowns may also limit crimping, which the model doesn't test.
* The strength test is one flattened crown unit, and there is no fatigue test.
* Large fillets cover more of the artery wall (5.3 mm² exposed for O1_17 against 7.0 mm² for bare), which is why slow-flow area counts wall and strut together.

## Cost

About $45 on 8-core cloud computers: roughly $15 for the screen and $30 for the full runs. An earlier screen attempt on 5 December was lost when 6 computers were deleted before their results were copied off.
