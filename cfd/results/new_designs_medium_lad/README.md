# Three follow-up strut designs (medium mesh, real LAD waveform, 5 seeds)

The 5-seed check (`../seeds_medium_lad/README.md`) showed that F1, F2 and H1 all cut platelet adhesion by about 40% against the bare strut, with no measurable difference between them. F2 and H1 differed mainly in the artery-wall flow: F2 has the least low-shear area once wall and strut surface are counted together, and H1 has the fewest deposits per mm² of stent. These three designs each try to push one of those results further. All use the `faired` design type, so no geometry code changed. The parameters are in `config/experiment.json`.

* T2_long_taper is F2 with a 60 µm cosine taper instead of 40 µm. The idea was that gentler slopes would cut low-shear area and recirculation further. The strut is narrower than 120 µm, so the crest sits at 94.7 µm instead of 100.6 µm, and the design has 60% less metal than bare.
* R2_big_round is F1 with 45 µm shoulders instead of 25 µm, which gives a nearly half-round top. The idea was to get closer to F2's flow while keeping most of the metal (9% less than bare).
* H2_round_bigfillet is H1 with 45 µm shoulders and a 50 µm base fillet instead of 25 µm and 30 µm. There are no corners anywhere, and the strut ramps more gently onto the artery wall. It has 7% more metal than bare.

Each design got a medium-mesh pulsatile CFD run (2 cycles, real LAD waveform), then 5 platelet seeds on that flow. Seed 1 is in `../platelet_comparison_medium_lad/<design>/`, and seeds 2-5 are in `../seeds_medium_lad/<design>/`. The tables come from `python3 new_designs_summary.py`, which writes `summary.csv` and `pairwise.csv` in this folder.

## Results

Adhered platelets are the mean ± SD over 5 seeds. Low-shear area counts both the exposed artery wall and the strut surface with TAWSS below 0.4 Pa.

| Design | Adhered | Deposits per mm² | Wall TAWSS (Pa) | Low-shear area, wall + strut (mm²) | Recirculation (mm³) | Metal vs bare |
|---|---|---|---|---|---|---|
| bare | 6,827 ± 930 | 1,813 | 0.638 | 3.37 | 0.00281 | 0% |
| F1 | 3,967 ± 702 | 1,102 | 0.650 | 3.09 | 0.00176 | −3% |
| F2 | 3,810 ± 412 | 1,296 | 0.689 | 2.03 | 0.00107 | −40% |
| H1 | 4,136 ± 518 | 1,005 | 0.704 | 2.41 | 0.00137 | +4% |
| R2 | 3,642 ± 400 | 1,090 | 0.673 | 2.78 | 0.00126 | −9% |
| H2 | 4,230 ± 690 | 1,005 | 0.750 | 1.86 | 0.00059 | +7% |
| T2 | 39,507 ± 1,532 | 16,808 | 0.742 | 1.39 | 0.00044 | −60% |

Pressure drop is 11.2-11.4 Pa for every design.

Pairwise comparisons below are the difference in means, with a bootstrap 95% CI over seeds and a Welch t-test p-value.

| Comparison | Adhered | Deposits per mm² |
|---|---|---|
| R2 vs bare | −47% (−54 to −40), p = 0.0006 | −40% (−48 to −31), p = 0.001 |
| R2 vs F2 | −4% (−16 to +8), p = 0.53 | −16% (−27 to −4), p = 0.055 |
| R2 vs H1 | −12% (−23 to 0), p = 0.13 | +8% (−6 to +24), p = 0.34 |
| H2 vs bare | −38% (−48 to −27), p = 0.001 | −45% (−53 to −35), p = 0.0006 |
| H2 vs F2 | +11% (−4 to +30), p = 0.28 | −22% (−33 to −8), p = 0.022 |
| H2 vs H1 | +2% (−12 to +21), p = 0.81 | 0% (−15 to +19), p = 1.0 |

## What the results show

R2 has the lowest mean adhesion of any design tested (−47% against bare), but its gap to F1, F2 and H1 is within the seed spread. Its flow is between F1 and F2: it cuts the combined low-shear area by 18% against bare, where F2 cuts it by 40%. It keeps 91% of the bare strut's metal, so it gets the full platelet benefit while removing little metal.

H2 is the best design for flow without losing metal. It has the highest wall TAWSS of any design (0.750 Pa), only 2.9% of the exposed wall below 0.4 Pa, the smallest combined low-shear area apart from T2 (1.86 mm², 8% below F2), and 79% less recirculation than bare. On platelets it ties H1 exactly. Part of its wall gain comes from the wider fillet covering 21% of the artery wall (H1 covers 12%), so the combined wall-plus-strut number is the fair one to compare with F2.

T2's flow results are the best of all designs, but its platelet result is not usable. Adhesion is about 10 times that of every other design, and consistent across all 5 seeds, so it is not noise. Checks so far:

* the CFD strut surface matches the STL to about 1 µm, and only 4 of 1,389 deposits sit inside the solid;
* near-strut velocities are normal or higher than bare's;
* free platelets pile up in the stent region (about twice the count of bare at the end of the run, with a third as many leaving downstream), though the flow there is not slower.

That pattern points to the platelet model's interpolation or removal logic interacting with this low, gently sloped shape, not to biology. T2's flow metrics (from OpenFOAM) can be trusted. Its platelet numbers should not be reported until the tracking issue is found. Its crest is also 6 µm lower than the others, so part of its flow gain comes from height.

## Bottom line

None of the three new designs clearly beats F1, F2 or H1 on platelet adhesion. Every faired shape sits at 38-47% below bare, and the remaining differences are inside the 11-18% seed spread. On flow, H2 improves on H1 and edges past F2 while adding metal instead of removing it, and R2 gets most of the platelet benefit with little metal lost. For the project, H2 is the strongest all-round candidate if strut strength matters, and F2 or R2 if a lighter strut is acceptable. Radial strength is not modelled, so that trade-off needs a structural check or a literature argument.

The raw OpenFOAM fields and `frames.npz` files are not kept.
