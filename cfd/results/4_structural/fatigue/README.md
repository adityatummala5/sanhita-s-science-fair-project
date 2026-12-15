# Pulsatile fatigue (Goodman analysis): bare, F1, R2 and the round-3 finalists

Can each strut shape survive 10 years of heartbeats (about 4 × 10^8 cycles) once it has been crimped, expanded and left in the artery? This folder has the answer for bare, F1_rounded, R2_big_round and the two round-3 finalists, O3b_02 (R2's cross-section widened to 115.4 µm) and O3b_01 (118.6 µm wide, 48.9 µm shoulders, 9.5 µm taper to a 25 µm edge), from a Goodman analysis on the crown unit.

Short answer: none of the five clears a fatigue safety factor (SF) of 1 at the worst 0.1% of its metal under hypertensive loading, and in the realistic case they are within 6% of each other. In that case (stent inside a compliant artery) the worst 0.1% of the metal has SF 0.89 to 0.94. The crown-unit model puts the stent's residual stress from crimping and expansion close to the tensile strength at the inside of each crown, and that mean stress, not the heartbeat, uses up most of the margin. Cycling alone, ignoring mean stress, gives SF 1.5 to 1.9 at the same 0.1%. Forcing the stent through the full diameter change of a native (unstented) artery, the deliberately harsh bound, gives SF 0.19 for bare, F1 and R2 and 0.16 for the two wider finalists.

## Method

Model: `cfd/strength/fatigue.py`, the crown unit of `crown_fea.py` (half crown, one arm, half crown, mirror planes at the crown tips, flattened), CalculiX 2.21 with large deformation and plasticity, 10-node tetrahedra. Material is L605 cobalt-chromium as in `crown_fea.py` (elastic modulus 243 GPa, yield 552 MPa, linear hardening in true stress). The FDA (Food and Drug Administration) guidance asks for the whole stress history, so every run goes through the full sequence in one job:

1. crimp from 3.2 to 1.1 mm;
2. expand to 3.4 mm;
3. deploy: release inside the artery at diastolic pressure (80 mmHg, millimetres of mercury);
4. three cycles diastole (80 mmHg) to systole (160 mmHg) and back. The last systole and diastole give the stresses. The ring's hoop force and diameter repeat to five digits from the first cycle on in the artery case, so the response has settled (shakedown).

The heartbeat is applied two ways.

* Stent in a compliant artery ("vessel"). The artery is a linear spring on the ring's hoop motion, with 6% diameter change per 100 mmHg and an unstented diameter of 3.0 mm at 80 mmHg. Per crown unit the hoop force is F = R L [(P - P_dia) - (D / D_v - 1) / C], with R the mean strut radius, L the stent length per ring, C the compliance and D_v the artery diameter. The artery, stretched by the stent, squeezes it at diastole, and blood pressure pushes it open at systole. The stented segment then moves 0.47 to 0.66% in diameter per beat, a seventh to a tenth of the native artery's 4.8%. Schmidt et al. (2024) measured a stented mock artery at about a tenth of the unstented compliance, so the ratio is plausible.
* Native diameter change forced ("disp"). From the deployed diastolic state, the ring's diameter is cycled by 4.8% (6%/100 mmHg × 80 mmHg), as if the stent were as compliant as the artery. This is an upper bound and not physical. At systole the ring has to be pulled open (hoop force +0.14 N for bare), which an artery cannot do to a stent.

Mean and alternating stress at every node: the stress tensors at the last systole (A) and diastole (B) give a mean tensor (A + B) / 2 and an alternating tensor (A - B) / 2. The primary method is the tensor method of Marrey et al. (2018): mean stress = largest principal value of the mean tensor, stress amplitude = largest absolute principal value of the alternating tensor. Marrey et al. (2018) found it about 35% more conservative than the scalar method and better at predicting the fractures they saw. Two other methods are also reported in `summary.csv`: the scalar maximum-principal method of Marrey et al. (2006) and von Mises equivalents (as Xu et al. 2016 used).

Goodman safety factor per node: 1 / SF = sigma_a / S_e + max(sigma_m, 0) / S_u, with a compressive mean stress given no credit.

* Fatigue (endurance) limit S_e = 207 MPa stress amplitude at 4 × 10^8 cycles, fully reversed (load ratio R = -1). Marrey et al. (2006) measured it on 125 µm annealed L605 wire in saline at 37 °C.
* Tensile strength S_u = 1,449 MPa, a true stress, from the same paper. The model's stresses are true (Cauchy) stresses, so the true tensile strength is the consistent choice. Marrey et al. (2006) used this same pair.

Because the crown-tip value grows with mesh refinement (see `docs/PROJECT_CONTEXT.md`), each design is reported by the worst single node and by the SF exceeded by all but the worst 0.1% (and 1%) of metal volume.

Loading choices and where they come from:

* 80/160 mmHg. ASTM F2477 itself is paywalled, and its public scope page gives no numbers. Schmidt et al. (2024), who test to F2477-23, write that "a hypertonic situation of 160 to 80 mmHg ... is relevant", and that 10 years "equals 380 to 400 mio load cycles".
* 6% per 100 mmHg compliance. Marrey et al. (2006) calibrated their artery to "a physiologically relevant coronary arterial distension of 6%" over about 100 mmHg. Schmidt et al. (2024) used mock vessels of 5 to 7%/100 mmHg and quote a native human range of 2.5 to 9.3%/100 mmHg.
* The FDA guidance (2010) gives no pressures, compliance or minimum safety factor. It asks for the full stress history, a Goodman analysis from the stress analysis's mean and alternating stresses, a stated stress measure and a mesh refinement study, all of which are here.

## Results

Standard mesh (15 µm elements, 3 layers), 80/160 mmHg, S_e 207 MPa, S_u 1,449 MPa, tensor method:

| Design | Case | Diameter change per beat | SF, worst node | SF, all but worst 0.1% | SF, all but worst 1% | SF, cycling alone, 0.1% | Metal with SF < 1 |
|---|---|---|---|---|---|---|---|
| bare | artery | 0.54% | 0.34 | 0.92 | 2.46 | 1.83 | 0.13% |
| F1 | artery | 0.58% | 0.19 | 0.94 | 2.41 | 1.73 | 0.13% |
| R2 | artery | 0.66% | 0.18 | 0.90 | 2.26 | 1.54 | 0.16% |
| O3b_02 | artery | 0.47% | 0.19 | 0.89 | 2.46 | 1.86 | 0.14% |
| O3b_01 | artery | 0.47% | 0.16 | 0.90 | 2.50 | 1.82 | 0.15% |
| bare | native forced | 4.8% | 0.09 | 0.19 | 0.43 | 0.20 | 9.7% |
| F1 | native forced | 4.8% | 0.05 | 0.19 | 0.44 | 0.21 | 8.7% |
| R2 | native forced | 4.8% | 0.05 | 0.19 | 0.45 | 0.21 | 7.4% |
| O3b_02 | native forced | 4.8% | 0.04 | 0.16 | 0.39 | 0.18 | 10.1% |
| O3b_01 | native forced | 4.8% | 0.04 | 0.16 | 0.39 | 0.17 | 9.6% |

What sets the number:

* In the artery case 57 to 81% of the worst 0.1% of metal is limited by mean stress rather than amplitude, which is why the cycling-alone SF is about twice the Goodman SF. The worst nodes sit on the inner edge of each crown, where crimping to 1.1 mm and expanding to 3.4 mm leave plastic strain above 2 (the known crown-tip hot spot) and a residual tensile stress near the true tensile strength.
* R2 has the largest stress amplitude (99.9th percentile 135 MPa against bare's 113 MPa), in line with its 2.4 times higher peak elastic stress per unit force in the strength test. Its thinner, rounder strut also lets the stented segment move a little more per beat (0.66% against 0.54%). Its Goodman SF at 0.1% is 3% below bare's, which is inside the method's uncertainty.
* The two finalists are stiffer, so the stented segment moves less per beat (0.47%) and their stress amplitude is back to bare's (99.9th percentile 112 to 114 MPa). Their SF at 0.1% (0.89, 0.90) is within 3% of bare's; the share limited by mean stress rises to 80%. Widening R2 therefore undoes R2's small fatigue penalty in the artery case.
* Under a forced diameter change the wider struts strain more (99.9th-percentile amplitude 1,160 to 1,190 MPa against bare's 1,010 MPa), so the finalists drop to SF 0.16 there, 14 to 16% below bare.
* In the native-forced case the stress amplitude reaches 1,000 MPa at the 99.9th percentile, well past yield, so this is low-cycle plastic fatigue and a Goodman diagram does not strictly apply. All three fail by a wide margin.

Mesh check (bare, 20 µm / 2 layers, 15 µm / 3 layers, 10 µm / 4 layers; 25,485, 57,771 and 149,247 nodes):

| Case | SF, all but worst 0.1% | SF, all but worst 1% | SF, worst node |
|---|---|---|---|
| artery | 0.96 / 0.92 / 0.97 | 2.39 / 2.46 / 2.50 | 0.39 / 0.34 / 0.29 |
| native forced | 0.18 / 0.19 / 0.19 | 0.42 / 0.43 / 0.44 | 0.09 / 0.09 / 0.08 |

The 0.1% and 1% values change by under 5% between meshes. The worst-node value keeps falling with refinement, as expected at the crown-tip singularity, so it is not used to compare designs.

Sensitivity to the material numbers (artery case, SF at 0.1%):

* engineering tensile strength 1,103 MPa instead of the true 1,449 MPa: 0.78 / 0.79 / 0.78 / 0.77 / 0.76;
* the 10^7-cycle fatigue limit of 407 MPa with true tensile strength 1,522 MPa (Marrey et al. 2018): 1.21 / 1.22 / 1.20 / 1.17 / 1.14;
* scalar maximum-principal method instead of the tensor method: 1.21 / 1.21 / 1.18 / 1.14 / 1.14; von Mises: 1.08 / 1.08 / 1.00 / 1.00 / 1.00.

(Order: bare / F1 / R2 / O3b_02 / O3b_01.) So whether the realistic case lands just under or just over SF 1 depends on the stress measure and the material data. The ranking (all five within about 6%) does not.

## Files

* `summary.csv`, `safety_factors.json`: every number above, plus the scalar and von Mises methods and the stress percentiles, for every run.
* `goodman_vessel.png`, `goodman_disp.png`: Goodman diagrams, every node of each design on the standard mesh (axes clipped; the count of nodes off the chart is printed on each panel).
* `<design>_<case>_<mesh>.json`: the run's settings and results (deployed diameter, diameter change per beat, spring stiffness, loads, worst node).
* `<design>_<case>_<mesh>_worst2pct_nodes.npz`: per-node coordinates, volume weight, mean and alternating stress (all three methods), alternating strain and plastic strain for the 2% of metal nearest failure.
* The full per-node files and solver logs are on the temporary branches `blob/s12-tmp-fatigue-w1` (bare, F1, R2; about 25 MB) and `blob/s12-tmp-ring-w2c` (finalists), not merged.

To rerun: `python3 strength/fatigue.py --design bare --mode vessel` then `--mode disp` (run from `cfd/`, needs gmsh and ccx), then `python3 strength/summarize_fatigue.py --runs <out> --se 207 --su 1449 --out results/4_structural/fatigue`. Each standard-mesh run took 25 to 35 minutes on 4 threads.

## Caveats

* Crown unit, not the whole stent: flattened, mirror planes at the crown tips, no connectors, no bending of the stent. The FDA guidance asks for radial dilation in a bent artery (15 mm radius) for coronary stents. Bending is not modelled.
* The artery is a linear spring with one compliance, not a hyperelastic wall with contact. The mean stress comes mostly from the stent's own residual stress, so the artery model mainly sets the small amplitude.
* Crimping to 1.1 mm then expanding to 3.4 mm puts plastic strain above the fracture strain at the crown tips in every design, bare included (as in the crimp test). The fatigue result inherits that hot spot. A smoother crown (larger inner radius) would probably matter more for fatigue than the strut cross-section does.
* The fatigue limit comes from rotary-beam wire tests, not the laser-cut, electropolished tubing a stent is made from. The FDA guidance asks that material data match the as-implanted condition, and this data does not.
* Hardening in the model is linear in true stress up to 1,544 MPa (from the data-sheet tensile strength), slightly above the 1,449 MPa true tensile strength used in the Goodman line. A few nodes therefore carry mean stress above S_u.
* Normotensive loading (80/120 mmHg) would halve the amplitude in the artery case. Since that case is mostly mean-stress limited, its SF would rise only modestly. Not run.

## Sources

* FDA Center for Devices and Radiological Health. Non-Clinical Engineering Tests and Recommended Labeling for Intravascular Stents and Associated Delivery Systems. Guidance, 18 April 2010, sections III, IV.A.3, IV.B.8 to IV.B.11. https://www.fda.gov/media/71639/download (read via https://web.archive.org/web/2024id_/https://www.fda.gov/media/71639/download)
* ASTM F2477-24, Standard Test Methods for in vitro Pulsatile Durability Testing of Vascular Stents, scope only. https://store.astm.org/f2477-24.html
* Schmidt W, Brandt-Wunderlich C, Kamke F, Schwerdt C, Kaminsky J, Behrens P, Schmitz K-P, Grabow N. Pulsatile fatigue testing of arterial stents with radially applied load. Curr Dir Biomed Eng 2024;10(4):551-554. https://doi.org/10.1515/cdbme-2024-2135
* Marrey RV, Burgermeister R, Grishaber RB, Ritchie RO. Fatigue and life prediction for cobalt-chromium stents: a fracture mechanics analysis. Biomaterials 2006;27:1988-2000. https://www2.lbl.gov/ritchie/Library/PDF/Cordis-Biomaterials.pdf
* Marrey R, Baillargeon B, Dreher ML, Weaver JD, Nagaraja S, Rebelo N, Gong XY. Validating fatigue safety factor calculation methods for cardiovascular stents. J Biomech Eng 2018;140(6):061001. https://pmc.ncbi.nlm.nih.gov/articles/PMC6352986/
* Xu J, Yang J, Huang N, Uhl C, Zhou Y, Liu Y. Mechanical response of cardiovascular stents under vascular dynamic bending. Biomed Eng Online 2016;15(Suppl 1):21. https://pmc.ncbi.nlm.nih.gov/articles/PMC4761418/
