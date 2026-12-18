# Validation of the platelet model against published experiments

Two checks of the fixed platelet model (`pipeline/platelets.py`: edge distance, reflecting struts, Sorensen et al. 1999 kinetics) on 14 December 2026, run by Blobbert (helper B) on Blob cloud computers. Driver code is in `cfd/validation/`.

1. Kolandaivelu et al. 2011: thin (81 µm) against thick (162 µm) bare-metal stent struts in a collagen-coated flow loop. Done; results below.
2. Karino and Goldsmith 1979: platelet adhesion along a collagen-coated tube downstream of a sudden expansion, at 20% hematocrit (the 0% runs did not finish).

While reading the kinetics source for this work, the project's resting adhesion constant turned out to be 10 times too low. `platelets.py` had k_rs = 3.7e-6 m/s. Sorensen's fitted value is 3.7 × 10⁻³ cm/s = 3.7e-5 m/s (Sorensen 2002 dissertation, p. 48, which is the 1999 Part II paper as a chapter). The activated constant k_as = 4.6e-5 m/s was right. Blobbert changed the default to 3.7e-5 (commit d92d6da). Both values were run here.

## 1. Thin against thick struts (Kolandaivelu et al. 2011)

### Paper

Kolandaivelu K, Swaminathan R, Gibson WJ, Kolachalama VB, Nguyen-Ehrenreich KL, Giddings VL, Coleman L, Wong GK, Edelman ER. Stent thrombogenicity early in high-risk interventional settings is driven by stent design and deployment and protected by polymer-drug coatings. Circulation 2011;123(13):1400-1409. Read at https://pmc.ncbi.nlm.nih.gov/articles/PMC3131199/ and its supplement (NIHMS280987-supplement-1.pdf).

What they did and measured:

* Modified Chandler loop: silicone tubing 3.18 mm inside diameter, pulsatile "coronary-like" flow with a 200 mL/min peak. The paper gives no mean flow or waveform. The 2.5 cm stented segment was coated with type I collagen.
* Fresh porcine blood without anticoagulant drugs (citrate, then recalcified), 4 minutes of flow.
* Bare-metal stents of the same design: thin struts 81 × 81 µm (MULTI-LINK VISION) and thick struts 162 × 81 µm (thickness × width), 3.0 × 12 mm, n = 8 per group.
* Readout: lactate dehydrogenase (LDH) from cells stuck in the stented segment (platelets and other cells, struts and wall together), normalized to the thin stent.
* Result: thick 1.49 ± 0.20 against thin 1.00 ± 0.15, p < 0.001.
* Their 2D steady flow model (COMSOL, Carreau blood, 3.0 mm lumen, Reynolds number 242): thick struts had 3.6 times the downstream and 1.4 times the upstream recirculation area.

### Our setup

* Geometry: the project's bare stent (`cad/original/stent fr.stl`), 120° two-ring sector, with struts scaled radially to 81 µm and 162 µm thick (`type: thick`, `added_um` -19 and +62; config `cfd/validation/kolandaivelu2011.json`). Strut width stays 100 µm (theirs is 81 µm). Both stents keep the pipeline's 10% embedding, so they stand 71 and 152 µm into the lumen.
* Our lumen is already 3.18 mm across, the same as their tubing.
* Flow: medium mesh (7.5 µm cells at the struts; 0.60 and 0.78 million cells), Carreau blood, two cycles of pulsatile flow. The inlet waveform is the project's LAD waveform shape rescaled to a 200 mL/min peak and a 111 mL/min mean. 111 mL/min is the flow that gives their Reynolds number of 242 in a 3.0 mm tube (viscosity 0.00345 Pa·s, density 1060 kg/m³). A steady run at 111 mL/min was also made for the recirculation comparison.
* Platelets: 1.8 s (two cycles), seed annulus from r = 1.38 mm (50 µm inside the thick strut tip, the same for both designs), parcel weight W = 40 platelets for every run in this case. W was picked for this case alone: it has about 5 times the stent cases' platelet flux, so each seed ran in about 65 minutes on one core and kept the adhered parcels in the hundreds (700 to 1,100 per run at k_rs = 3.7e-5).
* Two wall conditions:
  * Inert wall, exactly the main project setup (`pl.simulate`). Deposits are on the struts only.
  * Reactive (collagen) wall, as in the experiment, using `validation/vplatelets.py`. This is the same step loop with wall deposits recorded on the wall. A short run with the reactive wall off reproduced `pl.simulate` deposit for deposit (`kolandaivelu2011/equivalence_check/equivalence.json`). Only 5 deposits were in that short run, but the random number streams stayed identical.
* Seeds: 5 per design at k_rs = 3.7e-5 for both walls, 3 per design at the old 3.7e-6 with the inert wall. Statistics are mean ± SD over seeds and Welch's t-test.

### Results

Platelets in the stented segment after 1.8 s (`kolandaivelu2011/comparison.json`, per-seed rows in `krs_*/seeds.csv`):

| Model | Thin, 81 µm | Thick, 162 µm | Thick / thin | p |
|---|---|---|---|---|
| Paper (LDH, normalized) | 1.00 ± 0.15 | 1.49 ± 0.20 | 1.49 | < 0.001 |
| k_rs 3.7e-5, inert wall (struts plus aggregates) | 30,408 ± 1,079 | 48,056 ± 1,050 | 1.58 | 5e-9 |
| k_rs 3.7e-5, reactive wall (struts, aggregates and stented wall) | 71,936 ± 2,733 | 92,984 ± 3,442 | 1.29 | 7e-6 |
| k_rs 3.7e-6, inert wall, 3 seeds | 8,720 ± 1,184 | 12,320 ± 2,608 | 1.41 | 0.12 |

Where the difference comes from (k_rs 3.7e-5, inert wall, means of 5 seeds):

* Luminal faces: 11,168 against 12,000 platelets, about the same.
* Strut sides: 16,928 against 32,120 platelets (1.9 times). The thick strut's side area is 2.1 times larger (2.19 against 4.65 mm²).
* Per mm² of exposed strut, thick struts collect 6% fewer platelets (7,936 against 7,441 per mm²). The wetted strut area ratio is 1.67, the same as for the paper's struts (81 + 2 × 81 against 81 + 2 × 162 µm of exposed perimeter).
* With the reactive wall, deposition on the stented wall is the same for both designs (44,544 ± 2,425 against 42,984 ± 2,458, p = 0.34). The wall adds the same amount to both, so the ratio falls to 1.29.

Recirculation (reversed axial flow volume in the stented region plus 1 mm, `kolandaivelu2011/recirculation.json`):

| | Thin | Thick | Thick / thin | Paper (2D area) |
|---|---|---|---|---|
| Steady, total (mm³) | 0.00187 | 0.00761 | 4.1 | |
| Steady, downstream of struts | 0.00060 | 0.00191 | 3.2 | 3.6 |
| Steady, upstream of struts | 0.00048 | 0.00156 | 3.2 | 1.4 |
| Pulsatile mean flow, total | 0.00188 | 0.00786 | 4.2 | |

Wall shear stress on the stented wall (pulsatile, time-averaged) was 1.59 Pa for thin and 1.29 Pa for thick struts. Low-shear area (below 0.4 Pa) was 7.6% and 15.4% of the stented wall.

### Verdict

* The direction and size of the strut-thickness effect match. With the project kinetics and the project's inert wall, thick struts collect 1.58 times as many platelets as thin struts, against 1.49 ± 0.20 measured. The old k_rs gives 1.41 (not significant with 3 seeds).
* The match comes almost entirely from the extra strut side area, not from the larger recirculation. Per mm² of strut, thick struts collect slightly fewer platelets. The model has no mechanism (agonist build-up, shear activation, a thrombus growing in slow flow) that would make slow flow raise deposition per area within 1.8 s.
* With a reactive wall, which is closer to the experiment, the predicted ratio drops to 1.29, below the measured 1.49 (the gap, 0.20, equals the SD of the measured thick group). The model gives the wall the same deposition behind both strut sizes. The paper links the extra clot to recirculation behind thick struts, which our model does not reproduce.
* Downstream recirculation grows 3.2 times, close to their 3.6. Upstream recirculation grows 3.2 times against their 1.4. Our "upstream/downstream" split assigns each reversed-flow cell to the nearest strut face that points against or with the flow. That split is crude in 3D, where most strut arms run at 18° to the axis, so the upstream number is the least trustworthy.

### Caveats

* LDH measures all adherent cells after 4 minutes, including thrombus. Our model counts platelets that touch a surface in 1.8 s. Only the ratio is compared.
* The loop waveform is not published. Ours uses the paper's peak and a mean taken from their Reynolds number.
* Our struts are 100 µm wide (theirs 81 µm) and embedded 10% in the wall. Their stents sat in silicone tubing.
* Porcine blood without anticoagulant drugs. The kinetic constants come from human blood over collagen with heparin.
* The reactive wall in our model uses the strut constants for collagen, with no saturation.

## 2. Sudden expansion (Karino and Goldsmith 1979)

### Sources

* Karino T, Goldsmith HL. Adhesion of human platelets to collagen on the walls distal to a tubular expansion. Microvasc Res 1979;17:238-262. Only the abstract was readable (https://www.sciencedirect.com/science/article/pii/S0026286279800023). The full text is paywalled.
* Sorensen EN. Computational simulation of platelet transport, activation, and deposition. PhD dissertation, University of Pittsburgh, 2002 (https://d-scholarship.pitt.edu/9709/). Chapter 3 is the 1999 Part II paper (Sorensen EN, Burgreen GW, Wagner WR, Antaki JF. Ann Biomed Eng 1999;27:449-458). Chapter 4 replots and simulates Karino and Goldsmith. Conditions below are from its Table 7 (p. 67) and pages 66-68.
* The measured profiles were digitized from Sorensen's replotted figures by a research helper (about ±3% reading error): `karino_goldsmith1979/digitized_sorensen2002.csv`. They are Sorensen's replots, not the original figures.

What Sorensen 1999 validated against: parallel-plate flow of whole blood over collagen (Wagner and Hubbell 1990, J Lab Clin Med 116:636, 1000/s, 75 s, the training case; Hubbell and McIntire 1986 and Alevriadou et al. 1993 as test cases). Deposition there reaches or passes a full monolayer within 75 s, and the heparin case is about 15 monolayers of thrombus, so it does not suit a model without saturation or growth. No later backward-facing step data with short-exposure platelet counts turned up: Taylor et al. 2014 and 2016 measured thrombus size by MRI over 10 to 90 minutes. The Karino and Goldsmith expansion is the best short-exposure case: single platelets, 1 to 6% of a monolayer, no aggregation.

### Experiment

* A 0.917 mm tube opening into a 3.00 mm collagen-coated glass tube (step 1.04 mm). Reynolds number 38 in the small tube.
* Washed human platelets (Sorensen used 4.5 × 10⁸ resting and 0.5 × 10⁸ activated per mL) with red cells at 0% or 20% hematocrit, apyrase, no plasma proteins, 1 minute.
* Viscosity 0.00110 Pa·s (0%) and 0.00230 Pa·s (20%), that is 0.0110 and 0.0230 poise, mean inlet velocity 4.3 and 9.0 cm/s. With density 1,050 kg/m³ and the 0.917 mm tube these give Re 38, and they are the values `validation/karino_goldsmith.py` uses.
* At 20% hematocrit: reattachment at 5.0 mm, adhesion peaks at about 4.0 per 1000 µm² at z = 2 to 3 mm, falls to a minimum of 2.0 at the reattachment point, then levels off at 2.5 to 2.7 downstream.

### Our setup

* Flow: axisymmetric 5° wedge (`validation/karino_goldsmith.py`), 1.5 mm of small tube with a parabolic inlet, 25 mm of large tube, 122,040 cells, steady Newtonian simpleFoam.
* Platelets: a tracker for this geometry using the project model's transport and adhesion rules (same diffusivity formula, 3 µm reaction layer, adhesion probability 1 - exp(-k dt / δ)), dt = 2 ms, 60 s. Activation and aggregation were off: the suspension had no plasma proteins, apyrase blocked ADP, and Sorensen also switched both off. The tube starts full of platelets. Parcels carry importance weights so that half sit near the collagen wall or in the outer 40 µm of the inlet.
* Adhesion constants run: 3.7e-5 m/s (project), 3.7e-6 (old), and 1e-7, close to Sorensen's own fit for this protein-free suspension (1.0 × 10⁻⁵ cm/s at 20% hematocrit, p. 81).

### Results

Flow: our reattachment length is 3.74 mm (Reynolds number 38). The measured length is 5.0 mm at 20% hematocrit; Sorensen's own flow solution gave 4.4 mm. Wall shear rate far downstream is 6.6/s.

Adhesion along the collagen tube at 20% hematocrit after 60 s, divided by each profile's own plateau (mean over z = 10 to 18 mm). Profiles are in `karino_goldsmith1979/seeds/hct20_*_seed1/profile.csv` (0.5 mm bins, 735 to 769 deposited parcels per bin on the plateau for the two higher constants, 331 for the lowest).

| | At the step | Peak (position) | Minimum (position) | Plateau, per 1000 µm² |
|---|---|---|---|---|
| Measured | 0.61 (z = 0) | 1.52 (2 to 3 mm) | 0.75 (4.5 to 5 mm) | 2.65 |
| k_rs 3.7e-5 (project) | 0.37 (z = 0.25 mm) | 1.64 (2.25 mm) | 0.65 (3.75 mm) | 13.7 |
| k_rs 3.7e-6 (old) | 0.34 | 1.44 (1.75 mm) | 0.68 (3.75 mm) | 13.1 |
| k_rs 1e-7 (Sorensen's fit for this suspension) | 0.53 | 1.10 (7.75 mm) | 0.55 (3.75 mm) | 5.8 |

### Verdict

* Shape: with the project constant the model reproduces the measured pattern: a peak inside the vortex at 1.6 times the plateau (measured 1.5), a dip to 0.65 at reattachment (measured 0.75), then a flat plateau. The dip sits at our reattachment point (3.74 mm) rather than the measured 5.0 mm because our flow reattaches earlier. Relative to each reattachment length the peak is in the same place (0.60 here, 0.4 to 0.6 measured).
* The old constant gives nearly the same shape (peak 1.44): at this low shear, deposition is limited by transport to the wall more than by the constant. The lowest constant flattens the peak away (1.10), so the peak only appears when adhesion is fast enough to be transport-limited.
* Magnitude: the model over-predicts the plateau 5 times (13.7 against 2.65 per 1000 µm²). That is expected: Sorensen had to lower his whole-blood constants about 1000 times for this protein-free suspension. Even our lowest constant gives 5.8.
* Unexplained factor: at the lowest constant, adhesion is reaction-limited, so the plateau should be close to k × C × t = 3.0 per 1000 µm². We get 5.8. The tracker matches k × C × t exactly on an analytic Poiseuille field (0.102 at 0% and 0.0998 at 20% hematocrit, against 0.100 per 1000 µm² after 2 s), so the excess comes from the interpolated CFD field near the wall. One possible cause is a small spurious wall-ward radial velocity pressing platelets against the reflecting wall. I could not check it because the flow grid was not kept.
* The 0% hematocrit runs did not finish (see below), so the 20%:0% plateau ratio (measured about 4.8) is untested.

### Caveats

* One seed per constant (the plateau's bin-to-bin spread is 6 to 8%).
* The digitized profiles are Sorensen's replots, not Karino and Goldsmith's own figures.
* No margination: platelets start and enter uniformly, while red cells push platelets toward the wall in the experiment. Sorensen added a wall-skewed inlet profile for 20% hematocrit.
* Neither tracker in this folder, nor `pipeline/platelets.py`, includes the drift term that a random walk needs when the diffusivity varies in space (here D grows with shear rate). Without it, platelets drift toward low-shear regions over diffusion time scales. Its effect on the stent results is not quantified here.

### What happened to the runs

* The first three 20% runs (14 December, on the 32-vCPU worker) wrote their profiles into a `runs/` folder, which `.gitignore` excludes. The folder was lost when the worker was destroyed. The output folder is `seeds/` since then. The rerun on a 4-vCPU worker gave the same deposit counts (41,972 and 39,720 parcels), so the runs are reproducible.
* The 0% runs need more than 4 hours: with Brownian diffusion only, injected platelets near the wall barely move and pile up (1.9 million parcels at 40 s). They were stopped at about 40 of 60 s and never saved.
