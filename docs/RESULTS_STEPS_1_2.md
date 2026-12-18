# DentiFlow steps 1 and 2: results (14 to 15 December 2026)

Run by Blobbert on Blob cloud computers. Branch `blob/steps-1-2-2026-12-14`. Each results folder has a README with method, numbers and caveats; this page is the short version.

## Two model fixes made during this work

* Resting platelet adhesion constant k_rs was 3.7e-6 m/s in the code since November. Sorensen et al. 1999 fitted 3.7e-3 cm/s = 3.7e-5 m/s (Sorensen 2002 dissertation, p. 48, https://d-scholarship.pitt.edu/9709/). Fixed; every platelet number below uses 3.7e-5.
* The fixed tracking model from 7 December (`surface_distance="edge"`, `wall_mode="reflect"`) is used throughout. Parcel weight W = 8 platelets per parcel for every stent case (about 1,100 to 2,000 adhered parcels per run; seed-to-seed spread 2 to 5%).
* Together these two fixes account for most of the drop from the old "38 to 47% fewer platelets" headline (sensitivity run with the old k_rs: R2 -38.6%, H2 -38.0% against bare).

## 1A. Platelet rerun with the fixed model

Medium mesh, real LAD (left anterior descending artery) waveform, Case A, 1.8 s. Folder: `cfd/results/3_lad_waveform/fixed_model_medium/`.

| Design | Seeds | Adhered platelets (mean ± SD) | vs bare | Deposits per mm² vs bare |
|---|---|---|---|---|
| bare | 10 | 15,755 ± 409 | | |
| R2 | 10 | 12,318 ± 275 | -21.8% | -15.6% |
| F2 | 5 | 12,557 ± 201 | -20.3% | +3.0% (p = 0.07) |
| O3b_02 (round 3) | 5 | 13,205 ± 335 | -16.2% | -13.8% |
| O1_17 | 5 | 13,165 ± 641 | -16.4% | -43.6% |
| O3b_01 (round 3) | 5 | 13,410 ± 455 | -14.9% | -12.8% |
| H2 | 5 | 13,464 ± 406 | -14.5% | -27.1% |
| F1 | 5 | 13,901 ± 304 | -11.8% | -9.8% |
| H1 | 5 | 14,842 ± 357 | -5.8% (p = 0.002) | -17.3% |
| T2 | 5 | 9,085 ± 498 | -42.3% | -8.3% (p = 0.01) |

* Welch t-test p < 0.001 against bare unless shown.
* Faired designs cut adhesion by 6 to 22%, not the old 38 to 47%.
* T2's large cut is not a real win: 0.2% of its platelets land on the luminal face, nearly all on its long sides.
* Pairwise among the 13 non-bare designs (78 tests, Holm correction for multiple comparisons): R2 has fewer platelets than F1, H1 and O3_24; R2 vs H2 is -9% (adjusted p = 0.08); no round 3 shape beats R2.
* Re-solved flow matches the earlier numbers within 0.7% (wall shear, slow-flow area) and 0.03% (pressure drop).

## 1B. Validation against published experiments

Folder: `cfd/results/5_validation/`.

* Kolandaivelu et al. 2011, Circulation 123:1400, thick (162 µm) vs thin (81 µm) struts in their 3.18 mm flow loop: model thick/thin = 1.58 (48,056 ± 1,050 vs 30,408 ± 1,079, 5 seeds, p = 5e-9); paper 1.49 ± 0.20 (thrombus by LDH, lactate dehydrogenase, assay). With a collagen-coated wall as in their loop: 1.29.
* The match comes from the 1.67 times larger strut surface. Per mm² the thick struts collect 6% fewer platelets. The model does not raise deposition in recirculation zones, which the paper links to the extra thrombus.
* Karino and Goldsmith 1979 sudden expansion (20% hematocrit, profile digitised from Sorensen's replots): the shape of the deposition profile matches (peak 1.64 vs 1.52 measured, dip 0.65 vs 0.75), but the plateau is about 5 times too high and our flow reattaches early (3.7 vs 5.0 mm). The 0% hematocrit runs were not finished.
* Verdict: the model reproduces area-driven trends and the rough shape of disturbed-flow deposition. It is not validated for absolute counts or for recirculation-driven differences.

## 1C. Mesh convergence

Folder: `cfd/results/3_lad_waveform/mesh_convergence/`.

* Fine mesh (4.0 to 4.4 million cells) was cut: a full run projected 21 to 24 h and about $60 per design. No three-grid GCI (Grid Convergence Index, Celik et al. 2008) was possible; the procedure is coded in `cfd/tools/gci.py` and checked against the paper's Table 1.
* Coarse to medium: flow metrics change 1 to 6%; adhered platelets drop 17 to 20%. Absolute platelet counts are not mesh-converged.
* The R2 vs bare gap is stable: platelets -18.7% (coarse) vs -21.8% (medium); slow-flow area -16.8% vs -17.5%.
* Run A (16 to 17 December) added a 5 µm grid ("fine5", 1.5 M cells) and the three-grid GCI. Platelets vs bare on coarse / medium / fine5: R2 -18.4 / -21.8 / -19.3%, O3b_02 -17.6 / -16.2 / -13.5% (narrowing within seed noise). Slow-flow area vs bare on fine5: R2 -18.9%, O3b_02 -20.7%, beyond the mesh uncertainty. Pressure drop converged; the wall-shear gain is within mesh uncertainty. Details in the folder README.

## 1D. Sensitivity (bare vs R2, plus H2 and, in Run B on 16 to 17 December, O3b_02; 3 seeds each)

Folder: `cfd/results/3_lad_waveform/sensitivity/`.

| Change | R2 vs bare | H2 vs bare | O3b_02 vs bare |
|---|---|---|---|
| Baseline | -21.8% | -14.5% | -16.3% (10 seeds) |
| Hyperemia, 3 times mean flow (coronary flow reserve 2.8 ± 0.6, Kern et al. 1996) | -18.1% | -4.3% (p = 0.06) | -14.3% |
| Newtonian blood | -23.1% | -14.6% | -19.1% |
| Strut embedded 25 µm | -21.3% | -8.2% | not run |
| Strut embedded 50 µm | -17.5% | -13.6% | -11.7% (p = 0.047) |
| Adhesion constants x0.5 | -23.3% | -15.9% | not run |
| Adhesion constants x2 | -19.1% | -15.4% | not run |
| Old k_rs (3.7e-6) | -38.6% | -38.0% | not run |
| Activation radius 5 µm | -21.7% | -18.4% | not run |
| Activation radius 20 µm | -20.0% | -16.4% | not run |
| Drift correction for shear-dependent diffusion (Ito term) | -23.6% | not run | -18.0% |

* R2 beats bare in every variant (p ≤ 0.02). The margin stays within 18 to 24% except with the old k_rs.
* The drift correction, the main model gap found by the validation, raises bare by 4% and leaves the R2 margin unchanged.
* H2's advantage is less robust (lost at hyperemia).
* O3b_02 keeps its platelet and slow-flow advantage over bare in every check run: platelets -14.3% at hyperemia, -19.1% Newtonian, -11.7% at 50 µm embedding (its weakest, p = 0.047), -18.0% with drift; slow-flow area -21 to -43%. It stays 4 to 6 points behind R2 throughout. Details: `sensitivity/README.md`, Run B section.

## 2A. Optimizer round 3 (strut width as a variable)

Folder: `cfd/opt/results/round3/`.

* Width added to the flow geometry, crown test and crimp test (width 100 µm reproduces earlier designs exactly).
* Screen: 24 shapes around R2 plus references. All crimp to 1.1 mm without collision (up to 128 µm wide). Any side taper over about 12 µm fails crush (30 to 84 kPa). One shape met crush and metal limits, so a second proposal step picked 6 shapes near that edge.
* All 6 full evaluations pass every constraint. Winners:

| | O3b_02 | O3b_01 |
|---|---|---|
| Width, shoulder, taper (µm) | 115.4, 48.6, none | 118.6, 48.9, 9.5 |
| Slow-flow area (bare 3.37, R2 2.78 mm²) | 2.59 mm² (-23% vs bare) | 2.56 mm² (-24%) |
| Platelets vs bare | -16.2% | -14.9% |
| Crush, crown unit (bare 92.7 kPa) | 97.0 kPa | 93.0 kPa |
| Metal vs bare | +5.8% | +6.7% |

* The winners cannot be told apart on platelets (p = 0.44). Both have about 7 to 9% more platelets than R2 but recover bare's strength, which R2 lacks.
* The shapes for the second step were picked on slow-flow area only (no fixed-model platelet data existed then).

## 2B. Fatigue (Goodman analysis)

Folder: `cfd/results/4_structural/fatigue/`. L605 fatigue limit 207 MPa at 4×10⁸ cycles and true UTS (ultimate tensile strength) 1,449 MPa (Marrey et al. 2006); tensor method (Marrey et al. 2018); 80/160 mmHg cycling after crimp, expand and deployment in a compliant artery.

| Design | Safety factor, worst 0.1% of metal | Forced native-artery diameter change (upper bound) |
|---|---|---|
| bare | 0.92 | 0.19 |
| F1 | 0.94 | 0.19 |
| R2 | 0.90 | 0.19 |
| O3b_02 | 0.89 | 0.16 |
| O3b_01 | 0.90 | 0.16 |

* No design reaches 1. Mostly residual stress from crimping and expansion; cycling alone gives 1.5 to 1.9.
* Other accepted stress measures or material data put the same metal at 0.76 to 1.22, so "just under 1" is not firm. The ranking is the same in every variant, and all designs are within 6% of bare.
* Mesh check: the 0.1% value moves under 5% across three meshes. The single worst node (crown tip) does not converge and is not used.

## 2C. Whole ring with contact

Folder: `cfd/results/4_structural/ring_contact/`. 18 arms, contact between neighbouring arms, coarse mesh (60 µm, one layer), compared with the crown unit at the same mesh.

* Bare, R2, O3b_02 and O3b_01 crimp to 1.1 mm without contact (closest gap 10.6 µm for bare and R2, 7.1 to 7.6 µm for the winners). H2 collides in the ring as in the crown unit, so contact detection works.
* Crush at 10%, ring / crown unit: bare 127 / 106, R2 99 / 80, O3b_02 137 / 111, O3b_01 127 / 100 kPa. The ring reads 20 to 27% higher, same ranking; O3b_01 equals bare in the ring.
* Recoil 5.1 to 5.6% (about 0.8 points below the crown unit); foreshortening 6.1%.
* Not covered: bending, connectors and neighbouring rings, a finer ring mesh.

## Where the study stands

* Claim that survived: rounding the strut's top corners (R2-style shoulders) cuts platelet adhesion by about 15 to 22% against the square bare strut. It holds under every sensitivity change tested, including the drift correction, and the gap is stable from coarse to medium mesh.
* Claim that did not survive: "faired struts cut adhesion by 38 to 47%". That came from two model errors (tracking past edges, and k_rs 10 times too low).
* Recommended design: O3b_02 (R2 widened to 115 µm, no taper, no fillet). It has 16% fewer platelets and 23% less slow-flow area than bare, crimps to 1.1 mm in the whole ring, matches or beats bare's crush resistance, and adds 5.8% metal. R2 has slightly fewer platelets but 21% less crush resistance.
* Base-fillet designs (H1, H2, O1_17) look good on flow and per-mm² deposition but collide when crimped; they stay out.
* Open issues:
  * Absolute platelet counts are not mesh-converged and are not validated against experiment; only between-design ratios should be quoted.
  * The model does not reproduce recirculation-driven deposition (Kolandaivelu) and overpredicts the expansion plateau about 5 times.
  * No fine-mesh GCI.
  * Fatigue safety factor sits near 1 for every design, driven by residual stress; a bending test and a finer ring model are still missing.
  * Fabrication of the 48 µm shoulders at 115 µm width needs a check with a stent maker.

## Cost

About $322 for the phase (computers plus helper model calls), above the $200 to 250 target: medium flow solves and platelet runs took about twice as long as timed, three workers idled 1 to 3.5 h because their job queues never closed (about $22), and the abandoned fine-mesh attempts cost about $30.
