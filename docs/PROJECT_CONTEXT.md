# DentiFlow project context

This file collects everything needed to pick up the stent work without rereading the long agent conversation it came from. It was written on 6 December 2026 by Blobbert (Aditya's agent) from three sources: the repository on branch `blob/reorganize-2026-12-06`, the Blob session that ran the work from 2 to 6 December 2026, and Aditya's memory note on the project. Anything marked "uncertain" or "not recorded" could not be confirmed from those sources.

## Updates since 6 December

### 26 December: optimizer round 5 and denticle-shaped struts

Branch `blob/round5-optimizer-2026-12-26`, not merged. Write-up in `cfd/opt/results/round5/README.md`.

* The optimizer was rerun on the fixed strength model with crown width, arm width, thickness and shoulder radius as variables. Best shape R5_203 (125 µm crowns, 101 µm arms, 74 µm thick, 39 µm shoulders): platelets −35.6% vs bare and −8.2% vs TVW120_90 on the medium mesh (8 seeds), crush +3.4%, passes every strength and crimp rule. Checked on 27 December: on the 5 µm mesh −32.1% vs bare and −10.3% vs TVW120_90; ring crush only +0.6% vs bare; fatigue safety factor 2.10 (bare 2.23); crush falls below bare's with crowns 2.5 µm narrow. A sturdier version, R5_301 (125, 86, 76, 34 µm; crush +6.5%), passes every rule. Checked on 28 December: on the 5 µm mesh −28.8% vs bare and −5.9% vs TVW120_90, ring crush +3.1%, fatigue 2.19. It is recommended as the new lead, pending Aditya's decision; sensitivity checks are not done.
* Crowns are capped at 125 µm because the slot inside a wider crown is too narrow for a laser cut.
* Denticle-shaped struts carved into TVW120_90: concentric grooves pass the rules but have 4% more platelets; overlapping scales have about 4% fewer (not significant) but are weaker than bare. Platelets follow wetted area in both, so the texture has no effect of its own at this scale.

### 18 December: round 4, new lead design TVW120_90

Branch `blob/new-designs-2026-12-18`, merged into `main`. Write-up in `cfd/opt/results/round4/README.md`; exact steps in `docs/REPRODUCE_ROUND4.md`.

* New geometry options: strut thickness (`FairingParams.thickness_um`) and crown-to-arm variable width (`width_arm_um`), in both the flow geometry and the crown model. 26 shapes screened for strength and crimping with the corrected crown model; 4 run in full (medium-mesh flow, 10 platelet seeds).
* TVW120_90 (85 µm thick, crowns 120 µm, arms narrowing to 90 µm, 38 µm shoulders) is the best shape that passes every rule: platelets vs bare −29.8% (medium), −27.7 / −24.4% (coarse / fine5, 15 seeds each); vs R2 −10.2% (medium), −8.5% (fine5); slow-flow area −31%; crown crush +8.8%, whole-ring crush +5.6% (40 µm, contact, crimps to 1.1 mm); crimp strain +0.5%, balloon pressure +8.6%; fatigue safety factor 2.19 against bare's 2.23 (fixed-model set only). Tolerance: keeps bare's crush for crowns down to about 4 µm narrower, arms 85 to 95 µm, thickness down to 80 µm, shoulders 33 to 43 µm; 2.5 µm off every face fails by 11%.
* Its advantage over bare narrows with refinement (p = 0.005), like O3b_02's; the narrowing of its margin over R2 is not significant (p = 0.09).
* DVW118_90 (100 µm thick dome, variable width) ties R2 on platelets and is 17% stronger than bare, but needs 18% more balloon pressure. T70W126 and TW118 have the fewest platelets after TVW120_90 but exceed the crimp-strain rule (+19%, +16%).
* Not yet done for TVW120_90: the sensitivity checks (hyperemia, Newtonian blood, embedding and so on), a whole-stent model, any lab test.

### 18 December: crown-tip snap fix and structural reruns

Found on the round 4 branch: `crown_fea.py` snapped outline vertices onto the crown-tip mirror planes only within 0.01 µm, but the outer corner of each cut sits about 0.5 µm off the plane, so half of each crown-tip face was unconstrained and every crown, crimp, fatigue, ring and tolerance result since 4 December was too soft. The snap is now 1 µm (`APEX_SNAP_UM`; `DENTIFLOW_APEX_SNAP_UM=0.01` reproduces the old runs; result JSONs record `apex_snap_um`).

* Crown strength rerun (`strength/run_crown_all.sh`): bare 92.7 → 142.5 kPa; R2 −21% → −18%; F1 −8% → −6%; H1 and H2 barely change, so their margins shrink (+76% → +15%, +152% → +63%). Mesh check converged. The elastic peak stress per unit force is no longer usable (singular at the snapped corner). The old model rerun with the same script reproduced the 4 December table to within 1% (branch `blob/crown-rerun-2026-12-18`, not merged).
* Crimp rerun (`strength/run_crimp_all.sh`): F1 and R2 pass; F2 and T2 now fail (strain +77 to +107%); O3b_02 now fails crimp strain (+16%), expansion strain (+14%) and balloon pressure (+15%). Filleted shapes timed out with the fix and keep their earlier collision results (H1's rerun collides at 2.26 mm, as before).
* O3b_02 tolerance rerun: every variant now clears bare's crush, but O3b_02 and all six variants fail the crimp-strain rule. Fatigue safety factors roughly double in the fixed model (about 1.9 to 2.2); compare designs only within one model.
* Whole ring, fatigue and tolerance for bare, R2, O3b_02 and TVW120_90 were rerun on the round 4 branch. F1 and O3b_01 fatigue were rerun on 18 December (vessel case, worst 0.1%: F1 2.24, O3b_01 1.46; bare 2.23). The 40 µm ring rerun reproduced the round 4 ring for bare exactly; the 60 µm ring was not rerun with the fix (`opt/jobs_snapfix_ring_fat.txt`).
* Poster and deck: the poster was updated on 18 December; the deck still shows 4 December numbers.

### 18 December: extra platelet seeds (O3b_02 narrowing is real)

Branch `blob/extra-seeds-2026-12-18`, merged into `main`. Write-up in `cfd/results/3_lad_waveform/mesh_convergence/README.md`.

* Run A's flow fields had not been kept, so the coarse and fine5 flows were regenerated with Run A's exact pipeline (metrics identical in every digit) and then saved, compressed, in the Blob volume `dentiflow-flows-1218` (one folder per design; extract from `cfd/` into `runs/`) for later runs.
* Seeds now 10 coarse, 10 medium and 15 fine5 per design. Platelets vs bare, coarse / medium / fine5: R2 -18.0 / -21.8 / -17.4% (no trend, p = 0.73); O3b_02 -17.7 / -16.3 / -12.2% (fine5 95% CI -14.6 to -9.8%). O3b_02's ratio rises 6.6% from coarse to fine5 (95% CI 2.9 to 10.4%, p = 0.0007): its advantage shrinks with refinement and has not levelled off (straight-line extrapolation to zero cell size about -7%, a rough guide). O3b_02 has 6 to 7% more platelets than R2 on medium and fine5.
* `tools/seed_ratio_ci.py` gives the CIs and trend test. `tools/gci.py` takes `--o3b-medium round3|runb`; the default reproduces Run A. O3b_02's slow-flow GCI is fragile (Run B's medium re-solve, 0.7% different, makes it meaningless).
* Cost about $58 (3 dedicated 32-vCPU workers, about 6 h each).

### 18 December: repository cleanup

Done as normal commits on `main` (git history keeps every removed file). Removed: `archive/` (the first preliminary bare-stent check), `SETUP.md` (folded into `docs/REPRODUCING.md`), `literature/` (notes on an unpublished review draft with no listed authors, plus EVAR notes), and about 180 MB of regenerable outputs from superseded runs (animated GIFs and per-face `surface_tawss_osi_rrt.csv` files in `1_denticles_generic_waveform/platelet_comparison/`, `2_mesh_check_generic_waveform/platelet_comparison_medium/` and `cfd/opt/results/round1/full_runs/`). `PROJECT_SUMMARY.md` moved to `docs/`. Added a root `.gitignore`, `CITATION.cff`, `cfd/requirements-lock.txt` (exact package versions) and `docs/REPRODUCING.md` (per-experiment commands, settings, versions, hardware, runtime and cost). The README was rewritten. No license has been chosen.

### 18 December: overnight results merged into main

`blob/steps-1-2-2026-12-14`, `blob/gci-5um-2026-12-16` (Run A), `blob/o3b02-sensitivity-2026-12-16` (Run B) and `blob/structural-closeout-2026-12-16` were merged into `main`. The `s12-*` branches were already inside steps 1 and 2; the two `s12-tmp-*` branches were scratch copies of results later written up in `s12-structure` and were left out, as were the EVAR `claude/*` branches.

### 17 December: Run A, three-grid mesh convergence (bare, R2, O3b_02)

Full write-up in `cfd/results/3_lad_waveform/mesh_convergence/README.md`.

* Third grid "fine5": 5 µm cells at the stent, 1.5 M cells. Each design solved one medium cycle, mapped it onto fine5 and solved the second cycle there. GCI by Celik et al. 2008.
* Pressure drop is converged (GCI under 0.1%). Slow-flow area against bare on fine5: R2 -18.9%, O3b_02 -20.7%, larger than the mesh uncertainty. The 5 to 7% wall-shear gain is inside the mesh uncertainty, so it should not be claimed.
* Absolute platelet counts keep falling with refinement (bare 19,034, 15,755, 12,842) and are not mesh-converged. Quote only design-vs-bare ratios.
* Platelets vs bare, coarse / medium / fine5 (5, 10, 5 seeds): R2 -18.4 / -21.8 / -19.3%; O3b_02 -17.6 / -16.2 / -13.5%. With 5 seeds the O3b_02 narrowing was within seed noise; the 18 December extra seeds show it is real (see above).

### 17 December: Run B, O3b_02 robustness

Write-up in `cfd/results/3_lad_waveform/sensitivity/README.md` (Run B section). Platelets vs bare: baseline -16.3% (10 seeds), hyperemia x3 -14.3%, Newtonian -19.1%, 50 µm embedding -11.7% (3 seeds, p = 0.047, the weakest case), Ito drift -18.0%. Slow-flow area stays 21 to 43% below bare in every check. R2 stays 4 to 6 points ahead of O3b_02 throughout. Not run on O3b_02: 25 µm embedding, kinetics changes, activation radius.

### 17 December: structural closeout (ring mesh check, O3b_02 tolerance)

Branch `blob/structural-closeout-2026-12-16`.

* Ring mesh check (`cfd/results/4_structural/ring_mesh_check/`): at 40 µm and 2 layers, bare and O3b_02 still crimp to 1.1 mm without contact (closest gap 10.7 and 6.6 µm). Ring crush at 10% is 122.1 and 129.6 kPa, 4 to 6% below the 60 µm ring's 127.3 and 137.2; O3b_02 stays 6% above bare.
* O3b_02 tolerance (`cfd/opt/results/round3/tolerance/`): O3b_02 passes all of bare's limits, but only within about ±2.5 µm of width and ±5 µm of shoulder radius. 110.4 µm wide or 58.6 µm shoulders fail crush (88 to 89 kPa against 93.5 at screen fidelity); 120.4 µm wide fails metal and crimp strain; 38.6 µm shoulders fail the balloon-pressure rule (+12.7%, from extra strength) and give 11.8% fewer platelets than bare against O3b_02's 16.2%. All variants crimp to 1.1 mm, and fatigue safety factors are 0.89 to 0.93 (bare 0.92).

### 15 December: steps 1 and 2 (fixed-model rerun, validation, round 3, fatigue, whole ring)

Full numbers in `docs/RESULTS_STEPS_1_2.md`; each results folder has a README. Branch `blob/steps-1-2-2026-12-14`.

* Second platelet model fix: the resting adhesion constant k_rs was 3.7e-6 m/s, 10 times below Sorensen et al. 1999 (3.7e-3 cm/s = 3.7e-5 m/s). Fixed. All platelet numbers in sections 1 to 3 and 5 below are superseded.
* Fixed-model rerun (medium mesh, LAD waveform, parcel weight 8, 10 seeds for bare and R2, 5 for others): bare 15,755 ± 409 adhered platelets; R2 -21.8%, F2 -20.3%, O1_17 -16.4%, H2 -14.5%, F1 -11.8%, H1 -5.8%; T2 -42.3% but only 0.2% on its luminal face. Folder `cfd/results/3_lad_waveform/fixed_model_medium/`.
* R2 beats bare by 17 to 24% under every sensitivity change (hyperemia, Newtonian blood, 25 and 50 µm embedding, adhesion constants x0.5 and x2, activation radius 5 and 20 µm, a drift correction for shear-dependent diffusion). Folder `sensitivity/`.
* Mesh: coarse vs medium only (fine mesh cut for cost). Platelet counts drop 17 to 20% coarse to medium; the R2 vs bare gap stays at 19 to 22%. Folder `mesh_convergence/`.
* Validation (`cfd/results/5_validation/`): thick/thin strut ratio 1.58 vs 1.49 ± 0.20 in Kolandaivelu et al. 2011, but driven by strut area, not recirculation. The Karino and Goldsmith expansion profile shape matches; the amount is about 5 times too high.
* Optimizer round 3 added strut width (`cfd/opt/results/round3/`). Winners O3b_02 (115.4 µm wide, 48.6 µm shoulders, no taper) and O3b_01 (118.6, 48.9, 9.5 µm taper): slow-flow area 2.59 and 2.56 mm² (bare 3.37), platelets -16% and -15%, crush 97.0 and 93.0 kPa, metal +5.8% and +6.7%, both crimp to 1.1 mm.
* Fatigue (`cfd/results/4_structural/fatigue/`): Goodman safety factor at the worst 0.1% of metal is 0.89 to 0.94 for bare, F1, R2 and both winners, driven by residual stress from crimp and expansion.
* Whole ring with contact (`cfd/results/4_structural/ring_contact/`): bare, R2 and both winners crimp to 1.1 mm without contact; H2 collides. Ring crush 20 to 27% above the crown unit, same ranking.
* Software: pin manifold3d below 4 (4.0 changes surfaces slightly and broke the fillet code); the current VTK no longer splits polyhedral cells, so platelet runs cache the flow field per case (`seeds.py --prepare`).

### 14 December: one branch, coronary only

* Everything was merged into `main`: `blob/reorganize-2026-12-06`, `blob/t2-platelet-fix-2026-12-07`, `blob/optimizer-round2-2026-12-07`, `blob/stent-computers-leftovers-2026-12-07`, and the coronary `claude/*` branches (`hopeful-rubin` design sheets, now in `cfd/results/1_denticles_generic_waveform/denticle_designs/`; `friendly-cori` helix swirl screen, now in `cfd/results/1_denticles_generic_waveform/helix_swirl_screen/`; `relaxed-bohr` `SETUP.md`; the coronary literature notes from `confident-ramanujan` in `literature/`; `SETUP.md` and `literature/` were removed in the 18 December cleanup). Start every computer from `main`.
* The project targets coronary stents: a bare-metal-style 3.2 mm stent in LAD flow, with no graft cover. The aortic stent graft (EVAR) branches (`confident-ramanujan`, `busy-dirac`, `festive-goldberg`, `zealous-darwin`) are out of scope and were not merged. They stay on GitHub untouched.

### 7 December: platelet model fix (T2)

The platelet model measured distance to the struts against the nearest face's plane, which is wrong past convex edges (T2's crest, bare's square corners). Fixed in `cfd/pipeline/platelets.py` (`surface_distance="edge"`, `wall_mode="reflect"`); details in `cfd/results/3_lad_waveform/t2_tracking_check/README.md`. In short coarse checks the fix cut T2 from 2,750 to 65 platelets, bare from 717 to 130 and R2 from 391 to 228. **Every platelet number in this file from before 7 December, including "faired designs cut adhesion 38 to 47%", came from the old model. Superseded by the 15 December rerun (6 to 22%).** Flow and strength results are unaffected.

### 7 December: optimizer round 2 (inset fillet)

18 shapes with the base fillet carved inside the 100 µm footprint (`cfd/opt/round2_candidates.json`, results in `cfd/opt/results/round2/`). All 18 crimp to 1.1 mm without collision, but carving the fillet removes 8 to 56% of the metal and crush resistance falls to 11 to 62 kPa against bare's 92.7. None beats R2. Round 2 is a dead end; the next idea is strut width as a variable (beam theory says R2 about 10% wider recovers bare's crush resistance).

## The project in brief

DentiFlow is Sanhita Tummala's science-fair project. Aditya runs the computational side with agents. The original question (from `docs/science_fair/rp2027_.docx`) was whether shark-skin-inspired microtextures (dermal denticles) on a coronary stent reduce platelet adhesion and biofilm compared with an untextured stent. The plan has six phases: literature, CAD and CFD, fabrication of textured PLGA replicas, platelet adhesion tests, bacterial biofilm tests, and (in the abstract drafts only) endothelial cell growth. `docs/PROJECT_SUMMARY.md` has the full plan and a list of problems in the planning documents.

The computational work so far is phase 2. It found that denticles added on top of a strut make the flow worse, so the work moved to reshaping the strut cross-section itself ("faired" struts). All later work (flow, platelets, strength, crimping, the optimizer) is about strut cross-section shape.

The stent is `cad/original/stent fr.stl`: 3.2 mm diameter, about 20.1 mm long, 16 sinusoidal rings with connectors, struts 100 µm wide and 100 µm thick, 9 crowns per side of a ring, arms at 18 degrees to the axis.

## Designs and what each tests

Denticle designs (round 1, coarse mesh, generic waveform; all superseded):

* `bare`: untextured stent, the control for everything.
* `bare_thick124`, `bare_thick143`: bare struts thickened by the denticle height, as height-matched controls.
* `student_sector`: Sanhita's own denticle CAD (`cad/denticle_sector/`), about 43 µm tall.
* `D1_baseline` to `D8_reversed`: parametric denticles varying height (D2 65 µm, D3 25 µm), spacing (D4 65 µm, D5 150 µm), riblets (D6 none) and orientation (D7 flow-aligned, D8 reversed). Defaults: 100 × 70 µm footprint, 43 µm tall, 85 µm spacing, 3 riblets.

Faired struts (same footprint and peak height as bare unless noted; parameters in `cfd/config/experiment.json`):

| Design | Shape | What it tests | Metal vs bare (flow slice) |
|---|---|---|---|
| F1_rounded | 25 µm rounded luminal edges | removing the sharp top corners | -3% |
| F2_faired | 40 µm cosine taper to a 7 µm edge | tapering the whole side down to the wall | -40% |
| H1_hybrid | F1 plus a 30 µm concave base fillet outside the footprint | also removing the corner where strut meets wall | +4% |
| R2_big_round | 45 µm shoulders, nearly half-round top | F2-like flow while keeping metal | -9% |
| H2_round_bigfillet | 45 µm shoulders plus 50 µm base fillet | no corners at all, gentler ramp onto the wall | +7% |
| T2_long_taper | 60 µm taper to 7 µm edge; crest 94.7 µm instead of 100.6 µm | pushing F2's low-shear gain further | -60% |

The strength test measures metal on a crown unit, so its percentages differ slightly (H1 +6%, H2 +10%, F2 -39%, T2 -57%, R2 -10%).

Optimizer round 1 shapes (`O1_01` to `O1_25`) use a combined style (`style: combo`): shoulder radius `r_top`, base fillet `r_f`, side taper length `L` and taper edge thickness `e` (held at 25 µm). The seven existing designs are points in this space (`cfd/opt/designs.py`).

## Methods

### Flow (CFD)

* OpenFOAM v2406 in Docker (`opencfd/openfoam-default:2406`). Do not use Ubuntu's `apt install openfoam` (v1912): its function objects crash, so no wall shear stress can be computed.
* Domain: a 120 degree, two-ring sector of the stent (x = 1.253 to 3.760 mm) with symmetry sides, in a rigid tube of radius 1.59 mm. Struts sit 10 µm into the wall and protrude 90 µm. 1 mm of artery upstream, 6 mm downstream.
* Blood: Carreau (Cho and Kensey 1991: mu0 0.056 Pa·s, mu_inf 0.00345 Pa·s, lambda 3.313 s, n 0.3568), density 1060 kg/m³, laminar, no-slip rigid walls.
* Inlet: parabolic profile. Mean 42.2 mL/min, peak 79.1 mL/min (Case A), period 0.9 s, 2 cycles with metrics from the last.
* Waveform: the LAD waveform from Chiastra et al. 2013, J R Soc Interface 10:20130193 (PMC3673154), Fig. 3 inset, digitised pixel by pixel. The raw curve gave mean 45.1 and peak 84.7 mL/min, which are the paper's Case B values, so the inset is at Case B scale; the pipeline rescales it to Case A. File: `cfd/config/waveform_LAD_Chiastra2013_caseA.csv`. Earlier runs used a generic shape (`waveform_LAD_approx.csv`).
* Mesh presets: coarse (10 µm cells at the stent, about 0.35 M cells), medium (7.5 µm, 0.6 to 0.7 M cells), fine (3.1 µm, several million cells, never run).
* Metrics: TAWSS, area with TAWSS below 0.4 Pa (low-shear area), OSI, RRT, recirculation volume and pressure drop, on the stented wall, the 1 mm wake and the stent surface. From H2 onward the main flow metric is "slow-flow area" = low-shear area on exposed wall plus strut surface, because fillets cover part of the wall.
* Validation: Poiseuille case without a stent gave wall shear 0.760 against 0.780 Pa exact (-2.5%) and pressure drop 9.13 against 9.32 Pa (-2.0%).

### Platelets

`cfd/pipeline/platelets.py`, a Lagrangian particle model in the computed flow, one-way coupled, with Sorensen et al. 1999 kinetics: shear-enhanced diffusion (Zydney and Colton 1988), first-order adhesion to struts (k = 3.7e-5 m/s resting (3.7e-6 before 14 Dec 2026, a unit slip), 4.6e-5 m/s activated, 3 µm reaction layer), a simplified activation rule (a platelet within 10 µm of a deposit becomes activated) and aggregation. The artery wall is non-adhesive. 1.8 s of simulated time. Each parcel represented about 32.6 platelets on the medium mesh before 15 December; from then a fixed 8 (`parcel_weight`). Main metric: platelets adhered to the struts, then deposits per mm² of stent. Aggregation is too sparse and clustered to use quantitatively.

### Strength (crown test)

`cfd/strength/crown_fea.py`: CalculiX 2.21 with large deformation and plasticity, mesh by gmsh 4.15, 10-node tetrahedra from a height field over the strut footprint. One flattened repeating unit (half crown, one arm, half crown) with mirror planes at the crown tips. Material: cobalt-chromium L605 (E 243 GPa, nu 0.30, yield 552 MPa, UTS 1,103 MPa, elongation 45%, fracture strain ln(1.45) = 0.37). Load history: crimp 3.2 to 2.0 mm, expand to 3.5 mm, release (recoil), squeeze 10% (crush resistance, as pressure p = N / (R L)). Based on the approach of Migliavacca et al. 2002 and Etave et al. 2001 (whole-stent studies; this is a crown-level version).

### Crimp and expand

`cfd/strength/crimp_expand.py`, same crown model: crimp 3.2 to 1.1 mm, expand to 3.4 mm, release. It reports where a strut first passes more than 3 µm through a crown-tip mirror plane (running into the neighbouring arm; the model has no contact, so results after that are not physical), 99.9th-percentile permanent strain after crimp and after expansion, balloon pressure to reach 3.2 mm, recoil, foreshortening and wall coverage. Pass rule: no measure more than 10% worse than bare, with half a percentage point of slack on recoil and foreshortening; strain judged against bare because bare's crown tip already exceeds the fracture strain.

### Optimizer

Multi-objective Bayesian optimization, not reinforcement learning (Aditya asked about RL; each full evaluation takes hours, so RL would need far too many trials). `cfd/opt/propose.py` fits BoTorch Gaussian processes and picks a batch with qLogNEHVI from already-screened shapes. Objectives: less slow-flow area, fewer platelets, more crush resistance. Hard constraints: crush resistance at least bare's 92.7 kPa, metal at most +10%. Two fidelities in `cfd/opt/evaluate.py`: `screen` (steady mean flow on the coarse mesh plus a coarse crown test, about 12 minutes) and `full` (medium-mesh pulsatile flow with the LAD waveform, 3 platelet seeds and the standard crown test, 3 to 4 hours).

## How to run each step

All commands run from `cfd/` after `pip install -r requirements.txt` with Docker running.

```bash
python3 run.py --list                                   # designs in the config
python3 run.py --geometry-only --only bare,H2_round_bigfillet
python3 compare_platelets.py --preset medium --designs F1_rounded --stage cfd --np 8
python3 compare_platelets.py --preset medium --designs F1_rounded --stage platelets
python3 seeds.py --design F1_rounded --seeds 2,3,4,5 --jobs 4   # reuses the flow case
python3 strength/crown_fea.py --design H2_round_bigfillet --h 0.015 --nz 3 --threads 8
python3 strength/crimp_expand.py --design H2_round_bigfillet --out /workspace/crimp
python3 opt/evaluate.py screen O1_17
python3 opt/evaluate.py full O1_17 --seeds 3
python3 opt/propose.py --q 8
python3 tools/seeds_summary.py ; python3 tools/new_designs_summary.py
```

Result folder paths are in `cfd/pipeline/paths.py`. New flow and platelet runs write into `cfd/results/3_lad_waveform/`, strength into `cfd/results/4_structural/`. The raw OpenFOAM fields and `frames.npz` are never committed; they regenerate from the config.

The deck: build the strut STLs, then `python deck/make_figures.py`, `python deck/make_strength_figures.py`, `python deck/build_deck.py` (it stops if any headline number no longer matches the result tables; 16 checks), and `deck/export_pdf.sh`, which needs PowerPoint on a Mac (driven through osascript with a 400 s timeout).

### On Blob cloud computers

What worked:

* 8-vCPU Linux VMs, 16 GB memory, 50 GB disk, internet "any". Cost about $0.81 per hour each (about $0.10 per core-hour).
* Set the lifetime to 7 idle days (`lifetime: {until: idle, days: 7}`), not 1. One-day computers were deleted overnight on 5 December with unsaved results.
* Setup on a fresh computer: clone the public repo, check out the whole branch (`git fetch origin <branch> && git checkout -f FETCH_HEAD`, not only `cfd/`, because the stent STL lives in `cad/original/`), make a venv (`python3-venv libgl1 libxrender1 xvfb` from apt), `pip install -r requirements.txt`, `docker pull opencfd/openfoam-default:2406`. pimpleFoam starts about 5 minutes after boot.
* For the structural tests, also `apt-get install calculix-ccx libglu1-mesa libxcursor1 libxinerama1 libxft2` and `pip install gmsh`.
* Run long jobs as background commands and have each save its results to the Space when it ends. Keep the `CCX_TIMEOUT_S` limit on CalculiX runs (`evaluate.py` sets 1,800 s for coarse and 5,400 s for standard meshes) because coarse runs can hang.
* To move results off a computer, tar them into one `.tgz` alone in a folder and `blob space save` that folder; saving a folder of many files makes one Space item per file. Delete the transfer items afterwards. Never extract tarballs with the same folder names from several computers on top of each other.

## Results to date

The sections below are the history as each step reported it. Where they disagree with the 18 December entries at the top of this file (corrected crown model, extra seeds, round 4), the entries at the top hold.

### 1. Denticles (coarse mesh, generic waveform, November 2026)

Steady coarse screen (7 November): every denticle design was worse than bare on the stented wall. Bare: wall TAWSS 0.601 Pa, 23.6% of wall below 0.4 Pa. Denticle designs: 25.1% (D3) to 29.9% (D2). Height drove the ranking; riblets helped slightly; orientation made almost no difference.

Pulsatile platelet comparison against height-matched controls (10 November):

| Design | Adhered | vs 100 µm bare | vs its height-matched control |
|---|---|---|---|
| bare 100 µm | 12,100 | | |
| D3 short | 11,300 | -7% (noise) | -14% vs 124 µm |
| D4 dense | 13,100 | +8% (noise) | -24% vs 143 µm |
| Sanhita's denticles | 32,900 | 2.7 times | +91% vs 143 µm (z = 12.3) |

Conclusions: denticles beat a uniformly thicker strut but not the plain stent; parametric denticles left adhesion unchanged; Sanhita's CAD roughly doubled it, which points at shape (undercuts, steeper upstream faces) since D4 has the same height. Coronary flow is laminar (Re about 85 at mean flow), where riblet drag reduction does not apply, so the hypothesis is not supported. These are coarse-mesh, single-seed results and were never repeated on the medium mesh.

### 2. Faired struts and the mesh check (generic waveform)

Coarse mesh (29 November): F1 -59% and F2 -49% adhesion against bare. Medium mesh: bare adhesion fell 43% (6,973 from 12,134) because the coarse mesh exaggerates shear at sharp corners. On the medium mesh, F1 -38% (z = -4.3), F2 -42% (z = -4.9), H1 -43% (z = -5.0). Flow metrics changed by only a few percentage points between meshes. H1 had the lowest deposit density (-49%).

### 3. Real LAD waveform, medium mesh (main results, 2 to 3 December)

Superseded for platelets (old tracking model, k_rs 10 times too low); flow columns still stand. See the 15 December update.

Single seed: bare 6,227, F1 -25%, F2 -31%, H1 -40%. Flow metrics were within about 1% of the generic-waveform runs.

Five seeds per design:

| Design | Adhered (mean ± SD) | Deposits per mm² | Wall TAWSS (Pa) | Slow-flow area, wall + strut (mm²) | Recirculation (mm³) |
|---|---|---|---|---|---|
| bare | 6,827 ± 930 | 1,813 | 0.638 | 3.37 | 0.00281 |
| F1 | 3,967 ± 702 | 1,102 | 0.650 | 3.09 | 0.00176 |
| F2 | 3,810 ± 412 | 1,296 | 0.689 | 2.03 | 0.00107 |
| H1 | 4,136 ± 518 | 1,005 | 0.704 | 2.41 | 0.00137 |
| R2 | 3,642 ± 400 | 1,090 | 0.673 | 2.78 | 0.00126 |
| H2 | 4,230 ± 690 | 1,005 | 0.750 | 1.86 | 0.00059 |
| T2 | 39,507 ± 1,532 (not usable) | 16,808 | 0.742 | 1.39 | 0.00044 |

Pressure drop is 11.2 to 11.4 Pa for every design.

* (Superseded 15 December: the fixed model gives 6 to 22%.) Every faired design cut adhesion by 38 to 47% against bare (p about 0.001).
* The faired designs cannot be told apart on adhesion per stent. Seed-to-seed spread is 11 to 18%, about twice the counting noise the single-seed z-scores assumed, so single-seed differences under about 25% mean nothing. H1's single-seed lead was chance.
* Per mm² of stent, H1 and H2 are lowest; H1 beats F2 (-22%, p = 0.014).
* H2 has the best trustworthy flow: highest wall TAWSS, 2.9% of exposed wall below 0.4 Pa, slow-flow area 8% below F2's, 79% less recirculation than bare. Its fillet covers 21% of the wall (H1 12%).

### 4. Strength (crown test, 4 December)

| Design | Metal vs bare | Crush resistance at 10% (kPa) | vs bare | Stiffness (kPa per 1%) | Recoil | Peak elastic stress per unit force vs bare |
|---|---|---|---|---|---|---|
| bare | 0% | 92.7 | | 18.4 | 5.0% | 1.0 |
| F1 | -3% | 85.4 | -8% | 17.0 | 5.0% | 1.9 |
| R2 | -10% | 73.0 | -21% | 14.8 | 5.0% | 2.4 |
| F2 | -39% | 17.3 | -81% | 4.5 | 4.0% | 12.8 |
| T2 | -57% | 11.3 | -88% | 3.1 | 3.8% | 15.7 |
| H1 | +6% | 163.4 | +76% | 33.2 | 5.2% | 1.6 |
| H2 | +10% | 233.0 | +152% | 60.2 | 4.3% | 1.2 |

Mesh check on bare (coarse, standard, fine): crush resistance, stiffness, recoil and 99th-percentile strain change by less than 2%. The single highest plastic strain sits at the crown tip, grows with refinement and exceeds the fracture strain in every design, so it is not used to rank. Tapering removes the edge metal the crown bends with; base fillets add width where it bends. Bare's 5.0% recoil is near the 5.4% Etave et al. computed for a tubular stent (a plausibility check only). A rough beam-theory estimate says R2 about 10% wider would recover bare's strength (untested).

### 5. Optimizer round 1 (5 to 6 December)

Varied around H2: shoulder radius 20 to 50 µm, base fillet 20 to 60 µm, side taper 0 to 40 µm with edge thickness 25 µm.

* Screen: 7 existing designs plus 25 Sobol-spread shapes. 14 of the 25 finished; O1_04, 06, 07, 10, 11, 13, 16, 18, 19, 21 and 24 failed or hung in the strength step. On the 7 existing designs the screen ranked slow-flow area exactly like the full runs (Spearman 1.0, Pearson 0.999) and its crush resistance was within 4%. It does not rank platelets (the coarse mesh swapped F1 and F2 and overstated bare by 43%).
* qLogNEHVI picked 8 for full runs; 7 finished. O1_09 (42/53/0, pure H2 style) stalled in its flow run and was stopped after 10 hours.

| Shape | Shoulder, fillet, taper (µm) | Slow-flow area vs H2 | Platelets (3 runs) vs H2 | Crush resistance | Metal vs bare |
|---|---|---|---|---|---|
| O1_15 | 26, 60, 37 | 1.04 mm² (-44%) | 4,992 ± 406 (+18%, p = 0.10) | 278 kPa (+19%) | -0.5% |
| O1_17 | 35, 58, 28 | 1.16 mm² (-38%) | 4,251 ± 168 (0%, p = 0.95) | 266 kPa (+14%) | +4.5% |
| O1_05 | 43, 56, 19 | 1.33 mm² (-29%) | 5,490 ± 719 (+30%, p = 0.07) | 261 kPa (+12%) | +7.2% |
| O1_01 | 37, 50, 39 | 1.34 mm² (-28%) | 3,829 ± 388 (-9%, p = 0.33) | 206 kPa (-12%) | -10.5% |
| O1_03 | 29, 52, 21 | 1.62 mm² (-13%) | 5,228 ± 690 (+24%, p = 0.11) | 232 kPa (0%) | +4.4% |
| O1_25 | 40, 44, 13 | 1.85 mm² (0%) | 4,206 ± 492 (-1%, p = 0.96) | 199 kPa (-14%) | +2.1% |
| O1_14 | 30, 38, 8 | 2.19 mm² (+18%) | 4,607 ± 213 (+9%, p = 0.31) | 180 kPa (-23%) | +3.4% |

H2 reference for this table: 1.86 mm², 4,230 ± 690, 233 kPa, metal +6.6% (flow-slice figure). O1_17 was the best all-round shape (also 23% fewer platelets per mm² than H2, wall shear 0.766 against 0.750 Pa). The pattern: a large base fillet (55 to 60 µm) with a 25 to 40 µm side taper gives the least slow flow while the fillet keeps strength high.

### 6. Crimp and expand (6 December)

| Design | Reaches 1.1 mm? | Strain after crimp / expand vs bare | Pressure to 3.2 mm vs bare | Recoil | Verdict |
|---|---|---|---|---|---|
| bare | yes | 0.30 / 0.67 | 107 kPa | 5.8% | reference |
| F1 | yes | +2% / -2% | -6% | 5.8% | pass |
| R2 | yes | +2% / -5% | -20% | 5.8% | pass |
| F2 | yes | -23% / -34% | -81% | 4.6% | pass |
| T2 | yes | -22% / -34% | -88% | 4.3% | pass |
| H1 | no, collides at 2.27 mm | -27% / -46% | +93% | 6.1% | fail |
| H2 | no, collides at 2.47 mm | -6% / -9% | +164% | 5.3% | fail |
| O1_17 | no, 2.53 mm | +3% / +8% | +195% | 4.9% | fail |
| O1_15 | no, 2.44 mm | +6% / +14% | +206% | 4.8% | fail |
| O1_01 | no, 2.40 mm | -7% / -8% | +133% | 5.2% | fail |
| O1_05 | no, 2.40 mm | -2% / +6% | +189% | 5.0% | fail |
| O1_25 | no, 2.32 mm | -10% / -19% | +129% | 5.5% | fail |
| O1_03 | no, 2.46 mm | expansion diverged | | | fail |
| O1_14 | no, 2.38 mm | expansion diverged | | | fail |

Only F1, R2, F2 and T2 pass. Every design with a base fillet fails for the same reason: the fillets of the two arms meeting at a crown run into each other in the V just inside the crown at 2.27 to 2.53 mm. Foreshortening is 5.4 to 6.6% for all designs; wall coverage after release is 21% without fillets and 34 to 46% with them. So the designs that won on flow and strength (H2, O1_17, O1_15) cannot be crimped onto a balloon as drawn.

## Decisions and the reasons for them

* Faired struts replaced denticles because every denticle design was worse than bare on the wall, and laminar coronary flow gives riblets nothing to suppress.
* Height-matched controls were added because "denticle" was confounded with "taller strut".
* The medium mesh became the standard after the coarse mesh was shown to inflate sharp-corner adhesion by up to about 2 times.
* H1 was run only after F1 and F2 both passed a pre-set rule on the medium mesh (adhesion z < -2, lower low-shear area, higher wall TAWSS).
* The real LAD waveform replaced the generic one, and bare was rerun with it so comparisons stay fair.
* Five platelet seeds per design became the standard for comparing designs; three per shape in the optimizer to save cost.
* Slow-flow area counts wall plus strut surface, because fillets hide part of the wall.
* T2's platelet numbers are excluded everywhere (including the optimizer's platelet model) until the tracking issue is found. Its flow numbers stand.
* Aggregation was left out of the optimizer objectives (5 to 22 simulated clumps per run, 25 to 50% seed spread).
* Strength constraints use crush resistance, not the crown-tip peak strain, which exceeds fracture in every design including bare.
* Bayesian optimization (qLogNEHVI) instead of RL, because evaluations are expensive and few.
* Round 1 started from H2 because it was the best all-round design after the strength test.
* Results go on new branches, never main, never force-pushed. The repo is public and Aditya approved pushing results to it.

## Open issues

* T2 platelet tracking (fixed 7 December; see the update above). T2 showed about 10 times the adhesion of every other design, consistently across 5 seeds. Checked: the CFD strut surface matches the STL to about 1 µm, only 4 of 1,389 deposits sit inside the solid, near-strut velocities are normal or higher. Free platelets pile up in the stent region (about twice bare's count, a third as many leaving downstream). Suspected cause: the platelet model's interpolation or removal logic on this low, gently sloped shape. Not found. It has to be fixed before the optimizer explores long thin tapers.
* Fine-mesh bare flow run. Attempted 14 December (4.0 to 4.4 million cells) and cut: a full run projected 21 to 24 h and about $60 per design. Never completed. It would show whether the about 40% platelet effect has converged with mesh. Estimated 4 to 6 hours on a 16-core computer, about $7 to $15 (estimate from 2 December, uncertain).
* Fillet designs fail crimping. Proposed fix (untested): keep the base fillet inside the original 100 µm footprint by carving it into the side walls. It will give up much of the strength gain, which came from the added width. A fillet only on the outer side of each crown would not help much, because crimped arms lie almost parallel.
* Fabrication. Electropolishing probably cannot make a concave base fillet ("as far as I know" in the original write-ups, so uncertain); the 7 µm taper edges of F2 and T2 and the 10 µm fillet lips are below the assumed 25 µm limit. Needs a check with someone who makes stents.
* Fatigue: tested 15 December for bare, F1, R2, O3b_01, O3b_02 (safety factor about 0.9 at the worst 0.1% of metal); F2 and T2 not tested. F2 and T2 see 13 to 16 times bare's peak elastic stress at the thin edges.
* 11 round-1 shapes never screened, and O1_09 never finished.
* Denticle results were never repeated on the medium mesh or with seeds; an undercut parametric denticle was suggested to test why Sanhita's design is worse.
* Planning-document problems listed in `docs/PROJECT_SUMMARY.md` section 5 (unrelated *Blakeslea trispora* text in `sf27.docx`, coronary vs aortic target, stent vs stent graft, missing risk and safety section, unspecified biological methods, fabrication resolution). Not recorded whether any have been fixed.
* `cfd/results/optimization_scope.md` exists only on Aditya's Mac, uncommitted, at Aditya's request. It is not on GitHub. Its content as reported in the session is summarized under "Next step" below.

## Next step on the table: optimizer round 2

Not decided. Aditya has not said whether to run it. What has been proposed:

* Change the fillet so it stays inside the strut's original 100 µm width, instead of adding width outside the footprint. This needs geometry changes in both `cfd/pipeline/geometry.py` (`FairingParams.fillet_um` adds the fillet outside the footprint) and `cfd/strength/crown_fea.py`.
* Make "crimps to 1.1 mm without collision" a hard constraint, checked with `crimp_expand.py`, alongside crush resistance at least bare's and metal at most +10%.
* Carry O1_15 and O1_17 forward as starting points. The pattern from round 1 (large fillet plus 25 to 40 µm taper) may not survive the inset-fillet change.
* Before exploring long thin tapers, fix the T2 tracking issue.

From the original scope (session summary of the uncommitted `optimization_scope.md`): five parameters cover all designs (shoulder radius 0 to 50 µm, taper length 0 to 60 µm, edge thickness 7 to 50 µm, base fillet 0 to 50 µm, strut width 80 to 120 µm; width needs extra geometry code). Proposed full plan was a 64-design screen (about $5), 6 rounds of 4 full evaluations (about $65) and a 3-design confirmation (about $5), about $75 total over 1 to 2 days on 4 computers; fallback was a 30-design grid (screen about $3, best 8 at full fidelity about $20). Final validation for the 2 or 3 chosen designs: fine-mesh flow with 10 platelet seeds, fine-mesh crown test and a whole-stent crush test, crimping with contact, a fatigue check against L605 limits, then the planned lab tests.

## Lessons learned

* The coarse mesh inflates adhesion at sharp corners (bare fell 43% on the medium mesh). Rank platelets only on the medium mesh or finer.
* Single-seed counting-noise z-scores understate the real spread by about 2 times. Use several seeds.
* Watch the optimizer for model flaws it can exploit (T2-like artifacts).
* Cloud computers: 7-day idle lifetime, save results to the Space as each job ends, and do not delete a computer before its results are pushed. Six of eight were lost overnight on 5 December with their screen results, and the screen had to be rerun.
* Put a time limit on CalculiX. In the screen rerun the strength step failed or hung on 11 of 25 new shapes.
* Meshing: midside nodes on straight edges stop the fillet side-wall step from turning elements inside out (H1/H2 first runs). H2's release step needed the end-of-expansion force (0.519 N) ramped to zero (`--release-force`) to converge.
* The first strength run read the crush force wrongly and took almost an hour per design; both were fixed before the reported results.
* File transfer: one `.tgz` per folder in the Space, not many files (one transfer made about 40 clutter items). Delete transfer items afterwards. Do not extract same-named tarballs from several computers on top of each other.
* After the reorganization, cloud computers must check out the whole branch, not only `cfd/`.

## Costs

Blob compute was covered by Blob's free allowance on 2 December ($250 a day at that time; no card on file). Recorded figures:

* LAD medium runs, 4 designs: estimated $8 to $10 (actual not recorded).
* 5-seed runs, 4 designs: about 1.5 hours on 4 computers (cost not recorded; roughly $5 by the $0.81 per hour rate, an inference).
* Three follow-up designs (R2, H2, T2): 3.5 to 4 hours on 3 computers (cost not recorded).
* Strength test, 7 designs plus mesh check: not recorded.
* Optimizer round 1: about $45 (screen about $15 including the lost first attempt's rerun, full runs about $30).
* Crimp and expand, 14 designs: about $10.
* Steps 1 and 2 (14 to 15 December): about $322 (helper sessions plus computers; flow and platelet runs took about twice as long as timed, idle workers about $22, abandoned fine mesh about $30).
* Per-evaluation: full evaluation about $3 to $4 and 3 to 4 hours on one 8-core computer; screen about 12 minutes and $0.16. Medium pulsatile flow 73 to 168 minutes; each platelet seed 35 to 47 minutes on one core; crown test 21 to 49 minutes (about 25 at standard mesh).

## How Aditya wants this work done

* Push results to new branches on GitHub, never to main, no force-push, no merges unless asked. Keep raw OpenFOAM fields out; nothing over 50 MB.
* Parallelize long runs across cloud computers as much as reasonable, so nothing depends on his laptop staying awake.
* Text him updates as work finishes.
* Use the natural-writing skill for anything written. On slides, minimize abbreviations and spell terms out.
* The agent's name is Blobbert.
* Don't send anything to anyone on his behalf for this project.
* Mention cost before starting compute; a spend cap applies only if he sets one.
* Clean up transfer files in his Space, and pause computers when done.

## Where everything lives

* Repository: https://github.com/adityatummala5/sanhita-s-science-fair-project (public). Everything lives on `main` (merged 14 and 18 December 2026); results branches are merged there when Aditya asks.
* Layout: `docs/science_fair/` (plan documents), `cad/original/` (`stent fr.stl` and other originals), `cad/denticle_sector/`, `cad/faired_struts/` (F1 and F2 full-stent STLs), `cfd/` (pipeline), `cfd/strength/`, `cfd/opt/` (optimizer and `results/round1/`), `cfd/tools/`, `cfd/results/1_denticles_generic_waveform/`, `2_mesh_check_generic_waveform/`, `3_lad_waveform/`, `4_structural/` (`strength/`, `crimp_expand/`), `5_validation/`, `deck/`. Per-experiment reproduction steps are in `docs/REPRODUCING.md`.
* Each results folder has a README with method, numbers and caveats; this file summarizes them.
* Deck: `deck/DentiFlow_results_deck.pptx` and `.pdf` (24 slides after the strength update; crimp and optimizer results are not in it), with Space copies "dentiflow-results-deck" (PowerPoint) and "dentiflow-results-deck-pdf". Figure data in `deck/DentiFlow_deck_figure_data.xlsx`.
* Aditya's Mac: checkout at `~/sanhita-s-science-fair-project` (reorganized), plus an older Claude Code clone at `~/Documents/SunnyProject/sanhita-s-science-fair-project` with a Docker setup. The uncommitted `cfd/results/optimization_scope.md` is in the first.
* Cloud computers (paused, 7-day idle lifetime as of 6 December): `dentiflow-lad-f2-ef1b`, `dentiflow-lad-h1-ef1b`, `dentiflow-opt-11-ef1b` to `dentiflow-opt-16-ef1b`. `dentiflow-lad-bare-ef1b` and `dentiflow-lad-f1-ef1b` no longer exist.
* The original Claude Code work was the cloud session "Microvortex generators for biofouling prevention" in the Claude desktop app (branch `claude/dreamy-ptolemy-9bc6pl`).

### Other branches not merged

Several `claude/*` branches from late November hold work that is not in the reorganized branch. They were not reviewed for this file beyond their commit messages:

* `claude/confident-ramanujan-i8ga1i`: proposal rewritten for EVAR (aortic covered stent grafts), a two-scale EVAR CFD pipeline, an 11-design by 3-seed platelet screen, literature notes.
* `claude/busy-dirac-htbs24`: EVAR graft with an overlapping denticle lining, smooth vs denticle graft results.
* `claude/festive-goldberg-rg3r9z`: EVAR helical-ridge graft CFD and a digitised AAA waveform.
* `claude/zealous-darwin-8t1fgu`: EVAR experimental plan and run manifest.
* `claude/friendly-cori-vjyjhl`: helix-angle denticle swirl screen with cyclic sides (swirl negligible).
* `claude/hopeful-rubin-ztlw37`: design sheets for Sanhita's denticles, D3 and D4.
* `claude/relaxed-bohr-3w6kh7`: a `SETUP.md` local setup guide.

These relate to the coronary vs aortic question in `docs/PROJECT_SUMMARY.md`; which target the project uses is not recorded as settled, though all work from December on is coronary.
