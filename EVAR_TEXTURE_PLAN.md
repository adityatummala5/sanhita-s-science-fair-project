# Plan: Textured stent-graft surfaces in a simulated abdominal aortic EVAR

**Status:** revision 2, 2026-11-29. Stage G1 (helical ridge in the iliac limb vs smooth graft) has been run; see section 1b and `cfd/results/evar_helical/README.md`. This revision moves the target from the limb to the **main body and bifurcation**, where the smooth graft's low-shear wall actually sits, and replaces the generic inlet waveform with a digitised one.
**Replaces:** the coronary stent setup. The coronary results (`cfd/results/`) are kept as the **pilot study** that motivates the design choices below.

---

## 0. Bottom line

- **The low-shear wall is in the main body, not the limbs.** On the smooth graft, 100% of the main body and the start of its taper sit below 0.4 Pa. The iliac limbs have none. Textures in the limb (G1) were aimed at the wrong place.
- **The body's low shear is set by its size, and that makes it hard for texture to fix.** Body wall shear is uniform (0.27–0.29 Pa everywhere). It is low because a Ø26 mm tube carries ~1 L/min slowly, not because of a local separation zone. Wall shear scales roughly as Q/D³, so a texture on a fixed-diameter body has little to work with.
- **G1 showed that swirl ≠ wall shear.** A helical ridge made the limb flow swirl 4–5× more but changed mean limb wall shear by ~1%, and it added low-shear strips along its own edges.
- **My expectation, written down now:** no surface texture will raise body wall shear by more than ~10%. Multi-start swirl ridges in the body (B1) are the best texture candidate, but given G1 their odds are low. **Geometry** (a shorter or tapered main body, B2/B3) will clearly help, and it is included as the **benchmark** for what a meaningful improvement looks like. Micro-textures can only change *where platelets stick*, so they stay in the patch model.
- **The design is built so that either outcome is a result.** Every design has a control, predictions are written before running, and a known-bad texture is included to show the method can detect harm.

---

## 1. What the coronary pilot taught us

| # | Finding (coronary, coarse mesh, 1 seed) | What it means for EVAR |
|---|---|---|
| L1 | Hemodynamic cost grew with denticle height | Keep features low, or make them recessed rather than raised |
| L2 | Separate bumps beat a uniformly thicker surface: flow passes between them | Prefer discrete or streamwise-open features over continuous transverse ones |
| L3 | Same height, opposite outcome: Sanhita's undercut denticles gave 2.7× adhesion, D4 was neutral | Shape matters. Test the undercut directly, and keep it as a negative control |
| L4 | Spacing, smoothing and orientation (D5–D8) changed very little | Don't spend runs on fine parameter sweeps of the same denticle |
| L5 | Laminar flow leaves riblets nothing to suppress | Same issue in the aorta (section 2). Test it directly rather than assume it |
| L6 | Aggregation was dominated by chance runaway clusters | The primary metric is direct adhesion. Use ≥3 seeds per design |
| L7 | Every stented mesh failed `checkMesh` | Fix mesh quality before any EVAR result counts |

## 1b. What the EVAR helical-ridge run (G1) taught us

Idealised bifurcated graft (Ø26 mm body, Ø13 mm limbs), half model, 3 cycles, ~1.4–1.6 M cells. Ridge 1.0 mm tall, pitch 78 mm, in the limb, compared against a smooth graft meshed identically.

| # | Finding | What it means for the next designs |
|---|---|---|
| L8 | Ridge raised limb helicity 4–5× (LNH 0.029 → 0.073), but limb TAWSS changed +1.1% and OSI −1.3% | Swirl is not a proxy for wall shear. Judge every design on wall metrics, not helicity |
| L9 | Ridge edges became low-shear strips: limb area < 0.4 Pa 0% → 1%; RRT 95th percentile +27% | Protruding features create their own low-shear pockets (agrees with L1). Keep ridges low and few |
| L10 | Smooth graft: body 100% < 0.4 Pa (uniform 0.28 Pa); start of taper 100%; front/back taper faces 56%; outer side walls 38%; flow divider 9%; limbs 0% | Target the body and the start of the taper. The divider is not the problem |
| L11 | The generic triphasic waveform put OSI at ~0.3 everywhere, so the "OSI > 0.1 area" endpoint read 100% for both designs. Les et al. 2010 report that AAA patients' averaged infrarenal waveform is **biphasic** | Use the digitised AAA-cohort waveform (section 2). The generic shape was wrong for this population, not just approximate |
| L12 | Absolute threshold 0.4 Pa covers the whole body, so it cannot rank body designs | For the body, use the TAWSS distribution (mean, 5th percentile) and the **relative** low-shear area |
| L13 | A zero-pressure outlet went unstable during diastolic reverse flow | Keep the fix: flux-matched Womersley profile at the outlet, ~4 limb diameters downstream of anything being tested |
| L14 | Pressure drop +2.6%, displacement force +3.0% for a 1 mm ridge | A low ridge passes the force criterion. Larger features will need checking |

---

## 2. The EVAR flow environment

| Quantity | Value | Basis |
|---|---|---|
| Infrarenal mean flow, rest | 17.5 mL/s ≈ 1.05 L/min | Les et al. 2010 (Cardiovasc Eng Technol 1:39–51), 43 AAA patients, PC-MRI: 17.5 ± 5.4 mL/s |
| Waveform | **Averaged infrarenal waveform of the AAA cohort (biphasic)**, digitised from Les et al. 2010, scaled to its reported mean | Replaces the generic triphasic shape used in G1 (L11). Pending: the source must be digitised (section 7) |
| Period | From the same paper if reported; otherwise 0.9 s as before | |
| Graft main body | Ø 26 mm, straight 25 mm, then tapering into the bifurcation at 50 mm | As in G1 |
| Iliac limbs | Ø 13 mm, 30° total angle, extended to ~4 diameters past any tested feature | As in G1 (L13) |
| Aneurysm sac | Excluded: the flow domain is the graft lumen only | Standard for EVAR CFD |
| Blood | Carreau, ρ = 1060 kg/m³: same constants as the pilot | Keeps the studies comparable |
| Walls | Rigid, no-slip | Limitation |

**Derived numbers:**

| | Main body (Ø 26 mm) | Each limb (Ø 13 mm) |
|---|---|---|
| Mean Reynolds number | ~260 | ~260 |
| Womersley number | ~19 | ~9.5 |
| Mean velocity | ~3.3 cm/s | ~6.6 cm/s |
| Smooth-graft TAWSS (G1 control, generic waveform) | 0.28 Pa | 0.59 Pa |

What these imply:

- **Still laminar at rest.** The shark-riblet mechanism (drag reduction in *turbulent* flow) remains mostly irrelevant, as in the pilot.
- **The body is a slow, wide, nearly uniform-shear tube.** A local texture can only redistribute shear locally. It cannot add the flow the body lacks.
- **Flow reversal matters for directional shapes.** It may be weaker with the biphasic AAA waveform, but symmetric or streamwise shapes are still safer.

---

## 3. Method: two scales

A 50 µm texture cannot be meshed across a 26 mm × 150 mm graft. Split the problem in two:

**Global model (whole idealised EVAR, smooth or with mm-scale features)**
- Realistic flow; risk map (low TAWSS, high OSI and RRT) per region; the near-wall shear waveform τ(t) at chosen sites.
- The place to test **macro designs** in the body (multi-start ridges, body shape), which change the global flow.

**Patch model (a ~3 × 2 × 2 mm block of graft wall with texture on the floor)**
- Periodic front/back and left/right, so the texture repeats as it would across a whole fabric surface.
- Driven by a time-varying flow rate, tuned so that the **smooth** floor reproduces τ(t) taken from the global model.
- Cheap (~0.5 M cells); resolves textures at 5–10 µm.
- **Its geometry is the same as a flat test coupon**, so any later bench test can use exactly the simulated geometry (fixes issue 9 in `PROJECT_SUMMARY.md`).

**Patch sites**, taken from the new smooth baseline (Stage 1):
- **Site A (primary):** main-body mid-wall (x ≈ 15 mm). This is the lowest, most uniform shear and the largest low-shear area.
- **Site B (robustness check):** front/back face at the start of the taper (x ≈ 30–40 mm). Same low shear, but the flow is converging.

**Global regions reported separately:** body (x < 25 mm), taper front/back faces, taper outer side walls, flow divider, limb.

---

## 4. Designs to test, ranked by expected success

Here "success" means beating the smooth graft on the endpoints in section 5. The odds are my judgment from the pilot, from G1 and from the literature, not data.

**Global designs (body and bifurcation):**

| Rank | ID | Design | Key dimensions | Why it's in | Prediction vs smooth | Odds |
|---|---|---|---|---|---|---|
| bench | **B2** | **Short main body**: the divider moved ~15 mm upstream (straight body 10 mm, divider at 35 mm) | Same diameters; only the body length changes | Removes low-shear wall instead of trying to fix it. Seal length is set by the stent at the neck, not the body length | Body + taper low-shear *area* drops roughly in proportion to the removed length; TAWSS per mm² unchanged | **High** (geometry benchmark, not a texture) |
| bench | **B3** | **Conical body**: Ø26 mm at the seal zone tapering to Ø20 mm before the divider | Taper over x = 10–50 mm | TAWSS ∝ 1/D³: Ø26 → Ø20 predicts ~2× wall shear where the body is narrowed | Body TAWSS clearly up; pressure drop up (must stay within criterion 5) | **High** (geometry benchmark) |
| 1 | **B1** | **Multi-start helical ridges in the body** ("rifling"): 4 low ridges through the body and start of the taper | h 0.5 and 1.0 mm (2–4% of Ø26); pitch ~78 mm (3D) | Swirl generated where the shear is low, carried into the taper; four starts spread the effect around the wall instead of one strip | TAWSS +0–5%; new low-shear strips at ridge edges (L9) | **Low** (G1 showed swirl ≠ wall shear, L8) |
| ref | G1 | Limb helical ridge (done) | h 1.0 mm, pitch 78 mm | Completed; rerun once with the new waveform so it is comparable | ≈ smooth on wall metrics | Done: failed criterion 3 |
| — | B0 | **Smooth graft** | — | **Control** | — | — |

**Patch textures (at Site A, then B):**

| Rank | ID | Texture | Key dimensions | Why it's in | Prediction vs smooth | Odds |
|---|---|---|---|---|---|---|
| 1 | P5 | **Plateau-and-groove / shallow dimples**: mostly flat surface with narrow recessed streamwise grooves or shallow dimples (depth/diameter < 0.1) | Groove 30 µm wide × 20 µm deep, 150 µm pitch; or dimples Ø150 × 15 µm | L1: nothing protrudes; most of the surface keeps full shear | Within ±10%; deposits concentrate in grooves | Low–fair |
| 2 | P1 | **Shark-scale streamwise riblets**: scalloped profile, aligned with flow | s = 100 µm, h = 50 µm | The classic shark-skin texture; symmetric under flow reversal | Within ±10%; low shear in the valleys | Low |
| 3 | P3 | **Low parametric denticle** (D3-like, 25 µm, no undercut), forward and reversed | Pilot `DenticleParams`, h = 25 µm | Replicates the pilot's neutral D3/D4 result | Within ±10% | Low |
| 4 | P2 | **Flow-scaled riblets**: same shape as P1, spaced at ~15 viscous lengths | Recompute spacing from the Site A shear (~0.3 Pa gives larger viscous lengths than the 1 Pa used before) | Best case for the shark mechanism; P1 vs P2 isolates scale | Neutral to worse | Low |
| ref | P0b | **Woven polyester weave** | Amplitude ~20–40 µm, pitch ~200–300 µm (confirm from published SEM images) | Is any design better than what is used clinically? | Slightly worse than smooth | Reference |
| neg | P8 | **Transverse ridges**: P1 rotated 90° | s = 100 µm, h = 50 µm | Orientation control; shows the method detects a bad texture | Clearly worse | Negative control |
| neg | P6 | **Sanhita's undercut denticle**, re-meshed onto the patch floor | From her CAD, 43 µm | Does the pilot's strongest result (L3) replicate? | Clearly worse | Negative control |
| — | P0 | **Smooth floor** | — | **Control** | — | — |

**Mechanism study (if time allows):** P7, an undercut parametric denticle with the same height and footprint as P3. If P7 ≈ P6 and P3 ≈ smooth, the undercut is the cause.

**Deliberately excluded:**
- **Further limb designs** (other G1 pitches or heights): the smooth limb has no low-shear area to fix (L10).
- **Sub-platelet microtexture (~2 µm, Sharklet-like):** its proposed benefit is reduced contact area, which the point-platelet model cannot capture. Keep it for any wet-lab phase.
- **Fine sweeps of denticle spacing, smoothing and orientation** (L4).

---

## 5. Endpoints and decision rule

Fix these **before** running.

**Primary endpoint, global designs:** area-weighted mean TAWSS and 5th-percentile TAWSS over the **body + taper** region, plus the **relative** low-shear area there (TAWSS < 50% of the smooth graft's body mean). The absolute 0.4 Pa threshold is reported but cannot rank designs in the body (L12).

**Primary endpoint, patch:** platelets directly adhered per mm² of **projected** wall area after 3 cardiac cycles, mean of 3 seeds.
- Projected, not wetted, area: a texture that adds surface but keeps adhesion per wetted area constant still puts more platelets on the patient's graft.

**Secondary endpoints:**
- **Patch:** TAWSS, OSI, RRT; relative low-shear area fraction; fraction of deposits in valleys or grooves.
- **Global:** OSI and RRT (mean and 95th percentile) per region; helicity (reported, but not a success measure, L8); pressure drop; **displacement force on the graft** (migration is a real EVAR failure mode).

**A design counts as a success only if all of these hold:**
1. Primary endpoint improves by ≥ 10% vs smooth (patch: with the difference > 2 SD of the seed-to-seed spread).
2. The result holds on the medium mesh: the endpoint changes < 10% from coarse to medium.
3. The relative low-shear area is not worse than smooth, **and** the RRT 95th percentile is not more than 10% worse (catches the edge-strip effect seen in G1, L9).
4. Patch: holds at Site A, and at Site B is at least not worse.
5. **Global designs:** pressure drop +< 5% and displacement force +< 5% vs smooth. B3 may fail this; report it either way.

**Written predictions (record them in the project notebook now):**
- B2 and B3 pass criterion 1; B3 may fail criterion 5 on pressure drop.
- B1 fails criterion 1 (TAWSS change < 10%) and may fail criterion 3.
- P1, P3 and P5 land within ±10% of smooth; P2 and P0b slightly worse; P8 and P6 clearly worse.
- So no *texture* passes. If that holds, the project's conclusion is that wall shear in an EVAR body is governed by device geometry, and textures can at most redistribute where platelets stick.

---

## 6. Run order

| Stage | Runs | Purpose | Compute (4 cores)* |
|---|---|---|---|
| **0. Inputs and validation** | Digitise the Les et al. 2010 waveform; straight smooth tube vs the exact Womersley pipe solution; smooth patch vs the exact oscillating-channel solution | Correct inlet (L11); prove both models give known answers (target WSS error < 3%) | ~4 h |
| **1. New smooth baseline** | Smooth EVAR at coarse/medium mesh with the new waveform | Mesh independence; region risk map; τ(t) at Sites A and B | ~20 h |
| **2. Geometry benchmarks** | B2, B3 vs smooth | Size of a real improvement | ~15 h |
| **3. Body texture** | B1 at h = 0.5 and 1.0 mm vs smooth; G1 rerun with the new waveform | Test the best texture idea where the problem is | ~25 h |
| **4. Patch screen** | P0, P0b, P1, P2, P3 (forward and reversed), P5, P6, P8 at Site A; flow plus platelets, 1 seed | First ranking, about 9 runs | ~30 h |
| **5. Confirmation** | Top 2 patch textures + P0 + P6: medium mesh, 3 seeds, plus Site B | Apply the decision rule | ~25 h |
| **6. Mechanism (optional)** | P7 vs P3 vs P6 | Explain the shape effect | ~8 h |

\*Global runs are scaled from G1's **measured** cost: 1.4–1.6 M cells, 5–10 h per design for 3 cycles on 4 cores. Fine features with high local velocity (e.g. the smooth control's refined helical path) roughly halve the time step. Patch runs are scaled from the pilot (0.35 M cells, 22 min per cycle); treat those as ±2× estimates. Total **~125 h**. Stages 2 and 4 can run side by side on separate machines.

---

## 7. Code work needed (existing pipeline in `cfd/`)

| Piece | Change |
|---|---|
| `config/` + `evar/waveform_evar.py` | **Digitised AAA infrarenal waveform CSV** (`time_s,flow_mL_s`), scaled to the paper's mean. Blocked: the session's network policy denies `pmc.ncbi.nlm.nih.gov`, `link.springer.com` and `europepmc.org`. Either allow one of them, or supply the paper's figure or table |
| `evar/geometry_evar.py` | Multi-start ridges in the body (B1): reuse `build_ridge` with the body axis and radius, N phase-shifted starts. Body-shape options: shorter body (B2: `x_taper`, `x_div` are already parameters); conical body (B3: new radius-vs-x law in `sd_body`) |
| `evar/post_evar.py` | Regions: body, taper front/back, taper side walls, divider, limb. Body-relative low-shear threshold. RRT 95th percentile in the decision table |
| `run_evar.py` | Keep the flux-matched outlet (L13). Refinement regions follow the B1 ridges, with the same refinement in the smooth control |
| Patch model | Periodic patch generator with the texture library; time-varying flow-rate forcing; platelets with periodic wrap-around (whole graft surface reactive, so only *relative* comparisons are valid) |

---

## 8. Limitations to state up front

- **Straight, idealised limbs.** Clinically, limb occlusion is the dangerous thrombotic event, driven by kinking, tortuosity and extension into the external iliac artery. A straight idealised limb shows no low-shear area (L10) and so understates limb risk. Retargeting to the body follows from this model, not from the clinical literature.
- Rigid graft walls; no aneurysm sac flow or endoleaks.
- Laminar model; resting flow only.
- The patch model assumes the texture doesn't change the large-scale flow: justified for features under ~100 µm, not for B1, which runs in the global model.
- Platelet model: collagen rate constants, simplified activation, no shear-induced activation, no detachment, initial adhesion only.
- Contact-area effects of microtexture are not modelled.

---

## 9. Document changes this plan triggers

- **Target vessel:** an **abdominal** aortic stent graft (EVAR). The title brainstorm in `2027_proj.docx` was thoracic. Pick abdominal everywhere.
- **"Stent" vs "stent graft":** EVAR devices are stent grafts; the texture sits on the graft's luminal fabric surface.
- **Research question, suggested rewrite:** *"Can bio-inspired surface textures on an abdominal aortic stent graft reduce low-shear flow and platelet adhesion, and how do they compare with simply changing the graft's shape?"*
- **Hypothesis:** rewrite it to match the predictions in section 5.
- **Coronary work:** the pilot that produced L1–L7. **G1:** the first EVAR experiment, which produced L8–L14 and the retargeting to the body.
