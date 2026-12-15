# Platelet rerun with the fixed model (step 1A, medium mesh, real LAD waveform)

Run 14-15 December 2026 by Blobbert. Every platelet number from before 7 December came from a model with a strut-distance error (see `../t2_tracking_check/README.md`), and every number from before 14 December used a resting adhesion constant k_rs ten times too low (3.7e-6 m/s instead of Sorensen et al.'s 3.7e-5 m/s; fixed in commit d92d6da). These runs use the fixed model with k_rs = 3.7e-5 m/s.

## Method

* Flow: each design's pulsatile flow was solved again (OpenFOAM v2406, medium mesh, Carreau blood, LAD waveform from Chiastra et al. 2013 scaled to Case A, 2 cycles of 0.9 s, metrics from cycle 2). Flow metrics per case are in `../s12_flow_cases/medium/<design>/`.
* Platelets: `pipeline/platelets.py` defaults (edge distance, reflecting strut walls, Sorensen kinetics with k_rs 3.7e-5, k_as = k_aa 4.6e-5 m/s), 1.8 s, fixed parcel weight W = 8 platelets per parcel (`seeds.py --weight 8`, the same for every design and package). Bare and R2: 10 seeds; the other designs: 5. Seeds differ only in the random numbers.
* W was chosen from a timed bare run (Newtonian case, same geometry). W = 8 gives 1,100 to 2,000 adhered parcels per seed, far more than needed for counting noise; seed-to-seed spread is 2 to 5%.
* `tools/fixed_model_summary.py` scans every design folder here (helper C's round-3 shapes O3_24 and O3b_01 to O3b_06 included) and writes `platelet_summary.csv` (mean, SD, deposits per mm2, luminal vs side, percent change and Welch t-test against bare), `pairwise_faired.csv` (Welch t-tests for every pair of non-bare designs with Holm-adjusted p-values) and `flow_summary.csv` (re-solved flow against the old numbers).

## Results

| Design | Seeds | Adhered (mean ± SD) | vs bare | Deposits per mm2 | vs bare | On luminal face |
|---|---|---|---|---|---|---|
| bare | 10 | 15,755 ± 409 | | 4,816 | | 43% |
| F1 | 5 | 13,901 ± 304 | -11.8% | 4,343 | -9.8% | 53% |
| F2 | 5 | 12,557 ± 201 | -20.3% | 4,961 | +3.0% (p = 0.07) | 48% |
| H1 | 5 | 14,842 ± 357 | -5.8% (p = 0.002) | 3,985 | -17.3% | 55% |
| R2 | 10 | 12,318 ± 275 | -21.8% | 4,066 | -15.6% | 58% |
| H2 | 5 | 13,464 ± 406 | -14.5% | 3,513 | -27.1% | 63% |
| T2 | 5 | 9,085 ± 498 | -42.3% | 4,416 | -8.3% (p = 0.01) | 0.2% |
| O1_17 | 5 | 13,165 ± 641 | -16.4% | 2,717 | -43.6% | 41% |
| O3_24, O3b_01 to O3b_06 | 5 each | 13,205 to 13,979 | -11.3 to -16.2% | 4,137 to 4,249 | -11.8 to -14.1% | 58 to 63% |

Welch p < 0.001 against bare unless shown.

* The fixed model cuts the faired-design benefit from the old 38 to 47% to 6 to 22% fewer adhered platelets (H1 6%, F1 12%, H2 15%, O1_17 16%, F2 20%, R2 22%). Every faired design still beats bare. The drift-corrected walk (sensitivity variant e) is the check on this headline: with it R2 is 23.6% below bare (`../sensitivity/README.md`).
* T2's 42% cut is not a fair win: almost none of its platelets reach the luminal face (0.2%), because its low taper leaves no luminal face to speak of, and per mm2 it is only 8% below bare.
* Per mm2 of stent, the fillet designs lead: O1_17 -44%, H2 -27%, H1 -17%. Their fillets add wetted area, which spreads the deposits.
* Pairwise among the 13 non-bare designs (78 comparisons; Holm-adjusted for multiple comparisons): 22 pairs differ at adjusted p < 0.05 on adhered platelets. R2 has fewer than F1, H1 and O3_24 (adjusted p <= 0.001). R2 vs H2 is 9.3% (unadjusted p = 0.001, adjusted 0.08). The round-3 shapes cannot be told apart from each other (adjusted p = 1), and none beats R2 after adjustment (R2 7 to 12% lower, adjusted p 0.08 to 0.47).
* Flow matches the old runs: wall TAWSS (time-averaged wall shear stress), slow-flow area (area below 0.4 Pa on exposed wall plus struts) and wall low-shear percentage within 0.7% for all eight designs, pressure drop within 0.03%; recirculation volume, a tiny quantity, within 3.8% (H1).

## Caveats

* VTK 9.7 (pyvista 0.49) no longer splits polyhedral cells, so the platelet model interpolates flow from mesh points only; older environments may have added cell-centre points. All runs here use the same environment. The interpolated flow field is cached per case (`platelet_flowfield_<key>.npz`, not committed).
* Geometry: bare, R2, F1, F2 and T2 were built with manifold3d 4.0 (volume within 0.02% of the earlier builds); H1, H2 and O1_17 with manifold3d 3.5.5, because 4.0 breaks the fillet code.
* One flow case per design, one mesh, one waveform. Seed spread measures only the platelet model's randomness.
