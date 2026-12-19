# Mesh convergence: three-grid GCI for bare, R2 and O3b_02 (Run A)

Run 16 December 2026 by Blobbert on three 32-vCPU Blob cloud computers, one per design. Branch `blob/gci-5um-2026-12-16`. Step 1C (14-15 December) compared coarse and medium only; its section is kept at the end of this page.

## What was run

* Third grid "fine5" (`pipeline/case.py`): background 0.040 mm, wall level 1, stent level 3, so 5.0 um cells at the stent and 20 um at the artery wall (medium: 7.5 and 30 um; coarse: 10 and 40 um).
* Cells: bare 1,567,170, R2 1,471,131, O3b_02 1,492,449. checkMesh fails one check (non-orthogonality just under 65 degrees), the same single failure every coarse and medium mesh has; skewness 4.1 to 5.6 is lower than on the coarser meshes. The 2.0 M cell limit was not reached, so bg = 0.042 was not needed.
* Refinement ratios from cell counts, r = (N_finer / N_coarser)^(1/3): r21 (fine5 over medium) = 1.35, r32 (medium over coarse) = 1.22. Celik et al. 2008 ask for r above 1.3, so the medium-coarse step is on the small side, which makes the apparent order p less reliable.
* Flow: no medium t = 1.8 s fields survived step 1, so each worker solved one cycle on the medium mesh (`config/c1map.json`, 30 to 42 min on 18 cores), mapped its t = 0.9 s solution onto fine5 (`tools/map_to_fine.py --src-time 0.9`, nearest-cell mapping), and solved only the second cycle (0.9 to 1.8 s) on fine5 with 28 cores. The cycle averages (TAWSS, slow-flow area) come from fine5 flow only. The one-cycle medium solution matches the two-cycle one within 0.9% for wall TAWSS and 0.5% for slow-flow area, so one cycle reaches the periodic state. Fine5 cycle 2 took 67 min (R2), 94 min (bare) and 197 min (O3b_02, slowed by coarse seeds sharing its computer).
* Platelets: fixed model (`surface_distance="edge"`, `wall_mode="reflect"`, k_rs 3.7e-5 m/s), parcel weight 8, 5 seeds per design on fine5. Coarse: O3b_02 had no coarse case, so it was meshed, solved and seeded (5 seeds); bare and R2 coarse were re-solved and seeds 4 and 5 added to the 3 from step 1C. The re-solved coarse flow matches step 1C within 0.1%. Medium seeds are the step 1A ones (10 bare, 10 R2, 5 O3b_02).
* Medium O3b_02 flow numbers come from the round 3 optimizer run (`opt/results/round3/full/O3b_02_flow.json`); its cell count from the Run A one-cycle medium mesh (same preset).
* GCI: `tools/gci.py` (Celik et al. 2008, unequal ratios, checked against the paper's Table 1). Writes `gci.csv` (every quantity, design and mesh) and `design_vs_bare.csv` (each difference against bare with the discretization uncertainty on each mesh).

## Results

Values on coarse / medium / fine5, apparent order p, GCI on fine5 (GCI_fine21) and on medium (GCI_medium32).

| Quantity | Design | Coarse | Medium | Fine5 | p | GCI fine5 | GCI medium |
|---|---|---|---|---|---|---|---|
| Pressure drop (Pa) | bare | 11.399 | 11.400 | 11.427 | 7.0 | 0.04% | 0.005% |
| | R2 | 11.324 | 11.327 | 11.352 | 4.6 | 0.09% | 0.02% |
| | O3b_02 | 11.346 | 11.347 | 11.371 | 8.9 | 0.02% | 0.001% |
| Slow-flow area, wall + strut (mm2) | bare | 3.404 | 3.365 | 3.050 | 4.7 | 4.2% | 0.9% |
| | R2 | 2.825 | 2.777 | 2.473 | 4.0 | 6.7% | 1.8% |
| | O3b_02 | 2.663 | 2.588 | 2.420 | 1.1 | 21.6% | 14.5% |
| Wall TAWSS (Pa), oscillatory | bare | 0.600 | 0.638 | 0.606 | 0.67 | 29.9% | 52.2% |
| | R2 | 0.634 | 0.668 | 0.639 | 0.64 | 26.8% | 46.9% |
| | O3b_02 | 0.635 | 0.672 | 0.646 | 1.5 | 8.4% | 19.1% |
| Adhered platelets (mean of seeds) | bare | 19,034 | 15,755 | 12,842 | 2.2 | 31.1% | 48.5% |
| | R2 | 15,526 | 12,318 | 10,358 | 3.7 | 11.4% | 29.5% |
| | O3b_02 | 15,683 | 13,205 | 11,114 | 2.4 | 22.7% | 38.9% |

Platelet ratio against bare on the same mesh (mean ± standard error from the seeds; Welch t-test p against bare):

| Design | Coarse | Medium | Fine5 |
|---|---|---|---|
| R2 | -18.4% ± 1.8 (p = 3e-4) | -21.8% ± 0.8 (p = 3e-13) | -19.3% ± 2.2 (p = 4e-5) |
| O3b_02 | -17.6% ± 1.0 (p = 2e-6) | -16.2% ± 1.2 (p = 2e-7) | -13.5% ± 2.1 (p = 3e-4) |

Slow-flow area against bare: R2 -17.0% / -17.5% / -18.9%, O3b_02 -21.8% / -23.1% / -20.7% (coarse / medium / fine5). Wall TAWSS against bare: R2 +5.6% / +4.7% / +5.5%, O3b_02 +5.9% / +5.3% / +6.7%.

## What it shows

* Pressure drop is mesh-converged (GCI under 0.1%).
* Slow-flow area falls 9 to 10% from medium to fine5 for bare and R2 and 6.5% for O3b_02, more than the 1 to 3% from coarse to medium. The GCI on fine5 is 4 to 7% for bare and R2 and 22% for O3b_02, whose low apparent order (1.1) gives a wide band. The difference against bare is larger than the combined uncertainty on both meshes for both designs (`design_vs_bare.csv`).
* Wall TAWSS rises from coarse to medium and falls again on fine5 (oscillatory convergence), so its GCI (8 to 30% on fine5) is a loose bound rather than a measured error. Fine5 also refines the artery wall (20 vs 30 um), which a stent-only refinement would not. The R2 and O3b_02 gains over bare (+5 to +7%) are within that uncertainty on both meshes.
* Absolute platelet counts keep falling with refinement (bare 19,034, 15,755, 12,842) with no sign of levelling off; the extrapolated values are about 9,100 to 9,600 and GCI on fine5 is 11 to 31%. Absolute counts are not mesh-converged and should not be quoted.
* The platelet ratio against bare is what the study uses. For R2 it moves -18.4%, -21.8%, -19.3%: up and down by less than twice the seed noise, so no trend with mesh can be told apart from seed scatter, and R2 has 18 to 22% fewer platelets than bare on every mesh. For O3b_02 the margin narrows with each refinement, -17.6%, -16.2%, -13.5%, but each step is within about 1.2 standard errors. With 5 seeds per mesh the GCI of the ratio is noise-limited (flagged in `gci.csv`): its formal extrapolation (O3b_02 to -2%, p = 0.7) is not meaningful. O3b_02 still has 13.5% fewer platelets than bare on fine5 (p = 3e-4).
* On fine5, O3b_02 has 7.3% more platelets than R2 (p = 0.04); on medium the gap was 7.2%.

## Caveats

* r32 = 1.22 is below the 1.3 the method asks for; the apparent orders, and so every GCI, carry that weakness.
* Fine5 starts from a mapped medium solution, so its cycle 2 is its only cycle. The medium one-cycle check above suggests this is enough.
* 5 seeds per design on fine5 and coarse give a standard error of 1.5 to 4% on each mean. A firm verdict on whether O3b_02's margin shrinks with mesh needs about 15 to 20 seeds per mesh.
* Seeds 1 to 4 on the bare and R2 fine5 runs ran on one k-d tree thread (a scheduling bug in `tools/worker_queue.py`, fixed in this branch). That changes only run time, not results.

## Files

* `gci.csv`, `design_vs_bare.csv`: output of `python3 tools/gci.py` (rebuilt 18 December with all seeds).
* `seed_ratio_ci.csv`: output of `python3 tools/seed_ratio_ci.py`.
* `platelets/coarse/`, `platelets/fine5/`: seed summaries (medium seeds are in `../fixed_model_medium/`).
* `../s12_flow_cases/fine5/`, `../s12_flow_cases/coarse/`: flow metrics and mesh info; `../s12_flow_cases/medium_c1map/`: the one-cycle medium solutions used for the mapped start.
* `fine_attempt.json`: the abandoned 3.1 um fine mesh from step 1C.

## Extra seeds: does O3b_02's margin narrow with mesh? (18 December 2026)

Run A had 5 seeds on coarse and fine5, too few to tell whether O3b_02's narrowing margin was real. This run added seeds 6 to 15 on fine5 and 6 to 10 on coarse for bare, R2 and O3b_02, so every design has 10 seeds on coarse, 10 on medium (step 1A and Run B) and 15 on fine5. Same platelet model and settings as Run A (fixed model, parcel weight 8, 1.8 s).

* Flow: Run A's flow fields had not been kept, so each worker regenerated its design's coarse and fine5 cases with Run A's exact pipeline (`tools/seeds_jobs.py`, which reuses `tools/s12_jobs_lib.py gci_queue`). The regenerated flow metrics are identical to Run A's in every digit (`s12_flow_cases/`; only the solver times differ). The cases are kept, compressed, in the Blob volume `dentiflow-flows-1218` (one folder per design: `coarse-pulsatile.tgz`, `medium-pulsatile-c1map.tgz`, `fine5-pulsatile.tgz`, 8.6 to 9.4 GB per design; extract from `cfd/` so they land in `runs/`; the fine5 and coarse cases include the platelet flow-field cache, so seeds can start without `seeds.py --prepare`).
* Hardware and time: one dedicated 32-vCPU, 64 GiB Blob computer per design (`tools/seeds_worker.sh`). Medium cycle 1 on 18 MPI ranks 50 to 60 min, fine5 cycle 2 on 28 ranks 125 to 171 min, flow-field cache 20 to 25 min, then 15 seeds at once with 2 k-d tree threads each (30 of 32 vCPUs): 107 to 167 min per seed. 5 h 52 min to 6 h 12 min per worker, about $58 in total (computers only).
* Analysis: `python3 tools/seed_ratio_ci.py` writes `seed_ratio_ci.csv`. The ratio is mean(design) / mean(bare) on the same mesh; its 95% CI comes from the delta method on the log ratio with Welch degrees of freedom and agrees with a percentile bootstrap. `python3 tools/gci.py` rebuilds `gci.csv` and `design_vs_bare.csv` with all seeds.

| Design | Mesh | Seeds (design / bare) | Platelets vs bare | 95% CI | Welch p |
|---|---|---|---|---|---|
| R2 | coarse | 10 / 10 | -18.0% | -20.7 to -15.2% | 5e-9 |
| R2 | medium | 10 / 10 | -21.8% | -23.6 to -20.0% | 3e-13 |
| R2 | fine5 | 15 / 15 | -17.4% | -19.8 to -14.8% | 2e-13 |
| O3b_02 | coarse | 10 / 10 | -17.7% | -19.6 to -15.7% | 3e-12 |
| O3b_02 | medium | 10 / 10 | -16.3% | -18.4 to -14.1% | 2e-11 |
| O3b_02 | fine5 | 15 / 15 | -12.2% | -14.6 to -9.8% | 2e-10 |

* O3b_02's narrowing is real. Its ratio rises by 6.6% from coarse to fine5 (95% CI +2.9 to +10.4%, p = 0.0007), and the weighted slope of log ratio against stent cell size is clearly nonzero (p = 0.0004). Its advantage over bare shrinks from about 18% to 12% as the mesh is refined and has not levelled off. A straight-line extrapolation to zero cell size gives about -7%; with three grids that number is only a rough guide.
* R2 shows no trend: -18.0, -21.8 and -17.4% (fine5 minus coarse +0.8%, 95% CI -3.5 to +5.2%, p = 0.73). Its 17 to 22% advantage holds on every mesh.
* On coarse the two designs are tied (O3b_02 +0.4% vs R2, p = 0.83); on medium and fine5 O3b_02 has 7.0% and 6.2% more platelets than R2 (p = 2e-5 and 4e-4).
* Both designs still have significantly fewer platelets than bare on every mesh (p below 1e-9).
* The formal GCI of the O3b_02 ratio (`gci.csv`) gives apparent order 1.9, GCI on fine5 7.4% and an extrapolated ratio of 0.93 (-7%), matching the slope fit. `gci.py` still flags it noise-limited because the coarse-to-medium step (1.4 points) is within twice the seed noise; the fine5-versus-coarse test above does not depend on that step. For R2 the ratio converges oscillatorily and its GCI (50%) is a loose bound.
* `tools/gci.py` now takes `--o3b-medium round3|runb`. The default (`round3`, the round 3 optimizer solve) reproduces Run A. Run B's re-solve of the same medium case gives a slow-flow area 0.7% lower (2.569 against 2.588 mm²), and with it O3b_02's slow-flow apparent order drops from 1.1 to 0.15 and its GCI becomes meaningless (165%). O3b_02's slow-flow GCI is therefore not robust; its slow-flow advantage over bare (-21.8, -23.1, -20.7% on the three meshes) is steady, but the formal uncertainty cannot confirm it.

The Run A tables above use 5 seeds on coarse and fine5; the table in this section supersedes their platelet rows.

## Step 1C: coarse vs medium (14-15 December 2026)


| Quantity | bare: coarse to medium | R2: coarse to medium | R2 vs bare, coarse | R2 vs bare, medium |
|---|---|---|---|---|
| Wall TAWSS (time-averaged wall shear stress) | 0.600 to 0.638 Pa (+6.3%) | 0.634 to 0.668 Pa (+5.4%) | +5.6% | +4.7% |
| Slow-flow area, wall + strut | 3.40 to 3.37 mm2 (-1.1%) | 2.83 to 2.78 mm2 (-1.9%) | -16.8% | -17.5% |
| Wall area below 0.4 Pa | 23.6 to 23.0% (-2.3%) | 19.9 to 19.1% (-4.2%) | -15.3% | -17.0% |
| Adhered platelets (3 coarse, 10 medium seeds) | 18,904 ± 180 to 15,755 ± 409 (-16.7%) | 15,371 ± 995 to 12,318 ± 275 (-19.9%) | -18.7% (p = 0.02) | -21.8% (p < 0.001) |

Cells: bare 349,000 coarse, 635,000 medium; R2 330,000 and 599,000.

* Flow quantities change by 1 to 6% between the two meshes; adhered platelets fall by 17 to 20%, so platelet counts are not mesh-converged in absolute terms.
* The R2 vs bare difference barely moves with the mesh: -18.7% coarse, -21.8% medium for platelets; -16.8% and -17.5% for slow-flow area.
* Two grids cannot give a formal discretization uncertainty. As a rough guide: the mesh change in absolute platelet counts (17 to 20%) is as large as the bare-R2 gap, so absolute counts should not be quoted as converged; the relative R2-vs-bare difference shifts by about 3 percentage points between meshes, far less than the 22% gap.

## Reference

Celik IB, Ghia U, Roache PJ, Freitas CJ, Coleman H, Raad PE. Procedure for estimation and reporting of uncertainty due to discretization in CFD applications. J Fluids Eng 2008;130(7):078001. https://asmedigitalcollection.asme.org/fluidsengineering/article/130/7/078001/444689/Procedure-for-Estimation-and-Reporting-of (read 14 December 2026).
