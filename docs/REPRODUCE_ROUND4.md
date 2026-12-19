# Reproducing round 4 (thin struts, variable width)

Everything needed to repeat the round 4 runs of 18 December 2026 (results and discussion in `cfd/opt/results/round4/README.md`). All commands run from `cfd/` unless noted. Branch `blob/new-designs-2026-12-18`.

## Code versions

* Geometry and crown-model code for the first screen (old crown-tip constraint): commit `44d2063`.
* Crown-tip constraint fix (`APEX_SNAP_UM` = 1 µm): commit `6176e17`; outline rebuilt as a valid polygon after the snap: commit `f249040`. The second screen ran at `6176e17` (13 of 26 shapes) and the six variable-width shapes it could not mesh were rerun at `8e7c3a4`.
* Flow and platelet runs: commit `378d5c7` (the same code as `8e7c3a4` plus results).
* Each worker's commit, `pip freeze`, CalculiX version, Docker image digest and `uname` are in `cfd/opt/results/round4/logs/<worker>/versions.txt` and `pip_freeze.txt`.

Software on the workers (from those files): Ubuntu 24.04 VM, Linux 6.8.0-147, Python 3.12, CalculiX 2.21 (`calculix-ccx` from apt), OpenFOAM v2406 in Docker (`opencfd/openfoam-default:2406`, image sha256:dd5aa206...), manifold3d 3.5.5 (pinned below 4), numpy 2.6.0rc1, scipy 1.18.1, shapely 2.2.0, trimesh 5.2.5, gmsh 5.0.0, scikit-image 0.26.0, pyvista 0.49.3, vtk 9.7.2. numpy and gmsh are not pinned in `requirements.txt`; install the listed versions to match exactly.

## Machines

Blob cloud computers, Linux VM, 32 vCPUs dedicated (cpusReserved = cpusLimit = 32), 64 GiB memory, 32 or 64 GB disk, internet "any". Setup: `cfd/tools/cloud_setup.sh blob/new-designs-2026-12-18` (apt packages, Docker image, venv from `cfd/requirements.txt` plus gmsh), then `pip install scikit-image`. `cfd/tools/round4_worker.sh` does the setup, registers the round 4 shapes in `config/experiment.json`, runs one job list through `tools/worker_queue.py` and pushes results after each job.

```bash
curl -fsSL https://raw.githubusercontent.com/adityatummala5/sanhita-s-science-fair-project/blob/new-designs-2026-12-18/cfd/tools/round4_worker.sh -o /tmp/r4w.sh
bash /tmp/r4w.sh r4-screen2-1 screen-1-4          # strength screen, worker 1 of 4 (also 2-4, 3-4, 4-4)
bash /tmp/r4w.sh r4-screen2-rerun missing         # screen jobs with no result file yet
bash /tmp/r4w.sh r4-full-R4_TVW120_90 full R4_TVW120_90 10   # flow + 10 platelet seeds
```

## Geometry definitions

`cfd/opt/make_round4.py` writes `cfd/opt/round4_candidates.json`; each entry's `entry.params` goes to `FairingParams` (flow) and `crown_fea.profile_fn`/`footprint` (strength):

| Name | style | radius_um (shoulder) | width_um (crown) | width_arm_um (mid-arm) | thickness_um |
|---|---|---|---|---|---|
| R4_VW{104,108,112,116,120}_90 | round | 45 | 104 to 120 | 90 | 100 |
| R4_VW120_80 | round | 45 | 120 | 80 | 100 |
| R4_TVW{110,115,120,125,130}_90 | round | 38 | 110 to 130 | 90 | 85 |
| R4_TW{116,118,122,126,128} | round | 30 | 116 to 128 | uniform | 80 |
| R4_T70W{126,130,134} | round | 25 | 126 to 134 | uniform | 70 |
| R4_T90W{108,112} | round | 40 | 108, 112 | uniform | 90 |
| R4_DVW{118,122}_90 | round | 50 | 118, 122 | 90 | 100 |

Profile: thickness at distance d (µm) inside the strut edge is t − r + sqrt(r² − (r − min(d, r))²) for shoulder radius r and thickness t; the abluminal face sits 10 µm inside the artery wall (R = 1.60 mm), so the strut protrudes t − 10 µm.

Variable width: crown width inside u < 0.08 and u > 0.92, linear to the mid-arm width at u = 0.5, where u is the fractional position apex to apex across a ring.

* Flow geometry: u = (x − 1.3249 − k·1.2530)/1.1108, x in mm along the stent axis, k the ring index (apex positions measured on the unrolled luminal footprint of `cad/original/stent fr.stl`: centreline apexes at x = 1.1827, 1.3249, 2.4357, 2.5779, 3.6888 and 3.8317 mm). Points outside a ring (connectors) take the crown width. The footprint is the level set {signed distance to the CAD footprint ≤ (w(x) − 100)/2 µm}, sampled on a 2 µm grid and contoured with `skimage.measure.find_contours`, then simplified at 0.2 µm.
* Crown model: u = (x + RHO)/(DX + 2·RHO) with RHO = 0.075 mm and DX = 1.12 mm, footprint {distance to crown path ≤ w(x)/2} on a 1 µm grid.

Check: `python3 run.py --geometry-only --only R4_TVW120_90` writes `geometry_out/R4_TVW120_90.stl` and `.json`; the json for each run is copied to `results/3_lad_waveform/round4_flow_cases/medium/<design>/geometry.json` (metal change against bare rebuilt the same way: TVW120_90 −14.2%, TW118 −7.8%, T70W126 −12.0%, DVW118_90 −4.5%).

## Strength screen

Per shape, two jobs, each on 2 CalculiX threads, 16 jobs at once on a 32-vCPU worker:

```bash
DENTIFLOW_APEX_SNAP_UM=1.0 timeout 9000 ../.venv/bin/python opt/round4_screen.py strength R4_TVW120_90 --threads 2
DENTIFLOW_APEX_SNAP_UM=1.0 timeout 9000 ../.venv/bin/python opt/round4_screen.py crimp R4_TVW120_90 --threads 2
```

`round4_screen.py strength` runs `strength/crown_fea.py --h 0.015 --nz 3` (standard crown test: crimp 3.2 to 2.0 mm, expand to 3.5 mm, release, crush to 12% read at 10%; CCX_TIMEOUT_S 5400). `crimp` runs `strength/crimp_expand.py` (h 0.015, nz 3; crimp to 1.1 mm, expand to 3.4 mm, release; CCX_TIMEOUT_S 7200). Results go to `opt/results/round4/strength/<name>.json` and `crimp/<name>.json`. Material L605 (E 243 GPa, ν 0.30, yield 552 MPa, linear hardening to 1,544 MPa true stress at 0.33 plastic strain). Each job takes 15 to 36 minutes. The first screen with the old constraint (`DENTIFLOW_APEX_SNAP_UM=0.01` reproduces it, at commit `44d2063`) is in `opt/results/round4/screen_apexsnap_0.01um/`.

## Flow

```bash
timeout 28800 ../.venv/bin/python run.py --preset medium --mode pulsatile --only R4_TVW120_90 --np 16 --cycles 2 --snapshots 20 --keep-snapshots --skip-existing --resume
```

OpenFOAM v2406 pimpleFoam on 16 MPI ranks. Medium preset: 60 µm background cells, refinement level 1 at the wall (30 µm) and 3 at the stent (7.5 µm), 0.58 to 0.60 million cells (`mesh.json`). Domain: 120 degree, two-ring sector (x 1.253 to 3.760 mm), symmetry sides, rigid tube radius 1.59 mm, 1 mm inlet and 6 mm outlet length. Carreau blood (mu0 0.056 Pa·s, mu_inf 0.00345 Pa·s, lambda 3.313 s, n 0.3568, 1,060 kg/m³). Inlet: parabolic, LAD waveform `config/waveform_LAD_Chiastra2013_caseA.csv` scaled to mean 42.2 and peak 79.1 mL/min, period 0.9 s, 2 cycles, max Courant 1.0, 20 snapshots per cycle written and kept; metrics from the last cycle. Solver: PIMPLE, 1 outer and 2 pressure correctors, GAMG for p (1e-7, relTol 0.01), smoothSolver for U (1e-8, relTol 0.1). Solve time 47 to 69 minutes per design. Slow-flow area = stented-wall area below 0.4 Pa time-averaged shear plus strut area below 0.4 Pa (`tools/round4_summary.py`).

## Platelets

```bash
PYTHONUNBUFFERED=1 timeout 7200 ../.venv/bin/python seeds.py --design R4_TVW120_90 --prepare 8
PYTHONUNBUFFERED=1 OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 NUMBA_NUM_THREADS=3 timeout 21600 ../.venv/bin/python seeds.py --design R4_TVW120_90 --seeds 1 --jobs 1 --weight 8 --no-media --out-root results/3_lad_waveform/fixed_model_medium --threads 3
```

The second command once per seed 1 to 10, all 10 at once (30 of 32 vCPUs, 3 k-d tree threads each). `--prepare 8` builds the cached flow field from the kept snapshots with 8 processes. Platelet model `pipeline/platelets.py` with its defaults: 250,000 platelets per µL, Sorensen 1999 kinetics (k_rs 3.7e-5 m/s, k_as and k_aa 4.6e-5 m/s, 3 µm reaction layer, p_inf 7e10 per m²), shear-enhanced diffusion (Zydney and Colton 1988, hematocrit 0.40), activation within 10 µm of a deposit, edge surface distance, reflecting walls, no Ito drift, non-adhesive artery wall, 2 cycles (1.8 s), dt 1e-4 s, parcel weight 8 platelets. Seed n uses random seed n. Each seed took 76 to 84 minutes. Output: `results/3_lad_waveform/fixed_model_medium/<design>/seed<n>/summary.json`.

The comparison designs bare, R2_big_round and O3b_02 use the same settings and mesh preset, 10 seeds each (bare and R2 from step 1A; O3b_02 seeds 1 to 5 from round 3 and 6 to 10 from Run B), and their flow metrics come from `results/3_lad_waveform/s12_flow_cases/medium/`.

## Summary

```bash
python3 tools/round4_summary.py
```

Writes `opt/results/round4/summary_strength.csv`, `summary_platelets.csv` (mean, SD, percentage change with Fieller 95% CI, Welch p against bare, R2 and O3b_02) and `summary_flow.csv`. Exposed strut area per design (used to pick finalists) was computed from `geometry_out/<design>.stl` as the area of strut faces inside r < 1.59 mm, excluding the sector's cut faces.

## Confirmation runs (18 December, evening)

Code at commit `3fbb2d5` (Run A's branch `blob/gci-5um-2026-12-16` merged for the fine5 preset, `config/c1map.json` and `tools/map_to_fine.py`). Six 32-vCPU workers except the ring worker (16 vCPUs, 32 GiB):

```bash
bash /tmp/r4w.sh r4c-coarse-tvw mesh-coarse R4_TVW120_90 15 + tolerance   # coarse mesh + tolerance + fatigue
bash /tmp/r4w.sh r4c-fine-tvw mesh-fine R4_TVW120_90 15
bash /tmp/r4w.sh r4c-coarse-dvw mesh-coarse R4_DVW118_90 15
bash /tmp/r4w.sh r4c-fine-dvw mesh-fine R4_DVW118_90 15
bash /tmp/r4w.sh r4c-ring ring
```

`python3 tools/round4_jobs.py <set> ...` prints each job list; the commands it holds are:

* Coarse: `run.py --preset coarse --mode pulsatile --only D --np 16 --cycles 2 --snapshots 20 --keep-snapshots --skip-existing --resume`, then `seeds.py --design D --prepare 8 --case runs/coarse-pulsatile/D`, then seeds 1 to 15, each `seeds.py --design D --seeds K --jobs 1 --weight 8 --no-media --out-root results/3_lad_waveform/mesh_convergence/platelets/coarse --case runs/coarse-pulsatile/D --threads 2` with OMP/OpenBLAS/MKL/Numba threads set to 2.
* Fine5: `run.py --preset fine5 ... --np 10 --mesh-only` beside `run.py --config config/c1map.json --preset medium --mode pulsatile --only D --np 20 --cycles 1 --snapshots 2`; copy the medium polyMesh, boundaryData, system and the t = 0.9 U and p to a source case and `tools/map_to_fine.py --fine runs/fine5-pulsatile/D --src SRC --src-time 0.9 --np 28`; `run.py --preset fine5 --mode pulsatile --only D --np 28 --cycles 2 --snapshots 20 --keep-snapshots --skip-existing --resume` (solves cycle 2 only); `seeds.py --prepare 20`; 15 seeds as for coarse into `.../platelets/fine5`. Fine5 meshes: about 1.5 million cells (`results/3_lad_waveform/round4_flow_cases/fine5/D/mesh.json`). Fine5 seeds took 140 minutes each, coarse 111 to 115.
* Whole ring: `DENTIFLOW_APEX_SNAP_UM=1.0 CCX_TIMEOUT_S=36000 strength/ring_fea.py --design D --h 0.04 --nz 2 --threads 4 --out /workspace/ring_runs` for bare, R2_big_round, O3b_02 and R4_TVW120_90 (4.5 to 4.9 hours each). Results: `results/4_structural/ring_round4/D_h0.04_nz2/ring/ring.json`.
* Fatigue: `DENTIFLOW_APEX_SNAP_UM=1.0 CCX_TIMEOUT_S=14400 strength/fatigue.py --design D --mode vessel --threads 2 --out /workspace/fat_runs` for the same four designs (defaults: 80/160 mmHg, compliance 6% per 100 mmHg, vessel 3.0 mm, 3 cycles, fatigue limit 207 MPa). Results: `results/4_structural/fatigue_round4/D_h0.015_nz3/vessel/fatigue.json` (the per-node `nodes.npz` files were not kept).
* Tolerance: the `R4t_*` entries in `opt/round4_candidates.json` (written by `opt/make_round4.py`), each through `opt/round4_screen.py strength` and `crimp` as in the screen.

Summaries: `python3 tools/round4_mesh_summary.py` (mesh check), `python3 tools/round4_summary.py` (strength, medium platelets, flow).
