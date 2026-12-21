# Reproducing the DentiFlow results

This page lists, for every reported result, what was run, with which settings, on what, and where the numbers land. It was compiled on 18 December 2026 from the code, configs, result files and queue logs on `main`. Where the repository does not record something, the entry says "not recorded".

Conventions:

* Paths in prose and tables are relative to the repository root. Commands run from `cfd/` unless noted.
* "W" is the parcel weight (platelets per simulated parcel). "Seed" is the platelet model's random seed; the flow solution is the same for every seed of a case.
* Runtimes are wall-clock minutes from `runtime_min` in each `summary.json` / `metrics.json`, from the queue logs in `cfd/results/3_lad_waveform/s12_flow_cases/queue_logs/` and `cfd/opt/results/round3/logs/`, or from the results README named in the row.
* Most raw outputs (OpenFOAM fields under `cfd/runs/`, `frames.npz`, GIFs, CalculiX output) are not in git. Rerunning a step regenerates them.

## Setup

The input geometry is `cad/original/stent fr.stl` (3.2 mm, about 20.1 mm long, 16 rings, 100 x 100 µm struts). Every design is rebuilt from it and from its entry in `cfd/config/experiment.json`; the cleaned sector STLs go to `cfd/geometry_out/` (only the `.json` descriptions are committed). `student_sector` also needs `cad/denticle_sector/stent_denticle_CFD_sector.zip`.

### Software

| Item | Version used | Notes |
|---|---|---|
| OpenFOAM | v2406, Docker image `opencfd/openfoam-default:2406` (digest `sha256:dd5aa20630a55722663bf83ba0cb74870cba130081303e32e3865007fa2aa35a` on 18 Dec 2026) | `run.py` pulls it on first use. Never use Ubuntu's apt OpenFOAM v1912: its function objects crash, so no wall shear stress. A native openfoam.com v2206+ also works (`--backend native`, `FOAM_BASHRC`). |
| CalculiX | ccx 2.21 (Ubuntu package `calculix-ccx` 2.21-1) | must be on `PATH` as `ccx` |
| gmsh | 4.15 for the 4 December crown strength runs (`cfd/results/4_structural/strength/README.md`); 5.0.0 on the 18 December workers (`cfd/requirements-lock.txt`) | installed with pip |
| Python | 3.12.3 on Ubuntu 24.04.5 (18 December workers); `cfd/README.md` asks for 3.10+ | |
| Python packages | exact versions in `cfd/requirements-lock.txt` (pyvista 0.49.3, vtk 9.7.2, manifold3d 3.5.5, trimesh 5.2.5, numpy 2.6.0rc1, scipy 1.18.1) | `cfd/requirements.txt` pins manifold3d below 4 since 14 December (4.0 changes strut surfaces slightly and broke the fillet code). Runs before 18 December used whatever `requirements.txt` resolved to on their date. |
| Optimizer packages | torch, botorch, gpytorch, pandas (imported by `cfd/opt/propose.py`) | not in either requirements file; versions not recorded |
| Deck packages | python-pptx, openpyxl, lxml, pandas, numpy, matplotlib, pillow, trimesh, manifold3d, shapely, gmsh (`deck/README.md`) | versions not recorded |

The fixed-model caveat in `cfd/results/3_lad_waveform/fixed_model_medium/README.md` matters for exact reproduction: VTK 9.7 (pyvista 0.49) no longer splits polyhedral cells, so the platelet model interpolates from mesh points only, while older environments may have added cell-centre points.

### Local machine with Docker

```bash
# from the repo root
python3 -m venv .venv && . .venv/bin/activate
pip install -r cfd/requirements-lock.txt     # or cfd/requirements.txt plus gmsh
docker pull opencfd/openfoam-default@sha256:dd5aa20630a55722663bf83ba0cb74870cba130081303e32e3865007fa2aa35a
docker tag  opencfd/openfoam-default@sha256:dd5aa20630a55722663bf83ba0cb74870cba130081303e32e3865007fa2aa35a opencfd/openfoam-default:2406
# Ubuntu: sudo apt-get install python3-venv libgl1 libxrender1 xvfb calculix-ccx libglu1-mesa libxcursor1 libxinerama1 libxft2

cd cfd
python3 run.py --list                       # designs in config/experiment.json
python3 run.py --geometry-only              # rebuild every design's sector STL into geometry_out/
python3 run.py --mode steady --preset coarse --only validation_poiseuille   # solver check
```

`DENTIFLOW_IMAGE` overrides the image name if you prefer to reference the digest directly. The solver check (empty tube, Newtonian blood) gave wall shear 0.760 Pa against 0.780 Pa exact (-2.5%) and pressure drop 9.13 against 9.32 Pa (-2.0%), 362,222 cells, 4.0 min (`runtime_min`), run on 7 November with the steady screen. The code writes it to `cfd/results/3_lad_waveform/coarse-steady_lad/`; the committed copy is in `cfd/results/1_denticles_generic_waveform/coarse-steady/metrics.csv`.

Designs that exist only in the optimizer candidate files (`O1_*`, `O2_*`, `O3_*`, `O3b_*` other than `O3b_02`, `O3t_*`) are appended to `config/experiment.json` when `opt/evaluate.py`, `strength/crimp_expand.py`, `strength/fatigue.py` or `strength/ring_fea.py` is imported (`opt/designs.py add_to_config`). `run.py --only O3b_01` and `strength/crown_fea.py --design O3b_01` fail until one of those has run once. `O1_17`, `O3b_02` and its Run B variants are in the config permanently.

### Blob cloud worker

```bash
bash cfd/tools/cloud_setup.sh main /workspace/dentiflow    # default branch in the script is blob/steps-1-2-2026-12-14
```

It installs `python3-venv libgl1 libxrender1 xvfb git calculix-ccx libglu1-mesa libxcursor1 libxinerama1 libxft2` and `docker.io`, clones the repo, pulls the OpenFOAM image, makes `/workspace/dentiflow/.venv` from `cfd/requirements.txt` plus gmsh (not the lock file), and prints `SETUP_OK <commit> nproc=<n>`. The queued job lists in `cfd/tools/` hard-code `/workspace/dentiflow/cfd` and `../.venv/bin/python`, so keep that layout. The worker scripts (`s12_worker.sh`, `gci_worker.sh`, `runb_worker.sh`, `opt/worker_round3.sh`, `opt/worker_closeout.sh`) also push results to GitHub branches; without push rights, run `tools/worker_queue.py` or `opt/run_jobs.py` directly as shown in each section.

Hardware: 8-vCPU, 16 GB Blob VMs (about $0.81/h) early on (the 2 to 6 December runs, including optimizer round 1 and the crimp test); dedicated 32-vCPU, 64 GiB VMs (about $3.02 to $3.15/h) from steps 1 and 2 on. 32 vCPU is 16 physical cores: 32 single-thread platelet seeds on one worker ran about 2.5 times slower than one alone. `docs/PROJECT_CONTEXT.md` recommends a 7-day idle lifetime and saving results as each job ends.

### Settings shared by every flow run

| Setting | Value (source) |
|---|---|
| Domain | 120° two-ring sector, x = 1.253 to 3.760 mm, theta -20 to 100°; rigid tube R = 1.59 mm; 1 mm upstream, 6 mm downstream; struts 10 µm into the wall, 90 µm protrusion (`config/experiment.json`) |
| Mesh presets (`pipeline/case.py`) | coarse: background 80 µm, wall 40 µm, stent 10 µm; medium: 60 / 30 / 7.5 µm; fine5: 40 / 20 / 5.0 µm; fine: 50 / 12.5 / 3.1 µm. snappyHexMesh, no layers, distance refinement around the struts (0.015 / 0.05 / 0.12 mm), maxNonOrtho 65 |
| Cell counts (bare) | coarse 349,057; medium about 635,000; fine5 1,567,170; fine 4,361,171 (never finished) |
| Boundary conditions | inlet `timeVaryingMappedFixedValue` parabolic profile u = 2 U_mean(t)(1 - r²/R²); outlet p = 0, U `inletOutlet`; walls and struts no-slip; sector sides symmetry (`cyclicAMI` only in `config/helix_sweep.json`) |
| Blood | 1060 kg/m³, laminar, Bird-Carreau mu0 0.056 Pa s, mu_inf 0.00345 Pa s, lambda 3.313 s, n 0.3568 (Cho and Kensey 1991). Newtonian variants: 3.45 mPa s (`*_newt`), 3.5 mPa s (`bare_newtonian`, `case.py` default) |
| Inflow | Case A: mean 42.2, peak 79.1 mL/min, period 0.9 s. LAD waveform `config/waveform_LAD_Chiastra2013_caseA.csv` (Chiastra et al. 2013, Fig. 3 inset, rescaled from Case B) from 2 December; generic shape `config/waveform_LAD_approx.csv` before. Steady runs use the mean flow only, so they do not depend on the waveform. |
| Pulsatile solver | pimpleFoam, backward in time, linearUpwind for U, GAMG for p (tol 1e-7, relTol 0.01), smoothSolver for U (1e-8, 0.1), 1 outer / 2 pressure / 1 non-orthogonal corrector, adaptive dt at maxCo 1.0 (start 1e-5 s, max 0.009 s), 2 cycles, `fieldAverage` over the last cycle. Flow cases used for platelets (`compare_platelets.py` and the queued two-cycle jobs) write 20 snapshots per cycle with `--keep-snapshots`. |
| Steady solver | simpleFoam, 1,500 iterations, residual control p 1e-5 / U 1e-6, relaxation p 0.3 / U 0.7 |
| Metrics (`pipeline/post.py`) | TAWSS, area below 0.4 Pa, OSI, RRT, recirculation volume, pressure drop on the stented wall, 1 mm wake and strut surface; slow-flow area = low-shear area on exposed wall plus strut surface |

### Platelet model (`pipeline/platelets.py`, `PlateletParams`)

| Parameter | Value |
|---|---|
| Concentration, diameter | 250,000 /µL, 3 µm |
| Diffusivity | D_B 1.58e-13 m²/s plus 0.15 a² Hct (1 - Hct)^0.8 x shear rate, a = 4.2 µm, Hct 0.40 |
| Adhesion | k_rs 3.7e-5 m/s (3.7e-6 before 14 December, commit d92d6da), k_as 4.6e-5 m/s, k_aa 4.6e-5 m/s, reaction layer 3 µm, P = 1 - exp(-k dt / delta) |
| Activation | free platelet within 10 µm (`activation_radius_um`) of a deposit becomes activated |
| Surfaces | struts reactive, artery wall inert (`artery_wall_reactive=False`); p_inf 7e10 /m²; strut surface sampled every 2.5 µm |
| Seeding, tracking | seed annulus r >= 1.40 mm, 0.5 mm upstream; tracked to 1.5 mm downstream; flow from inverse-distance interpolation of the 8 nearest mesh points |
| Time | dt 1e-4 s, n_cycles 2 (1.8 s) |
| Parcel weight | before 15 December: from `target_parcels` 150,000, about 32.6 on the stent cases; from step 1A on: fixed W = 8 (`--weight 8`) |
| Strut distance | from 7 December: `surface_distance="edge"`, `wall_mode="reflect"`; before: `plane` and `stay` |
| Drift term | `ito_drift=False` except sensitivity variant (e) |

Every platelet `summary.json` records its full parameter set, flow case path and runtime. Runs made before the field existed have no `wall_mode` / `surface_distance` key, which means the old `plane` / `stay` model.

To reproduce a superseded number with the current code, override the old values: `seeds.py ... --param k_rs_m_s=3.7e-6 --param surface_distance=plane --param wall_mode=stay` and no `--weight`. `compare_platelets.py` has no override option and always uses the current defaults. Bit-for-bit agreement also needs the VTK of the time (see the caveat above), which was not recorded.

Rerunning into a committed results folder does nothing: `compare_platelets.py` skips any design whose `summary.json` already exists in its output folder, and `seeds.py` skips existing `seed<N>/summary.json`. Move the committed folder aside first.

## Round 1 denticles and height-matched controls

Purpose: test whether denticles on the strut beat the bare stent, and separate denticle shape from added strut height.

| Item | Value |
|---|---|
| Dates | steady screen 7 Nov 2026; pulsatile platelet comparison 10 Nov 2026 |
| Designs | `bare`, `student_sector`, `D1_baseline` to `D8_reversed` (100 x 70 x 43 µm, 85 µm spacing, 3 riblets by default), height-matched controls `bare_thick124` (+24.3 µm) and `bare_thick143` (+42.7 µm); `bare_newtonian` in the pulsatile set |
| Mesh | coarse, 338,000 to 402,000 cells |
| Flow | steady mean flow (screen); pulsatile generic waveform `waveform_LAD_approx.csv`, 2 cycles (platelets) |
| Platelets | old model: k_rs 3.7e-6, plane / stay, W 32.5 to 32.6, seed 1 only, 1.8 s |
| Software | `run.py` default image (v2406); Python packages not recorded |
| Hardware | steady screen: 4-core cloud machine (`cfd/README.md`); pulsatile: 3 cores for CFD, 1 core per platelet run (`platelet_comparison/README.md`); machine otherwise not recorded |
| Runtime | steady 5.3 to 8.1 min per design; pulsatile CFD 58 to 118 min per design; platelets 40 to 90 min per design |
| Cost | not recorded |

The current config points at the LAD waveform. For the pulsatile runs set `inlet.waveform_csv` in `config/experiment.json` to `config/waveform_LAD_approx.csv` and change it back afterwards; there is no command-line switch.

```bash
python3 run.py --mode steady --preset coarse \
  --only bare,student_sector,D1_baseline,D2_tall,D3_short,D4_dense,D5_sparse,D6_smooth,D7_flow_aligned,D8_reversed
python3 compare_platelets.py --designs bare,bare_thick124,bare_thick143,student_sector,D3_short,D4_dense --stage cfd --np 3
python3 compare_platelets.py --designs bare,bare_thick124,bare_thick143,student_sector,D3_short,D4_dense --stage platelets --wait
python3 compare_platelets.py --stage summary
xvfb-run -a python3 render_designs.py       # design sheets
```

Outputs: steady metrics are written to `cfd/results/3_lad_waveform/coarse-steady_lad/` (the committed copy is `cfd/results/1_denticles_generic_waveform/coarse-steady/`); pulsatile flow tables to `cfd/results/3_lad_waveform/coarse-pulsatile_lad/` (committed: `1_denticles_generic_waveform/coarse-pulsatile/`); platelets and the summary tables (`comparison.csv`, `pairwise_textured_vs_control.csv`) to `cfd/results/1_denticles_generic_waveform/platelet_comparison/`, built by `compare_platelets.py --stage summary`. Design sheets: `cfd/results/1_denticles_generic_waveform/denticle_designs/`. `deck/build_deck.py` quotes this folder as a source on one slide; no figure script reads it.

The helix-angle swirl screen in `cfd/results/1_denticles_generic_waveform/helix_swirl_screen/` is diagnostic only: it ran on Ubuntu's OpenFOAM v1912 with `swirl_screen_v1912.py`, without function objects. Its README gives the proper rerun, `python3 run.py --config config/helix_sweep.json --mode steady --preset coarse`.

## Faired struts and the coarse vs medium mesh check

Purpose: reshape the strut cross-section instead of adding texture, and check that the coarse mesh is not driving the result.

| Item | Value |
|---|---|
| Dates | coarse F1 / F2 29 Nov 2026; medium check and H1 after that (dates not recorded beyond the README order) |
| Designs | `F1_rounded` (25 µm round), `F2_faired` (40 µm taper to 7 µm), `H1_hybrid` (25 µm round + 30 µm fillet), against `bare` |
| Mesh | coarse (bare 349k cells) and medium (bare 635k, F1 614k, F2 594k, H1 696k) |
| Flow | generic waveform, 2 cycles; steady check at mean flow |
| Platelets | old model, k_rs 3.7e-6, W 32.6 to 32.7, seed 1 |
| Hardware | 3 to 4 cores per design (`platelet_comparison_medium/README.md`); machine not recorded |
| Runtime | coarse CFD 51 to 53 min (F1, F2); medium CFD 53 to 330 min; medium steady 15 to 16 min; platelets 39 to 53 min per design |
| Cost | not recorded |

Use the generic waveform as in the previous section.

```bash
python3 compare_platelets.py --designs F1_rounded,F2_faired --stage cfd --np 3
python3 compare_platelets.py --designs F1_rounded,F2_faired --stage platelets
python3 run.py --mode steady --preset coarse --only bare,F1_rounded
python3 run.py --mode steady --preset medium --only bare,F1_rounded
python3 compare_platelets.py --preset medium --designs bare,F1_rounded,F2_faired,H1_hybrid --stage cfd --np 4
python3 compare_platelets.py --preset medium --designs bare,F1_rounded,F2_faired,H1_hybrid --stage platelets --wait
python3 compare_platelets.py --preset medium --designs bare,F1_rounded,F2_faired,H1_hybrid --stage summary
```

Outputs: coarse faired results join `cfd/results/1_denticles_generic_waveform/platelet_comparison/`. `compare_platelets.py --preset medium` now writes to `cfd/results/3_lad_waveform/platelet_comparison_medium_lad/`, which holds the LAD runs of the next section, so point it elsewhere by moving that folder aside; the committed generic-waveform copy is `cfd/results/2_mesh_check_generic_waveform/platelet_comparison_medium/` (with `mesh_comparison.csv` from the summary stage), and its flow tables are in `2_mesh_check_generic_waveform/medium-pulsatile/` and `medium-steady/`. No deck figure script reads these; `build_deck.py` cites the coarse README for the mesh-check slide.

## LAD waveform medium runs and 5-seed runs (superseded platelet numbers)

Purpose: repeat the medium comparison with the digitised LAD waveform, then measure seed-to-seed spread. Flow numbers still stand; platelet numbers came from the old model (tracking error and k_rs 10 times too low) and are superseded by step 1A.

| Item | Value |
|---|---|
| Dates | 2 Dec 2026 (bare, F1, F2, H1), 3 Dec (seeds 2 to 5; R2, H2, T2) |
| Designs | bare, F1, F2, H1, then `R2_big_round` (45 µm round), `H2_round_bigfillet` (45 µm round + 50 µm fillet), `T2_long_taper` (60 µm taper) |
| Mesh, flow | medium (557k to 701k cells), LAD Case A, 2 cycles |
| Platelets | old model, k_rs 3.7e-6, W 32.5 to 32.7, seeds 1 to 5 |
| Hardware | one 8-core cloud machine per design, OpenFOAM v2406 in Docker; seeds 2 to 5 with `--jobs 4` on the same machine |
| Runtime | flow 65 to 168 min; seed 1 28 to 80 min; seeds 2 to 5 39 to 80 min each on one core. 5-seed runs: about 1.5 h on 4 computers. R2, H2, T2: 3.5 to 4 h on 3 computers |
| Cost | LAD medium runs, 4 designs: estimated $8 to $10, actual not recorded. 5-seed runs and R2/H2/T2: not recorded |

```bash
python3 compare_platelets.py --preset medium --designs bare --stage cfd --np 8      # one design per machine
python3 compare_platelets.py --preset medium --designs bare --stage platelets
python3 seeds.py --design bare --seeds 2,3,4,5 --jobs 4
python3 tools/seeds_summary.py          # bare, F1, F2, H1
python3 tools/new_designs_summary.py    # adds R2, H2, T2
```

Outputs: flow in `cfd/results/3_lad_waveform/medium-pulsatile_lad/` (`metrics.csv`; R2, H2, T2 in subfolders); seed 1 in `platelet_comparison_medium_lad/<design>/`; seeds 2 to 5 in `seeds_medium_lad/<design>/seed<N>/`. `tools/seeds_summary.py` writes `seeds_medium_lad/seeds_summary.csv` and `seeds_pairwise.csv`; `tools/new_designs_summary.py` writes `new_designs_medium_lad/summary.csv` and `pairwise.csv`. These are the tables the current deck is built from: `deck/build_deck.py` reads both summaries, the pairwise files, every seed `summary.json` and `platelet_comparison_medium_lad/`, and `deck/make_figures.py` reads `new_designs_medium_lad/summary.csv` and, per design, `platelet_comparison_medium_lad/<design>/surface_tawss_osi_rrt.csv`, `adhered_platelets.csv` and `frame_peak_flow.png`.

## Platelet model fixes

Purpose: find why T2 showed about 10 times the adhesion of every other design (7 December), and correct the resting adhesion constant (14 December).

T2 tracking fix (`cfd/results/3_lad_waveform/t2_tracking_check/`): the distance to the struts was the distance to the nearest face's plane, wrong past convex edges. Fixed with `surface_distance="edge"` (distance to the nearest surface sample past an edge, signed by the mean normal of the 8 nearest samples) and `wall_mode="reflect"` (mirror a step that ends inside a strut instead of undoing it). The checks used 0.45 s (`--cycles 0.5`), steady mean flow on the coarse mesh, seed 1, target parcels scaled so W = 32.7, and k_rs 3.7e-6 (the value in the code then). Each run took 7 to 11 min; hardware and cost not recorded.

```bash
python3 run.py --mode steady --preset coarse --only bare,R2_big_round,T2_long_taper
python3 tools/platelet_tracking_check.py --case runs/coarse-steady/T2_long_taper \
    --stl geometry_out/T2_long_taper.stl --wall-mode stay --surface-distance plane --out /tmp/t2_old
python3 tools/platelet_tracking_check.py --case runs/coarse-steady/T2_long_taper \
    --stl geometry_out/T2_long_taper.stl --wall-mode reflect --surface-distance edge --out /tmp/t2_fixed
# likewise stay/edge and reflect/plane for T2, and bare and R2_big_round
```

`platelet_tracking_check.py` has no k_rs option, so with the current default (3.7e-5) its counts differ from the committed JSON files; matching them needs `k_rs_m_s` set back to 3.7e-6 in `PlateletParams`. The JSON files in the folder are the printed summaries (no summary script).

k_rs fix: `PlateletParams.k_rs_m_s` changed from 3.7e-6 to 3.7e-5 m/s (Sorensen et al. 1999: 3.7e-3 cm/s; Sorensen 2002 dissertation p. 48), commit d92d6da on 14 December. It was found during the validation work. Every platelet number from step 1A on uses both fixes; sensitivity variant `krs_old` measures the effect of the old constant alone.

## Step 1A: fixed-model platelet rerun

Purpose: redo the design comparison with both fixes and a fixed parcel weight.

| Item | Value |
|---|---|
| Dates | 14 to 15 Dec 2026 |
| Designs | bare and R2 (10 seeds); F1, F2, H1, H2, T2, O1_17 (5 seeds); round 3 shapes O3_24, O3b_01 to O3b_04, O3b_06 (5 seeds, run in optimizer round 3); O3t_s38 (3 seeds, closeout); O3b_02 seeds 6 to 10 (Run B) |
| Mesh, flow | medium (557k to 712k cells), LAD Case A, 2 cycles, 20 snapshots; flow re-solved for every design |
| Platelets | current defaults: k_rs 3.7e-5, k_as = k_aa 4.6e-5, edge / reflect, activation radius 10 µm, 1.8 s, W = 8, `--no-media` |
| Software | Python 3.12, VTK 9.7 (pyvista 0.49); bare, R2, F1, F2, T2 geometry built with manifold3d 4.0, H1, H2, O1_17 with 3.5.5 (README) |
| Hardware | 32-vCPU workers `s12a-m1` (bare, R2, H2, F1 flows at 8 cores each) and `s12a-m2` (F2, H1, T2, O1_17 at 7 cores); seeds 1 core each, with idle cores given to them as k-d tree threads (`threads_ok`) |
| Runtime | flow 131 to 247 min; flow-field cache (`seeds.py --prepare`) 15 to 40 min; seeds 193 to 323 min each with many seeds per worker (O1_17 seed 5: 87 min) |
| Cost | part of about $322 for steps 1 and 2 (helper sessions plus computers); per-step cost not recorded |

W = 8 was chosen from timed bare runs (queue ids `timing_*` in `s12_jobs_lib.py` and the queue logs). The flow jobs are the `m1` and `m2` lists in `cfd/tools/s12_jobs_lib.py`. The 1A seed jobs (ids `fm_<design>_<seed>` in the queue logs) are not listed in the repository; the commands below follow the `S()` and `P()` helpers in that file and the parameters recorded in each `summary.json`.

```bash
# on a worker set up by cloud_setup.sh
cd /workspace/dentiflow/cfd
mkdir -p /workspace/q/jobs
../.venv/bin/python tools/s12_jobs_lib.py m1 | base64 -d > /workspace/q/jobs/m1.json
../.venv/bin/python tools/worker_queue.py /workspace/q --cores "$(nproc)"     # s12_worker.sh does this and pushes
# what each job runs, per design:
../.venv/bin/python run.py --preset medium --mode pulsatile --only bare --np 8 --cycles 2 --snapshots 20 --keep-snapshots --skip-existing --resume
../.venv/bin/python seeds.py --design bare --prepare 8
../.venv/bin/python seeds.py --design bare --seeds 1 --jobs 1 --weight 8 --no-media --out-root results/3_lad_waveform/fixed_model_medium
python3 tools/fixed_model_summary.py
```

Outputs: seeds in `cfd/results/3_lad_waveform/fixed_model_medium/<design>/seed<N>/`; flow metrics, mesh info and solver times per case in `cfd/results/3_lad_waveform/s12_flow_cases/medium/<design>/` (copied by `tools/s12_push.sh`). `tools/fixed_model_summary.py` writes `platelet_summary.csv`, `pairwise_faired.csv` (Holm-adjusted) and `flow_summary.csv` in `fixed_model_medium/`. No deck script reads them yet.

## Step 1C coarse vs medium, and Run A three-grid GCI

Purpose: measure how the flow and platelet results depend on the mesh.

### Step 1C (14 to 15 December)

Coarse flow for bare and R2 (2 cores each on `s12a-m2`, 149 to 156 min), 3 coarse seeds each at W = 8 (233 to 239 min each), compared with the 1A medium seeds. Cells: bare 349,000 / 635,000, R2 330,000 / 599,000.

```bash
../.venv/bin/python run.py --preset coarse --mode pulsatile --only bare --np 2 --cycles 2 --snapshots 20 --keep-snapshots --skip-existing --resume
../.venv/bin/python seeds.py --design bare --prepare 8 --case runs/coarse-pulsatile/bare
../.venv/bin/python seeds.py --design bare --seeds 1 --jobs 1 --weight 8 --no-media \
    --case runs/coarse-pulsatile/bare --out-root results/3_lad_waveform/mesh_convergence/platelets/coarse
python3 tools/mesh_compare.py      # -> mesh_convergence/coarse_vs_medium.csv
```

The 3.1 µm `fine` preset was attempted for bare and R2 on 32 cores (`f1`, `f2` lists) and stopped for budget: a cold start projected 24.4 h for two cycles, and a mapped cycle-2 start 16.4 h (`mesh_convergence/fine_attempt.json`). The abandoned fine mesh cost about $30.

### Run A (16 to 17 December, three-grid GCI)

| Item | Value |
|---|---|
| Designs | bare, R2, O3b_02 |
| Grids | coarse (10 µm), medium (7.5 µm), fine5 (5.0 µm: background 0.040 mm, wall level 1, stent level 3). Fine5 cells: bare 1,567,170, R2 1,471,131, O3b_02 1,492,449 |
| Flow | medium cycle 1 only (`config/c1map.json`, `--cycles 1 --snapshots 2`, 18 cores), its t = 0.9 s solution mapped onto fine5 (`tools/map_to_fine.py --src-time 0.9`, mapFields nearest-cell), then cycle 2 on fine5 with `run.py --resume` (28 cores); coarse re-solved on 4 cores |
| Platelets | W = 8, fixed model; fine5 seeds 1 to 5; coarse seeds 4 and 5 for bare and R2 (1 to 3 from step 1C), 1 to 5 for O3b_02; medium = 1A seeds (10 bare, 10 R2, 5 O3b_02) |
| GCI | `tools/gci.py` (Celik et al. 2008, unequal ratios); O3b_02 medium flow from `cfd/opt/results/round3/full/O3b_02_flow.json` |
| Hardware | three 32-vCPU workers, one per design (queues `bare`, `r2`, `o3b02`) |
| Runtime | medium cycle 1: 30 to 42 min; fine5 mesh 3 min; fine5 cycle 2: 67 min (R2), 94 min (bare), 198 min (O3b_02); fine5 flow-field cache 22 to 23 min (20 processes); fine5 seeds 50 to 189 min; coarse flow 39 to 47 min; coarse seeds 90 to 271 min. Queue start to end: 5.2 to 5.6 h per worker |
| Cost | not recorded |

The job list is `gci_queue()` in `cfd/tools/s12_jobs_lib.py` (`g1` bare, `g2` R2, `g3` O3b_02). The queue logs show the map step failing for bare and R2 and being requeued with `tools/queue_retry.py` (ids ending `_r1`, `_r2`); the reason is not in the logs. A scheduling bug in `worker_queue.py`, fixed in that branch, ran bare and R2 fine5 seeds 1 to 4 on one k-d tree thread (run time only).

```bash
cd /workspace/dentiflow/cfd
../.venv/bin/python tools/s12_jobs_lib.py g1 | base64 -d > /workspace/q/jobs/g1.json
touch /workspace/q/CLOSED
../.venv/bin/python tools/worker_queue.py /workspace/q --cores "$(nproc)"    # gci_worker.sh does this and pushes
# the key steps inside g1:
../.venv/bin/python run.py --preset fine5 --mode pulsatile --only bare --np 10 --cycles 2 --snapshots 20 --mesh-only
../.venv/bin/python run.py --config config/c1map.json --preset medium --mode pulsatile --only bare --np 18 --cycles 1 --snapshots 2
#   copy runs/medium-pulsatile-c1map/bare/{constant/polyMesh,constant/boundaryData,system,0.9/U,0.9/p} to /workspace/src_c1_bare
../.venv/bin/python tools/map_to_fine.py --fine runs/fine5-pulsatile/bare --src /workspace/src_c1_bare --src-time 0.9 --np 28
../.venv/bin/python run.py --preset fine5 --mode pulsatile --only bare --np 28 --cycles 2 --snapshots 20 --keep-snapshots --skip-existing --resume
../.venv/bin/python seeds.py --design bare --prepare 20 --case runs/fine5-pulsatile/bare
../.venv/bin/python seeds.py --design bare --seeds 1 --jobs 1 --weight 8 --no-media \
    --case runs/fine5-pulsatile/bare --out-root results/3_lad_waveform/mesh_convergence/platelets/fine5
python3 tools/gci.py --fine fine5 --designs bare,R2_big_round,O3b_02
```

Outputs: `cfd/results/3_lad_waveform/mesh_convergence/gci.csv` and `design_vs_bare.csv` (from `tools/gci.py`), seeds in `mesh_convergence/platelets/{coarse,fine5}/`, flow metrics and mesh info in `s12_flow_cases/{coarse,fine5,medium_c1map}/`. No deck script reads them.

## Extra platelet seeds (18 December 2026)

Purpose: enough seeds (10 coarse, 10 medium, 15 fine5) to tell whether O3b_02's platelet margin narrows with mesh.

| Item | Value |
|---|---|
| Flow | regenerated with Run A's exact jobs (coarse 2 cycles on 4 ranks; medium cycle 1 on 18 ranks, `config/c1map.json`; map to fine5 at t = 0.9 s; fine5 cycle 2 on 28 ranks); metrics identical to Run A's |
| Platelets | fixed model, W = 8, 1.8 s; seeds 6-15 on fine5 and 6-10 on coarse; `--threads 2` each, 15 seeds at once on 30 of 32 vCPUs |
| Hardware | one dedicated 32-vCPU, 64 GiB Blob computer per design, Ubuntu 24.04.5, packages as in `cfd/requirements-lock.txt` |
| Runtime | medium cycle 1 50 to 60 min, fine5 cycle 2 125 to 171 min, flow-field cache 20 to 25 min, seeds 107 to 167 min; 5.9 to 6.2 h per worker |
| Cost | about $58 (computers) |
| Saved flow | Blob volume `dentiflow-flows-1218`: `<design>/coarse-pulsatile.tgz`, `medium-pulsatile-c1map.tgz`, `fine5-pulsatile.tgz` (gzip -1, 8.6 to 9.4 GB per design, with the platelet flow-field cache; extract from `cfd/`) |

```bash
# one worker per design (bare, R2_big_round, O3b_02); writes the closed job queue and runs it
bash cfd/tools/seeds_worker.sh seeds-bare bare
# or, with the saved flow extracted into cfd/runs/, seeds only:
cd cfd && python3 seeds.py --design O3b_02 --seeds 6-15 --jobs 15 --threads 2 --weight 8 --no-media \
  --out-root results/3_lad_waveform/mesh_convergence/platelets/fine5 --case runs/fine5-pulsatile/O3b_02
python3 tools/seed_ratio_ci.py      # ratios, 95% CIs, mesh-trend test -> mesh_convergence/seed_ratio_ci.csv
python3 tools/gci.py                # GCI with all seeds (--o3b-medium runb uses Run B's medium O3b_02 solve)
```

The workers' seed list was changed while they ran (first cut to 7 fine5 seeds at 4 threads for budget, then restored); the final runs are the 15 fine5 and 10 coarse seeds above, with the job ids in `s12_flow_cases/queue_logs/seeds-*/`.

Both files are on branch `blob/extra-seeds-2026-12-18`, not yet on `main`. The regenerated coarse, medium-cycle-1 and fine5 OpenFOAM cases are saved compressed in the Blob volume `dentiflow-flows-1218`, one folder per design (`coarse-pulsatile.tgz`, `medium-pulsatile-c1map.tgz`, `fine5-pulsatile.tgz`). Extract them from `cfd/` so they land in `runs/`:

```bash
tar xzf /path/to/dentiflow-flows-1218/<design>/fine5-pulsatile.tgz      # run from cfd/
```

## Step 1D sensitivity and Run B O3b_02 robustness

Purpose: check that the design-vs-bare platelet margin survives changes in flow, blood model, embedding and kinetics.

| Variant | How | Output folder (`cfd/results/3_lad_waveform/sensitivity/`) |
|---|---|---|
| (a) Hyperemia x3 | designs `*_hyp3`: mean 126.6, peak 237.3 mL/min, same waveform; platelet dt stays 1e-4 s | `hyperemia/<design>_hyp3/` |
| (b) Newtonian | designs `*_newt`: 3.45 mPa s | `newtonian/<design>_newt/` |
| (c) Embedding 25 / 50 µm | designs `*_emb25`, `*_emb50` (`run.py embed_struts`, lumen radius kept) | `embed25/`, `embed50/` |
| (d) Kinetics x0.5 | `--param k_rs_m_s=1.85e-5 --param k_as_m_s=2.3e-5 --param k_aa_m_s=2.3e-5` on the 1A flow | `kinetics_x0.5/` |
| (d) Kinetics x2 | `k_rs_m_s=7.4e-5`, `k_as_m_s=9.2e-5`, `k_aa_m_s=9.2e-5` | `kinetics_x2/` |
| (d) Old k_rs | `k_rs_m_s=3.7e-6` | `krs_old/` |
| (d) Activation radius | `activation_radius_um=5` or `20` | `actradius_5/`, `actradius_20/` |
| (e) Ito drift | `ito_drift=true` (shear-rate gradient fitted over the 12 nearest points) | `ito_drift/` |

| Item | Step 1D (14 to 15 Dec) | Run B (16 to 17 Dec) |
|---|---|---|
| Designs | bare, R2, H2 | O3b_02: hyperemia, Newtonian, 50 µm embedding, Ito drift, rest-flow seeds 6 to 10 |
| Mesh, platelets | medium; W = 8; fixed model; 3 seeds per arm | same; rest flow re-solved |
| Hardware | 32-vCPU workers `s12a-s1` (hyperemia at 12 cores, Newtonian at 4), `s12a-s2` (embedding at 8), `s12a-m1` (kinetic variants on the 1A flow) | one 32-vCPU worker `runb-w1` ran the whole list; seeds at 4 k-d tree threads each, every job under `timeout`. A second worker (`runb-w2`) started the rest half and its log records nothing finished. |
| Runtime | variant flows 59 to 217 min; seeds 56 to 328 min | O3b_02 rest flow 285 min (8 cores), hyperemia 166 min (12), Newtonian 78, embedding 75 (8 each); cache 10 to 20 min; seeds 73 to 100 min; 7.1 h queue start to end |
| Cost | part of about $322 for steps 1 and 2 | not recorded |

The 1D flow jobs are the `s1` and `s2` lists in `cfd/tools/s12_jobs_lib.py` (the H2 variants were added to those queues later and are not in the file); the 1D seed jobs are not listed in the repository. Run B's exact job list is `cfd/tools/runb_jobs.py`.

```bash
# Step 1D, per variant (seed commands follow S() in s12_jobs_lib.py)
../.venv/bin/python run.py --preset medium --mode pulsatile --only bare_hyp3 --np 12 --cycles 2 --snapshots 20 --keep-snapshots --skip-existing --resume
../.venv/bin/python seeds.py --design bare_hyp3 --prepare 8
../.venv/bin/python seeds.py --design bare_hyp3 --seeds 1 --jobs 1 --weight 8 --no-media --out-root results/3_lad_waveform/sensitivity/hyperemia
../.venv/bin/python seeds.py --design bare --seeds 1-3 --jobs 3 --weight 8 --no-media \
    --param k_rs_m_s=1.85e-5 --param k_as_m_s=2.3e-5 --param k_aa_m_s=2.3e-5 --out-root results/3_lad_waveform/sensitivity/kinetics_x0.5

# Run B
cd /workspace/dentiflow/cfd
../.venv/bin/python tools/runb_jobs.py all > /workspace/q/jobs/runb.json
touch /workspace/q/CLOSED
../.venv/bin/python tools/worker_queue.py /workspace/q --cores "$(nproc)"    # runb_worker.sh: setup, manifold3d < 4 check, queue, push

python3 tools/sensitivity_summary.py
```

Outputs: seeds under `cfd/results/3_lad_waveform/sensitivity/<variant>/<design>/seed<N>/` (Run B rest seeds 6 to 10 in `fixed_model_medium/O3b_02/`), flow metrics in `s12_flow_cases/medium/<case>/`. `tools/sensitivity_summary.py` writes `sensitivity/summary.csv`. No deck script reads it.

### TVW120_90 robustness (21 December 2026)

Same protocol as Run B, on `R4_TVW120_90`: designs `R4_TVW120_90_hyp3`, `_newt`, `_emb50` (in `config/experiment.json`), medium mesh, W = 8, fixed model, 3 seeds each; bare arms from step 1D, baseline from round 4's `fixed_model_medium/R4_TVW120_90/`. Branch `blob/tvw-sensitivity-2026-12-21`, code at commit `6ce3dfd`. One dedicated 32-vCPU, 64 GiB worker; flows on 14 (hyperemia) and 8 ranks, seeds at 3 k-d tree threads with OMP/BLAS pinned to 3. Worker versions and queue logs: `cfd/results/3_lad_waveform/sensitivity/logs_tvw/tvw-sens-w1/`.

```bash
curl -fsSL https://raw.githubusercontent.com/adityatummala5/sanhita-s-science-fair-project/blob/tvw-sensitivity-2026-12-21/cfd/tools/tvw_sens_worker.sh -o /tmp/tvw_worker.sh
bash /tmp/tvw_worker.sh tvw-sens-w1      # setup, manifold3d < 4 check, queue (tools/tvw_sens_jobs.py), push after each job
# without push rights, on a worker set up by cloud_setup.sh:
../.venv/bin/python tools/tvw_sens_jobs.py > /workspace/q/jobs/tvw.json && touch /workspace/q/CLOSED
../.venv/bin/python tools/worker_queue.py /workspace/q --cores "$(nproc)"
python3 tools/tvw_sens_summary.py        # sensitivity/tvw_summary.csv: TVW120_90, R2, O3b_02 vs bare, CIs
```

Outputs: seeds in `sensitivity/<variant>/R4_TVW120_90_<suffix>/seed<N>/`, flow metrics and geometry in `round4_flow_cases/medium/R4_TVW120_90_<suffix>/`. Runtime 4 h 38 min (flows 78 to 169 min, seeds 97 to 117 min); worker cost about $14.70.

## Validation

Purpose: compare the fixed platelet model with two published experiments (14 December, helper B).

### Kolandaivelu et al. 2011 (thin vs thick struts)

| Item | Value |
|---|---|
| Config | `cfd/validation/kolandaivelu2011.json`: `kol_thin81` (`added_um` -19) and `kol_thick162` (+62), strut width 100 µm; LAD waveform shape rescaled to mean 111, peak 200 mL/min; steady run at 111 mL/min |
| Mesh, flow | medium, 596k (thin) and 776k (thick) cells, Carreau, 2 cycles, 20 snapshots |
| Platelets | fixed model, seed annulus from r = 1.38 mm, W = 40, 1.8 s; seeds 1 to 5 at k_rs 3.7e-5 (inert and reactive wall), 1 to 3 at 3.7e-6 (inert); reactive wall via `validation/vplatelets.py` |
| Runtime | pulsatile flow 90 min (thin), 172 min (thick); steady 41 and 48 min; about 65 min per seed on one core |
| Hardware | Blob cloud computers (size not recorded for this case); the docstring uses `--np 14` and `--jobs 20` |
| Cost | part of about $322 for steps 1 and 2 |

```bash
python3 validation/kolandaivelu.py cfd --np 14
python3 validation/kolandaivelu.py equivalence --weight 40
python3 validation/kolandaivelu.py platelets --jobs 20 --weight 40 --seeds 1,2,3,4,5 --walls inert,reactive --krs 3.7e-5
python3 validation/kolandaivelu.py platelets --jobs 20 --weight 40 --seeds 1,2,3 --walls inert --krs 3.7e-6
python3 validation/kolandaivelu.py recirc
python3 validation/kolandaivelu.py summary
```

Outputs: `cfd/results/5_validation/kolandaivelu2011/` (`comparison.json` and `recirculation.json` from the `summary` and `recirc` stages, `krs_*/seeds.csv`, `flow_metrics/`, `equivalence_check/`). Flow cases go to `cfd/runs/medium-{pulsatile,steady}-kolandaivelu/`.

### Karino and Goldsmith 1979 (sudden expansion)

| Item | Value |
|---|---|
| Flow | axisymmetric 5° wedge, 0.917 to 3.00 mm, 1.5 mm upstream, 25 mm downstream, 122,040 cells, steady Newtonian simpleFoam through the pipeline's Docker backend; 20% hematocrit: mu 0.0023 Pa s in the code (Reynolds number 38; the README writes 0.0230 Pa s), mean inlet velocity 9.0 cm/s, rho 1050 kg/m³ |
| Platelets | own tracker with the project's transport and adhesion rules, activation and aggregation off, dt 2 ms, 60 s, 5e5 /µL, one seed per constant: k_rs 3.7e-5 (`project`), 3.7e-6 (`old_coded`), 1e-7 (`low_k`) |
| Runtime | flow 34 min; each tracking run 167 to 173 min |
| Hardware | first three runs on a 32-vCPU worker (lost with the worker); committed reruns on a 4-vCPU worker |
| Cost | part of about $322 for steps 1 and 2 |

```bash
python3 validation/karino_goldsmith.py flow --hct 0.2
python3 validation/karino_goldsmith.py grid --hct 0.2
python3 validation/karino_goldsmith.py track --hct 0.2 --krs 3.7e-5 --seed 1 --tag project
python3 validation/karino_goldsmith.py track --hct 0.2 --krs 3.7e-6 --seed 1 --tag old_coded
python3 validation/karino_goldsmith.py track --hct 0.2 --krs 1e-7   --seed 1 --tag low_k
python3 validation/karino_goldsmith.py summary --hct 0.2
```

Outputs: `cfd/results/5_validation/karino_goldsmith1979/seeds/hct20_<tag>_seed1/` (`profile.csv`, `summary.json`), `flow/`, the digitised measurements `digitized_sorensen2002.csv`, and `summary.csv` from the `summary` stage. The `summary` stage needs only numpy and the committed files. It divides each profile by its own plateau (mean over z = 10 to 18 mm), takes the peak and minimum between the first point after the step and z = 10 mm, writes `summary.csv` and prints the normalised table. Its output matches the committed table (section 2 of `cfd/results/5_validation/README.md`) to every printed digit. For the measured profile it prints the positions of the digitised points (1.97 and 5.05 mm), where that table gives ranges (2 to 3 mm, 4.5 to 5 mm). The 0% hematocrit runs did not finish. No deck script reads either validation folder.

## Strength crown test

Purpose: measure what each strut shape costs or gains in radial strength (4 December).

Crown-tip snap fix (18 December 2026): until then `crown_fea.py` snapped outline vertices onto the crown-tip symmetry planes only within 0.01 µm, but the outer corner of each cut sits about 0.5 µm off the plane, so the outer half of each cut face was unconstrained and every crown, crimp, fatigue, ring and tolerance result was too soft. The tolerance is now 1 µm (`APEX_SNAP_UM`); `DENTIFLOW_APEX_SNAP_UM=0.01` reproduces the earlier runs. Every result JSON written since records `apex_snap_um`. The strength and crimp tables were rerun with the fix (`bash strength/run_crown_all.sh 4 4`, `bash strength/run_crimp_all.sh 4 4`, from `cfd/`); fatigue, the whole ring, the ring mesh check and the O3b_02 tolerance study were not, so their numbers still come from the old model.

| Item | Value |
|---|---|
| Model | `cfd/strength/crown_fea.py`: flattened crown unit (half crown, one arm, half crown), mirror planes at the crown tips; crown centre-line radius 75 µm, 9 crowns per side, 18° arms; C3D10 tetrahedra from a height field |
| Material | L605: E 243 GPa, nu 0.30, yield 552 MPa, UTS 1,103 MPa (true 1,544 MPa at 40% uniform elongation), linear hardening, fracture strain ln(1.45) = 0.37 |
| Load steps | elastic job (small hoop opening) for stiffness; full job: crimp 3.2 to 2.0 mm, expand to 3.5 mm, release, crush to 12% read at 10%; `*STEP,NLGEOM,INC=2000`, `*STATIC 0.05,1.,1e-6,0.2`. H2's release needed the end-of-expansion force (0.519 N) ramped to zero (`--release-force`; now an automatic fallback) |
| Mesh | standard h = 0.015 mm, nz = 3 (57,771 nodes for bare); mesh check on bare at h 0.02 / nz 2 (25,485 nodes) and h 0.01 / nz 4 (149,247 nodes). The script's defaults (h 0.010, nz 6) are not the standard mesh |
| Designs | bare, F1, F2, H1, R2, H2, T2 |
| Software | CalculiX 2.21, gmsh 4.15 |
| Timeout | `CCX_TIMEOUT_S`, default 5,400 s |
| Runtime | about 25 min per design at the standard mesh (21 to 49 min range in `PROJECT_CONTEXT.md`) |
| Hardware, cost | the documented command uses `--threads 8`; machine and cost not recorded |

```bash
for d in bare F1_rounded F2_faired H1_hybrid R2_big_round H2_round_bigfillet T2_long_taper; do
  python3 strength/crown_fea.py --design $d --h 0.015 --nz 3 --threads 8 --out strength/runs
  python3 strength/postprocess.py strength/runs/${d}_h0.015_nz3
done
python3 strength/crown_fea.py --design bare --h 0.02 --nz 2 --threads 8 --out strength/runs
python3 strength/crown_fea.py --design bare --h 0.01 --nz 4 --threads 8 --out strength/runs
python3 strength/postprocess.py strength/runs/bare_h0.02_nz2 strength/runs/bare_h0.01_nz4
python3 strength/summarize.py
```

To rerun everything above in one go with 4 runs at once and 4 CalculiX threads each: `bash strength/run_crown_all.sh 4 4` (3 h 25 min on one 16-vCPU computer, about $1.30, 18 December, corrected model; the fine bare mesh needs the default `CCX_TIMEOUT_S` of 5,400 s or more).

Outputs: `cfd/results/4_structural/strength/summary.csv`, `mesh_check.csv`, `crush_curves.png`, `crown_strain_maps.png` (from `strength/summarize.py`). The per-run files in `cfd/strength/runs/` (`result.json`, `strain.json`) were never committed for the 4 December runs (a `runs/` pattern in `cfd/.gitignore` caught them); the 18 December reruns commit them. `deck/build_deck.py` reads `strength/summary.csv` and `deck/make_strength_figures.py` reads `cfd/strength/runs/`.

## Crimp and expand

Purpose: check that each design can be crimped onto a balloon and opened like bare (6 December).

The crown-tip snap fix described under the strength crown test applies here too.

| Item | Value |
|---|---|
| Model | `cfd/strength/crimp_expand.py`, same crown unit, h 0.015 / nz 3, 4 threads by default |
| Load steps | crimp 3.2 to 1.1 mm, expand to 3.4 mm, release (ramped release as fallback); interference when a point crosses a mirror plane by more than 3 µm |
| Pass rule | no measure more than 10% worse than bare; 0.5-point slack on recoil and foreshortening |
| Designs | bare, F1, R2, F2, T2, H1, H2, O1_01, O1_03, O1_05, O1_14, O1_15, O1_17, O1_25 |
| Timeout | `CCX_TIMEOUT_S` 10,800 s default |
| Hardware | 8 cloud computers (8 vCPU) |
| Runtime | 17 to 161 min per design (`runtime_s`; O1_03 and O1_14 diverged in expansion and have none) |
| Cost | about $10 |

```bash
python3 strength/crimp_expand.py --design H2_round_bigfillet --out /workspace/crimp
cp /workspace/crimp/H2_round_bigfillet/crimp_expand.json results/4_structural/crimp_expand/H2_round_bigfillet.json
python3 tools/build_tables.py crimp_expand
```

Outputs: `cfd/results/4_structural/crimp_expand/<design>.json` and `summary.csv`. `tools/build_tables.py crimp_expand` rebuilds `summary.csv` from the 14 JSON files and prints the README table, with the verdict from the pass rule (limit 1.1 times bare's value, plus 0.5 points for recoil and foreshortening). Both match the committed CSV and README table exactly. No deck script reads this folder.

## Optimizer rounds 1 to 3

Purpose: search strut cross-sections with multi-objective Bayesian optimization (BoTorch Gaussian processes, qLogNEHVI). Objectives: less slow-flow area, fewer platelets, more crush resistance; constraints: crush at least bare's, metal at most +10%, and from round 2 on, crimp to 1.1 mm.

Fidelities in `cfd/opt/evaluate.py`:

| Mode | What it runs |
|---|---|
| `screen` | steady coarse flow (`run.py --mode steady --preset coarse --np 4`) and the coarse crown test (h 0.02, nz 2, 4 threads, `CCX_TIMEOUT_S` 1,800 s) |
| `full` (round 1) | `compare_platelets.py --preset medium --stage cfd --np 8`, seed 1 by `compare_platelets`, seeds 2 to N by `seeds.py` (old weight rule), standard crown test (h 0.015, nz 3, `CCX_TIMEOUT_S` 5,400 s) |
| `crimp` | `strength/crimp_expand.py` (crimp 1.1, expand 3.4) |
| `fullflow` (round 3) | medium pulsatile flow plus the standard crown test side by side |
| `fullplatelets` (round 3) | `seeds.py --prepare 8`, then seeds at the given W into `cfd/results/3_lad_waveform/fixed_model_medium/` |

### Round 1 (5 to 6 December, around H2)

Shoulder radius 20 to 50 µm, base fillet 20 to 60 µm, side taper 0 to 40 µm, edge thickness 25 µm; 25 scrambled Sobol points (seed 7) plus the 7 existing designs. 14 of 25 new shapes finished the screen (the rest failed or hung in CalculiX). 8 picked for full runs, 7 finished (O1_09 stopped after 10 h). Full runs used the old platelet model (k_rs 3.7e-6, plane / stay, W about 32.6, 3 seeds), so their platelet numbers are superseded. Hardware: 8 cloud computers (8 vCPU). Runtime: screen about 12 min per shape (flow up to 7.5 min, crown 5 to 31 min); full runs 3 to 4 h (flow 82 to 134 min, crown 91 to 141 min). Cost: about $45 ($15 screen including the lost first attempt, $30 full).

```bash
python3 opt/make_round1.py                         # -> opt/round1_candidates.json
python3 opt/evaluate.py screen bare F1_rounded O1_01 O1_02    # ... every candidate
python3 opt/propose.py --q 8                       # -> opt/results/round1/proposal.json
python3 opt/evaluate.py full O1_17 --seeds 3       # each picked shape
```

To rebuild `full_summary.csv` (numpy only):

```bash
python3 tools/build_tables.py round1
```

It reads `full_runs/<shape>/` (flow `metrics.json` and `geometry.json`, the seed `summary.json` files, strength `result.json`), checks them against `full/<shape>.json`, and takes H2's five platelet runs from `cfd/results/3_lad_waveform/platelet_comparison_medium_lad/` and `seeds_medium_lad/` for the Welch t-test. As in the committed table, the H2 and bare reference values are the published, rounded numbers in `new_designs_medium_lad/summary.csv` (slow-flow area 1.86 mm², 4,230 platelets, 1,005 per mm², recirculation 0.00059 mm³, 6,827 bare platelets) and `cfd/results/4_structural/strength/summary.csv` (233 and 92.7 kPa). The output matches the committed file exactly. With full-precision references, five entries would move by 1 or 2 points: `slow_vs_H2` for O1_25 (0 to -1) and `recirc_vs_H2` for O1_03 (6 to 5), O1_14 (91 to 89), O1_15 (-37 to -38) and O1_25 (40 to 39); the script prints these.

Outputs: `cfd/opt/results/round1/screen/`, `full/`, `full_runs/` (per-shape flow, platelet and strength files), `proposal.json`, `full_summary.csv`, `wss_maps/`. `propose.py` reads `cfd/results/3_lad_waveform/new_designs_medium_lad/summary.csv` and `cfd/results/4_structural/strength/summary.csv` for the existing designs.

### Round 2 (7 December, inset fillet)

21 candidates (`opt/make_round2.py`, Sobol seed 11): O1_15 and O1_17 with the fillet carved inside the footprint (capped at 30 µm) plus 19 points over shoulder 0 to 35, inset fillet 5 to 30, taper 0 to 40 µm. 18 were screened and crimped. Screen 4 to 52 min for the flow and 4 to 53 min for the crown test per shape; crimp 21 to 79 min. Hardware and cost not recorded.

```bash
python3 opt/make_round2.py
python3 opt/evaluate.py screen O2_C15 O2_C17 O2_01    # ...
python3 opt/evaluate.py crimp  O2_C15 O2_C17 O2_01    # ...
python3 tools/build_tables.py round2
```

Outputs: `cfd/opt/results/round2/screen/`, `crimp/`, `summary.csv` and `README.md`. `tools/build_tables.py round2` builds `summary.csv` and the README table, with bare and R2 as reference rows from the round 1 screen and `cfd/results/4_structural/crimp_expand/`. Round 2 had no table before; the ranges it gives (metal -8 to -56%, screen crush 11 to 62 kPa, all 18 crimp to 1.1 mm) agree with `docs/PROJECT_CONTEXT.md` (7 December update). O2_14, O2_15 and O2_16 have no screen or crimp files anywhere in the git history.

### Round 3 (14 to 15 December, strut width; O3b_02 winner)

24 Sobol points (seed 13) over width 90 to 130 µm, shoulder 0 to 50 µm, taper 0 to 40 µm (edge 25 µm), no fillets, plus `O3_R2w110` and bare and R2 as references; screen and crimp for all. `propose.py --round 3` found only O3_24 feasible, so `--round 3b` proposed 6 new shapes from GP models of the screen (4,096-point Sobol pool, seed 31, probability feasible >= 0.8, qLogNEI). O3b_05 was dropped as a near copy. Full evaluation of O3_24, O3b_01 to O3b_04 and O3b_06: medium flow, standard crown test, crimp test and 5 fixed-model seeds at W = 8. Software: manifold3d 4.0.0 on the workers. Width code check: `opt/check_width.py`.

Hardware: screen on three 32-vCPU workers (`r3-screen-w1` to `w3`, 70 to 96 min); full runs on two 32-vCPU workers, 3 shapes each. Runtime per job (`cfd/opt/results/round3/logs/*/status.txt`): screen 9 to 18 min, crimp 20 to 96 min, `fullflow` 196 to 250 min (three flows sharing a worker), `fullplatelets` with 5 seeds 179 to 201 min. Cost: about $60 (round 3 README).

```bash
python3 opt/make_round3.py
python3 opt/check_width.py
python3 opt/evaluate.py screen bare --round 3          # each reference and O3_* shape
python3 opt/evaluate.py crimp  bare --round 3 --threads 3
python3 opt/propose.py --round 3 --q 8                 # -> opt/results/round3/proposal.json
python3 opt/propose.py --round 3b --q 6                # 6 shapes were picked; the q used is not recorded
python3 opt/evaluate.py crimp O3b_02 --threads 2
python3 opt/evaluate.py fullflow O3b_02 --np 8 --threads 2
python3 opt/evaluate.py fullplatelets O3b_02 --seed-list 1-5 --weight 8 --jobs 5
python3 tools/fixed_model_summary.py
```

On the workers these ran through `bash opt/worker_round3.sh NAME JOBS_BASE64 8` (`opt/run_jobs.py`, 8 jobs at a time). Outputs: `cfd/opt/results/round3/screen/`, `crimp/`, `full/<name>.json` and `<name>_flow.json`, `proposal.json`, `proposal_3b.json`, `width_check.json`, `logs/`; seeds in `cfd/results/3_lad_waveform/fixed_model_medium/<name>/`. No deck script reads round 1 to 3 results.

To rebuild the README's screen and full-evaluation tables (numpy only):

```bash
python3 tools/build_tables.py round3
```

It writes `screen_summary.csv` and `full_summary.csv` in `cfd/opt/results/round3/` and prints both tables and the pairwise Welch t-tests. The screen table (with its crimp columns) uses the 27 shapes in `opt/round3_candidates.json`, refits the screen-to-full slow-flow line from round 1 data and checks it against `proposal.json`. The full table uses platelet seeds 1 to 5 only, as the README does; O3b_02 has had 10 seeds since Run B (17 December). The screen table matches the README exactly. In the full table, two shapes differ in the last digit, and the JSON files (unchanged since they were first committed) are right:

| Shape | Column | README | From the JSON |
|---|---|---|---|
| O3b_03 | slow-flow area | 2.58 mm² | 2.57 mm² (2.5746) |
| O3b_03 | recoil (crimp test) | 5.2% | 5.1% (5.149) |
| O3_24 | slow-flow area | 2.66 mm² | 2.65 mm² (2.6549) |
| O3_24 | recoil (crimp test) | 5.2% | 5.1% (5.147) |

The row order does not change. The README's statement that the five 3b shapes cannot be told apart at "p = 0.27 to 0.97" does not match the seeds either: the 10 pairwise p-values among them run from 0.08 (O3b_02 against O3b_06) to 0.97. The O3_24 comparisons (p = 0.004 to 0.046) match. The README itself has not been changed.

## Fatigue, whole-ring contact and structural closeout

Purpose: check fatigue life and crimping with contact for the finalists (15 December), then refine the ring mesh and test O3b_02's manufacturing tolerance (16 to 17 December).

### Fatigue (Goodman)

`cfd/strength/fatigue.py`, same crown unit, h 0.015 / nz 3: crimp 1.1 mm, expand 3.4 mm, deploy at 80 mmHg, 3 cycles 80/160 mmHg. `vessel` mode: artery spring, compliance 6% per 100 mmHg, unstented diameter 3.0 mm. `disp` mode: native 4.8% diameter change forced (needs the vessel run first). Goodman with S_e 207 MPa and S_u 1,449 MPa (Marrey et al. 2006), tensor method (Marrey et al. 2018). Mesh check on bare at h 0.02 / nz 2 and h 0.01 / nz 4. `CCX_TIMEOUT_S` 10,800 s default. Designs bare, F1, R2, O3b_02, O3b_01. Runtime 25 to 35 min per standard run on 4 threads. Cost: part of about $322 for steps 1 and 2.

```bash
python3 strength/fatigue.py --design bare --mode vessel --threads 4 --out /workspace/fatigue
python3 strength/fatigue.py --design bare --mode disp   --threads 4 --out /workspace/fatigue
python3 strength/fatigue.py --design bare --mode vessel --h 0.02 --nz 2 --out /workspace/fatigue   # mesh check, also h 0.01 nz 4
python3 strength/summarize_fatigue.py --runs /workspace/fatigue --se 207 --su 1449 --out results/4_structural/fatigue
```

Outputs: `cfd/results/4_structural/fatigue/` (`summary.csv`, `safety_factors.json`, Goodman plots, per-run JSON and worst-2% node files) from `strength/summarize_fatigue.py`. The full per-node files are on the unmerged branches `blob/s12-tmp-fatigue-w1` and `blob/s12-tmp-ring-w2c`.

### Whole ring with contact

`cfd/strength/ring_fea.py`: 18 arms, frictionless penalty contact 10^7 MPa/mm, prescribed radial displacement of the abluminal nodes; crimp 1.1, expand 3.4, release, then a second job with a 12% displacement-controlled crush read at 10%. Mesh h 0.06 / nz 1 (52,000 to 54,000 nodes), compared with the crown unit at the same mesh (`--reference`). Bare also with `--no-contact`; H2 with `--flat-tol 0.999`. CalculiX factors on one thread. `CCX_TIMEOUT_S` defaults 14,400 / 10,800 s. Runtime: job 1 about 20 to 22 min (about twice that with a ramped release), crush job 20 to 23 min. Cost: part of about $322 for steps 1 and 2.

```bash
python3 strength/ring_fea.py --design bare --h 0.06 --nz 1 --threads 1 --out /workspace/ring
python3 strength/ring_fea.py --design bare --h 0.06 --nz 1 --threads 1 --reference --out /workspace/ring
python3 strength/ring_fea.py --design bare --h 0.06 --nz 1 --threads 1 --no-contact --out /workspace/ring
python3 strength/ring_fea.py --design H2_round_bigfillet --h 0.06 --nz 1 --threads 1 --flat-tol 0.999 --out /workspace/ring
# copy ring.json / unit.json in as ring_<design>.json and unit_<design>_h0.06_nz1.json, then:
python3 strength/summarize_ring.py results/4_structural/ring_contact
```

Outputs: `cfd/results/4_structural/ring_contact/` (`summary.csv`, `crush_curves.png`, `crimp_gap.png` from `strength/summarize_ring.py`).

### Structural closeout (branch `blob/structural-closeout-2026-12-16`)

Ring mesh check: bare and O3b_02 at h 0.04 / nz 2 (about 155,000 nodes), `CCX_TIMEOUT_S=36000`, one thread, job list `cfd/opt/jobs_closeout_ring.txt`. Runtime: bare 253 min, O3b_02 342 min (both jobs), unit 2 to 3 min. Outputs: `cfd/results/4_structural/ring_mesh_check/` (JSON copied by `opt/closeout_push.sh`). `python3 tools/build_tables.py ring_mesh_check` writes `summary.csv` there and prints the README table, taking the 60 µm columns from `cfd/results/4_structural/ring_contact/` (`ring_<design>.json`, `unit_<design>_h0.06_nz1.json`). It matches the README except for O3b_02 at 60 µm × 1: the README gives 0.44 and 0.97 for ring strain after crimp and after expansion, which are the crown unit's values (`unit_strain_*_p99_9` in `ring_contact/summary.csv`); the ring's own values in `ring_O3b_02.json` are 0.41 and 0.84. So O3b_02's expansion strain rises 4% with refinement (0.84 to 0.88), not falls from 0.97, and the README's "10 to 18%" applies to bare only. The README's percentage changes were computed from rounded table values, so a few differ by 0.1 from the raw ones (bare ring crush -4.0%, unit -1.2%; O3b_02 gap -0.4 µm).

O3b_02 tolerance: variants in `cfd/opt/round3t_candidates.json` (width 110.4 / 115.4 / 120.4 µm, shoulder 38.6 / 48.6 / 58.6 µm; six variants plus O3b_02). Each got the screen (`CCX_TIMEOUT_S=5400`), the crimp test (`CCX_TIMEOUT_S=14400`) and fatigue in vessel mode; O3t_s38 also got `fullflow --np 4` and `fullplatelets` with 3 seeds at W = 8. Job lists `cfd/opt/jobs_closeout_tol.txt` and `cfd/opt/jobs_closeout_fat.txt`. The fatigue results come from the `fat` worker (1 thread each, 73 to 95 min); the duplicate fatigue lines in the `tol` list finished in 0.0 min per its status log. Other runtimes: screens 25 to 51 min, crimps 49 to 71 min, O3t_s38 full evaluation 652 min. Hardware: Blob cloud workers set up by `opt/worker_closeout.sh` (default 4 jobs at a time); size not recorded. Cost not recorded.

```bash
bash opt/worker_closeout.sh tol opt/jobs_closeout_tol.txt 4     # sets up, runs the list, pushes; or:
python3 opt/run_jobs.py opt/jobs_closeout_tol.txt 4              # needs /workspace/joblogs to exist
python3 strength/summarize_fatigue.py --runs /workspace/fat --se 207 --su 1449 --out results/4_structural/fatigue_tolerance
```

Outputs: `cfd/opt/results/round3/screen/`, `crimp/`, `full/O3t_s38*.json`; `cfd/results/4_structural/fatigue_tolerance/` (from `strength/summarize_fatigue.py`); `cfd/opt/results/round3/tolerance/summary.csv` (from `python3 tools/build_tables.py tolerance`, which matches the committed CSV and README table exactly; it reads the round 3 screen and crimp JSON and the fatigue safety factors from the per-run JSON files in `fatigue_tolerance/` and, for bare and O3b_02, `cfd/results/4_structural/fatigue/`); O3t_s38 seeds in `cfd/results/3_lad_waveform/fixed_model_medium/O3t_s38/`. No deck script reads any of these.

## Optimizer round 4 and new designs

Purpose: thinner struts and crown-to-arm variable width (18 December), leading to TVW120_90. Every step (candidate generation `opt/make_round4.py`, the strength and crimp screen `opt/round4_screen.py`, the four full evaluations, the coarse and fine5 mesh check, the whole ring, fatigue and tolerance), with commands, settings, hardware, runtimes and costs, is in `docs/REPRODUCE_ROUND4.md`. Results and tables: `cfd/opt/results/round4/README.md` (`tools/round4_summary.py`, `tools/round4_mesh_summary.py`), `cfd/results/3_lad_waveform/round4_flow_cases/`, `cfd/results/4_structural/ring_round4/` and `fatigue_round4/`. `python3 tools/seed_ratio_ci.py` gives the mesh-trend tests for TVW120_90 and DVW118_90 beside R2 and O3b_02. All of it uses the corrected crown model (1 µm snap).

## Poster figures

`python3 poster/make_figs.py` redraws the poster figures changed on 18 December from the files above (`poster/README.md`). The unchanged figures (wall shear maps, sensitivity forest plot, stent image) came from `poster/make_figs_17dec.py`.

## Rebuilding the deck and figures

Run from the repository root. The deck (`deck/DentiFlow_results_deck.pptx`, 24 slides) shows the section 4 medium LAD results (old platelet model) and the crown strength test; it does not yet include steps 1 and 2, Run A, Run B or the closeout.

```bash
(cd cfd && python3 run.py --geometry-only --only bare,F1_rounded,F2_faired,H1_hybrid,R2_big_round,H2_round_bigfillet,T2_long_taper)
python deck/make_figures.py                # optional --geometry-dir
python deck/make_strength_figures.py       # needs cfd/strength/runs/ from the strength section
python deck/build_deck.py                  # stops if any of its 16 headline checks fails
deck/export_pdf.sh                         # PowerPoint on a Mac, through osascript
```

`make_figures.py` reads `cad/original/stent fr.stl`, `cfd/geometry_out/*.stl`, `cfd/config/experiment.json`, `cfd/results/3_lad_waveform/new_designs_medium_lad/summary.csv` and `platelet_comparison_medium_lad/<design>/`. `build_deck.py` reads `new_designs_medium_lad/summary.csv` and `pairwise.csv`, `seeds_medium_lad/seeds_pairwise.csv`, the seed `summary.json` files, `cfd/results/4_structural/strength/summary.csv`, the LAD waveform CSV and `experiment.json`, and writes the deck and `deck/DentiFlow_deck_figure_data.xlsx`. `figures/mesh_cross_section.png` and `figures/mesh_flow_longitudinal.png` were rendered from the bare OpenFOAM case on its cloud machine and cannot be rebuilt from the repository.

## Summary table

| Experiment | Results folder | Summary script | Runtime | Cost |
|---|---|---|---|---|
| Solver check (Poiseuille) | `cfd/results/1_denticles_generic_waveform/coarse-steady/` | `run.py` (post.summarise) | 4 min | not recorded |
| Round 1 denticles, steady screen | `cfd/results/1_denticles_generic_waveform/coarse-steady/` | `run.py` | 5 to 8 min per design | not recorded |
| Round 1 denticles, platelets vs controls | `cfd/results/1_denticles_generic_waveform/platelet_comparison/` | `compare_platelets.py --stage summary` | CFD 58 to 118 min, platelets 40 to 90 min per design | not recorded |
| Faired struts, coarse and medium check | `.../platelet_comparison/`, `cfd/results/2_mesh_check_generic_waveform/` | `compare_platelets.py --stage summary` | medium CFD 53 to 330 min, platelets 39 to 53 min per design | not recorded |
| LAD medium runs (superseded platelets) | `cfd/results/3_lad_waveform/medium-pulsatile_lad/`, `platelet_comparison_medium_lad/` | `compare_platelets.py --stage summary` | flow 65 to 168 min, seed 28 to 80 min | estimated $8 to $10 (4 designs) |
| 5-seed runs (superseded) | `cfd/results/3_lad_waveform/seeds_medium_lad/`, `new_designs_medium_lad/` | `tools/seeds_summary.py`, `tools/new_designs_summary.py` | about 1.5 h on 4 computers; R2/H2/T2 3.5 to 4 h on 3 | not recorded |
| T2 tracking fix | `cfd/results/3_lad_waveform/t2_tracking_check/` | none (printed by `tools/platelet_tracking_check.py`) | 7 to 11 min per check | not recorded |
| Step 1A fixed-model rerun | `cfd/results/3_lad_waveform/fixed_model_medium/` | `tools/fixed_model_summary.py` | flow 131 to 247 min, seeds 87 to 323 min | part of about $322 (steps 1 and 2) |
| Step 1C coarse vs medium | `cfd/results/3_lad_waveform/mesh_convergence/` | `tools/mesh_compare.py` | coarse flow 149 to 156 min, seeds 233 to 239 min | part of about $322; abandoned fine mesh about $30 |
| Run A three-grid GCI | `cfd/results/3_lad_waveform/mesh_convergence/` | `tools/gci.py` | 5.2 to 5.6 h per worker | not recorded |
| Extra seeds (18 Dec) | `cfd/results/3_lad_waveform/mesh_convergence/` | `tools/seed_ratio_ci.py`, `tools/gci.py` | 5.9 to 6.2 h per worker | about $58 |
| Step 1D sensitivity | `cfd/results/3_lad_waveform/sensitivity/` | `tools/sensitivity_summary.py` | flows 59 to 217 min, seeds 56 to 328 min | part of about $322 |
| Run B O3b_02 robustness | `.../sensitivity/`, `.../fixed_model_medium/O3b_02/` | `tools/sensitivity_summary.py` | 7.1 h on one worker | not recorded |
| TVW120_90 robustness (21 Dec) | `.../sensitivity/<variant>/R4_TVW120_90_*` | `tools/tvw_sens_summary.py` | 4.6 h on one worker | about $14.70 |
| Validation, Kolandaivelu | `cfd/results/5_validation/kolandaivelu2011/` | `validation/kolandaivelu.py summary` | flow 90 to 172 min, seeds about 65 min | part of about $322 |
| Validation, Karino and Goldsmith | `cfd/results/5_validation/karino_goldsmith1979/` | `validation/karino_goldsmith.py summary` | flow 34 min, tracking 167 to 173 min | part of about $322 |
| Strength crown test | `cfd/results/4_structural/strength/` | `strength/summarize.py` | about 25 min per design | not recorded |
| Crimp and expand | `cfd/results/4_structural/crimp_expand/` | `tools/build_tables.py crimp_expand` | 17 to 161 min per design | about $10 |
| Optimizer round 1 | `cfd/opt/results/round1/` | `opt/propose.py` (proposal); `tools/build_tables.py round1` (`full_summary.csv`) | screen about 12 min, full 3 to 4 h per shape | about $45 |
| Optimizer round 2 | `cfd/opt/results/round2/` | `tools/build_tables.py round2` | screen flow 4 to 52 min plus crown 4 to 53 min, crimp 21 to 79 min per shape | not recorded |
| Optimizer round 3 | `cfd/opt/results/round3/`, `.../fixed_model_medium/` | `opt/propose.py --round 3/3b`, `tools/fixed_model_summary.py`, `tools/build_tables.py round3` (README tables) | screen workers 70 to 96 min; full about 7.5 h on 2 workers | about $60 |
| Fatigue | `cfd/results/4_structural/fatigue/` | `strength/summarize_fatigue.py` | 25 to 35 min per run | part of about $322 |
| Whole ring with contact | `cfd/results/4_structural/ring_contact/` | `strength/summarize_ring.py` | about 40 to 45 min per design | part of about $322 |
| Ring mesh check | `cfd/results/4_structural/ring_mesh_check/` | `tools/build_tables.py ring_mesh_check` | 4.2 to 5.7 h per design | not recorded |
| O3b_02 tolerance | `cfd/opt/results/round3/tolerance/`, `cfd/results/4_structural/fatigue_tolerance/` | `strength/summarize_fatigue.py` (fatigue); `tools/build_tables.py tolerance` (`tolerance/summary.csv`) | screen 25 to 51 min, crimp 49 to 71 min, fatigue 73 to 95 min, O3t_s38 full 652 min | not recorded |
| Optimizer round 4 | `cfd/opt/results/round4/` (separate branch) | | | |
| Deck | `deck/` | `deck/build_deck.py` | not recorded | none |
