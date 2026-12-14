# DentiFlow CFD pipeline

This pipeline is an automated, reproducible workflow that takes the stent CAD files in this repo through four steps:

1. **Clean, watertight stent geometry**: the bare stent, Sanhita's denticle sector, and parametric denticle variants.
2. **High-quality volume meshes**, built with OpenFOAM `snappyHexMesh` and checked with `checkMesh`.
3. **Blood-flow simulations**, run with **OpenFOAM** (open source, the standard in academic cardiovascular CFD):
   - non-Newtonian Carreau blood
   - parabolic inlet profile
   - steady flow, or a pulsatile LAD coronary waveform
4. **Hemodynamic metrics**: TAWSS, OSI, RRT, low-WSS area, recirculation volume and pressure drop. These are written to one CSV with comparison plots.

```
config/experiment.json ──► geometry.py ──► snappyHexMesh ──► simpleFoam / pimpleFoam ──► post.py ──► results/
 (design matrix)            (STL repair,     (mesh + quality    (Carreau blood,             (TAWSS, OSI, RRT,
                             denticles)       check)             LAD inflow)                 maps, CSV)
```

---

## 1. Install (one time)

**Python 3.10+** and the Python packages:

```bash
pip install -r requirements.txt
```

**OpenFOAM.** Use Docker. This works the same on Mac, Windows and Linux:

1. Install Docker Desktop (https://www.docker.com/products/docker-desktop/) and start it.
2. That's it. The first run downloads the official `opencfd/openfoam-default:2406` image (about 500 MB).

A native OpenFOAM install (openfoam.com **v2206 or newer**) also works. Pass `--backend native` and set `FOAM_BASHRC=/path/to/openfoam/etc/bashrc` if it isn't in the default location.

> ⚠️ Do **not** use Ubuntu's `apt install openfoam` package (v1912). Every function object crashes in that build ("error in IOstream sha1"), so no wall shear stress can be computed.

---

## 2. Run

All commands are run from this `cfd/` folder.

List the designs in the experiment:

```bash
python3 run.py --list
```

Build only the cleaned stent STL files (takes seconds). They are written to `geometry_out/`:

```bash
python3 run.py --geometry-only
```

1. Check that the solver is correct against the exact Poiseuille solution:

```bash
python3 run.py --mode steady --preset coarse --only validation_poiseuille
```

2. Quick screen of all designs: steady mean flow, coarse mesh. About 6–15 min per design on 4 cores:

```bash
python3 run.py --mode steady --preset coarse
```

3. Mesh-independence check on the control and one textured design:

```bash
python3 run.py --mode steady --preset medium --only bare,D1_baseline
```

```bash
python3 run.py --mode steady --preset fine --only bare,D1_baseline
```

4. Final experiment: pulsatile flow on the chosen mesh preset. This takes hours per design:

```bash
python3 run.py --mode pulsatile --preset medium --np 8
```

5. Preliminary bare-stent check (Newtonian vs Carreau flow, plus platelet adhesion). This early script is archived: run `python3 ../archive/cfd_scripts/preliminary.py` from `cfd/`; its results are in `../archive/results/preliminary/`:

```bash
python3 ../archive/cfd_scripts/preliminary.py
```

6. Platelet comparison: denticle stents vs bare stents with the same strut thickness, plus two faired (streamlined) struts vs the bare stent. This writes GIFs and data to `results/1_denticles_generic_waveform/platelet_comparison/`; see the README there. It takes about 8 h of CFD on 3 cores plus ~1 h of platelets per design on 1 core. The two overlap if you run `--stage cfd` and `--stage platelets --wait` side by side. `--stage summary` rebuilds only the tables and GIFs:

```bash
python3 compare_platelets.py
```

Useful options:

| Option | Meaning |
|---|---|
| `--only a,b` | Run only these designs |
| `--np N` | Number of CPU cores |
| `--skip-existing` | Resume a batch without redoing finished designs |
| `--cycles N` | Number of cardiac cycles (default 2; metrics are averaged over the last one) |

**Outputs**

| Path | Content |
|---|---|
| `geometry_out/<design>.stl` + `.json` | Cleaned, watertight stent sector (mm) and its stats (denticle count, protrusion height…) |
| `runs/<preset>-<mode>/<design>/` | The full OpenFOAM case: mesh, logs (`log.*`), fields. Open `case.foam` in ParaView to visualise. |
| `runs/.../<design>/mesh.json` | Cell count and `checkMesh` quality summary |
| `results/3_lad_waveform/<preset>-<mode>_lad/metrics.csv` | **One row per design**: every metric below |
| `results/3_lad_waveform/<preset>-<mode>_lad/comparison.png` | Bar charts of the key metrics vs. the bare control |
| `results/3_lad_waveform/<preset>-<mode>_lad/wss_maps_<design>.png` | Unrolled maps of (TA)WSS on the artery wall and stent, plus OSI for pulsatile runs |

`runs/` is in `.gitignore`. The cases are large and can be fully regenerated from the config.

---

## 3. What is simulated

### Geometry
- **Stent:** `cad/original/stent fr.stl` (Ø3.2 mm, 100 µm struts, 16 rings). The repo's STL files are inside-out and made of 64 overlapping bodies. The pipeline flips and unions them into one valid solid.
- **Simulated region:** a **120° sector, 2 rings long** (x = 1.253–3.760 mm). This is exactly the window of Sanhita's `stent_denticle_CFD_sector.stl`, so every design is compared on identical strut geometry.
  - I checked her sector: its struts match `stent fr.stl` to 0.00 µm.
  - Cleaning her file removed one floating denticle fragment that had been cut off at the sector edge, plus two degenerate slivers.
- **Artery:** a rigid tube, R = 1.59 mm. The struts (r = 1.50–1.60 mm) sit 10 µm into the wall and protrude 90 µm into the lumen. There is 1 mm of artery upstream and 6 mm downstream so the inlet and outlet do not affect the stent region.
- **Sector sides:** symmetry planes.

### Denticle designs (the independent variable)

Each parametric denticle is a shield-shaped crown with longitudinal riblets. The defaults are measured from Sanhita's CAD:

| Property | Default |
|---|---|
| Footprint | 100 µm × 70 µm |
| Height | 43 µm |
| Spacing along the strut centreline | 85 µm |
| Riblets | 3 |

Denticles are placed on the luminal face of every strut and fused to it with an exact boolean union. To add a design, add an entry to `config/experiment.json`. All parameters are listed in `DenticleParams` in `pipeline/geometry.py`:

| Parameter | Meaning |
|---|---|
| `length_um`, `width_um`, `height_um` | Crown size |
| `spacing_um` | Centre-to-centre spacing along the strut |
| `n_ridges`, `ridge_depth` | Riblet count, and groove depth as a fraction of height (0 = smooth) |
| `orientation` | `strut` (along strut), `flow` (along vessel axis), `reverse` (pointing upstream) or `helix` (every denticle at `helix_deg` to the vessel axis, same sense everywhere) |
| `helix_deg` | Helix angle for `orientation: helix` (0 = axial) |
| `trim_to_strut` | Cut each denticle to the strut's footprint, so rotated denticles don't overhang the strut edge (an overhang is an undercut) |
| `periodic` | Make the texture continue across the sector's side planes. Needed with cyclic sides |

The default experiment is **one-factor-at-a-time** around the baseline denticle:

| Design | What changes | Role |
|---|---|---|
| `validation_poiseuille` | No stent, Newtonian blood | Proves the solver gives the exact answer |
| `bare` | Untextured stent | **Control** |
| `bare_thick124` / `bare_thick143` | Bare stent with 124 / 143 µm struts (100 µm + denticle height) | **Height-matched controls** for D3 and for Sanhita's sector / D4 |
| `student_sector` | Sanhita's own denticle CAD | Her design |
| `D1_baseline` | Parametric, matched to hers | Baseline for the sweep |
| `D2_tall` / `D3_short` | Height 65 / 25 µm | Effect of height |
| `D4_dense` / `D5_sparse` | Spacing 65 / 150 µm | Effect of density |
| `D6_smooth` | No riblets | Effect of riblets |
| `D7_flow_aligned` / `D8_reversed` | Axis-aligned / upstream-pointing | Effect of orientation |
| `F1_rounded` / `F2_faired` | Faired strut: 25 µm-rounded edges / full cosine taper to the wall | Effect of strut cross-section **shape** (same footprint and peak height as `bare`) |

### Faired struts

Design type `faired` reshapes the bare strut instead of adding to it. Each vertex is moved radially within its own strut column, so the abluminal face and the footprint stay fixed. The local thickness becomes a function of the in-plane distance to the strut edge, and the 100 µm thickness at the centreline is kept. Parameters are in `FairingParams` in `pipeline/geometry.py`:

| Parameter | Meaning |
|---|---|
| `style` | `round` (rounded luminal edges) or `taper` (cosine taper from edge to centreline) |
| `radius_um` | Edge radius, for `round` |
| `taper_um`, `edge_thickness_um` | Taper length, and the strut thickness at its edge (below 10 µm = below the artery wall, so no step), for `taper` |

### Blood and flow (held constant)

| | Value | Source |
|---|---|---|
| Density | 1060 kg/m³ | Sanhita's notes |
| Viscosity | Carreau: μ₀ = 0.056 Pa·s, μ∞ = 0.00345 Pa·s, λ = 3.313 s, n = 0.3568 | Cho & Kensey 1991 (standard blood values) |
| Inlet | Parabolic profile | Sanhita's notes |
| Mean / peak flow | 42.2 / 79.1 mL/min (Case A) | Sanhita's notes |
| Period | 0.9 s (100 × 0.009 s) | Sanhita's notes |
| Steady mode | Mean flow (set `"steady_flow": "peak"` for peak flow) | |
| Outlet | p = 0 | |
| Walls | Rigid, no-slip | |
| Flow regime | Laminar | |

> ⚠️ **Replace the waveform before final runs.** `config/waveform_LAD_approx.csv` is a *generic* coronary shape (low systolic flow, early-diastolic peak). Its mean and peak are scaled to Case A, but its shape is not the paper's. To fix it:
> 1. Digitise the LAD waveform from the source paper with WebPlotDigitizer.
> 2. Save it as a CSV with the columns `time_s,flow_mL_min` and point `inlet.waveform_csv` at it.
>
> The pipeline rescales it to the period, mean and peak in the config.

### Metrics (dependent variables)

All metrics are computed on the artery wall under the stent (`wall_stented_*`), on the wall in the 1 mm downstream of it (`wall_wake_*`), and on the stent surface (`stent_*`):

| Metric | Definition | Better when |
|---|---|---|
| TAWSS (Pa) | Time-averaged \|wall shear stress\| | Higher |
| Low-WSS area (%) | Area with TAWSS < 0.4 Pa (Malek et al., JAMA 1999) | Lower |
| OSI | ½(1 − \|mean τ\| / TAWSS): how much the shear direction flips (0 to 0.5) | Lower |
| High-OSI area (%) | Area with OSI > 0.1 | Lower |
| RRT (1/Pa) | 1 / ((1 − 2·OSI)·TAWSS): relative residence time near the wall | Lower |
| Recirculation volume (mm³) | Fluid with reversed time-mean axial velocity, from the stent start to 1 mm past its end | Lower |
| Pressure drop (Pa) | Inlet minus outlet | Lower |

Steady mode gives only WSS-based metrics, with OSI = 0. OSI and RRT need the pulsatile mode.

**Flow-structure metrics (swirl, helicity, vortices).** These are computed for every run from the `vorticity` and `Q` fields that OpenFOAM now writes. They answer two different questions: is there a *lumen-wide swirl*, and are there *local vortices near the wall*?

| Metric | Definition | What it tells you |
|---|---|---|
| `swirl_number_{stented,wake,downstream}` | S = Σ uₓ·u_θ·r dV / (R·Σ uₓ² dV), over the stent, the 1 mm after it, and 1–4 mm after it | Size of a coherent swirl, and whether it persists downstream. Its sign gives the handedness |
| `nearwall_utheta_net_ratio` | Signed mean circumferential velocity within 200 µm of the wall, divided by the bulk velocity | Net swirl at the wall |
| `nearwall_utheta_abs_ratio` | The same with \|u_θ\| | Any sideways motion, including local back-and-forth cells |
| `swirl_coherence` | net / abs | 1 = everything turns one way (helical flow); 0 = only local cells that cancel |
| `helicity_h1`, `h2` (m/s²) | Mean H and mean \|H\|, where H = **u**·**ω**, over the stent and the 1 mm after it | h2 = how much helical motion there is in total |
| `helicity_h3`, `h4` | h1/h2 and \|h1\|/h2 (Morbiducci et al. 2011) | h4 → 1 when one rotation direction dominates |
| `LNH_abs_mean` | Mean \|**u**·**ω**\| / (\|**u**\|·\|**ω**\|) | How well velocity and vorticity line up (0 to 1) |
| `vortex_volume_nearwall_{mean,max}_mm3` | Volume within 200 µm of the wall where Q > (U_bulk/R)² | Near-wall vortex cores (the "microvortices") |

- Swirl and near-wall u_θ use the time-mean flow (`UMean`) in pulsatile runs.
- Helicity and vortex volume are averaged over the snapshots of the last cycle. Run with `--keep-snapshots` for a true cycle average; otherwise only the final snapshot is used. `structure_snapshots` records how many were used.
- **Swirl can only form with cyclic sides.** A symmetry plane forces u_θ = 0 on the sector's sides, so in symmetry-sided runs the swirl metrics are suppressed by construction. Helicity and vortex volume are still meaningful there.
- Vortex volume is a relative, threshold-based measure (Q* > 1). Compare it between designs; don't read it as an absolute size.

### Helix-angle sweep (`config/helix_sweep.json`)

This sweep tests whether denticles all angled the same way around the vessel can drive a swirl. It inherits everything from `experiment.json` (`"base"`), and changes three things:
- **Cyclic sides.** The two side planes become a rotationally periodic `cyclicAMI` pair, made with `createPatch` after meshing. This is exact because `stent fr.stl` repeats every 120° (checked: rotating it by 120° maps it onto itself within 0.0001 µm).
- **The designs.** A bare control with cyclic sides (`bare_cyclic`), plus 25 µm denticles (D3_short's height) at 0°, 15°, 30° and 45° to the axis. Every denticle is trimmed to the strut and periodic across the seam.
- **The results folder.** Results go to `results/<preset>-<mode>-helix/`, so they don't overwrite the main runs.

Steady screen, then pulsatile with snapshots for the helicity cycle average:

```bash
python3 run.py --config config/helix_sweep.json --mode steady --preset coarse
```

```bash
python3 run.py --config config/helix_sweep.json --mode pulsatile --preset coarse --keep-snapshots
```

Two checks:
- `H00_axial` vs `bare_cyclic` isolates what the texture does without any angle.
- `bare_cyclic` vs `bare` in `results/coarse-steady/` isolates the side boundary condition.

**First result (diagnostic steady screen, `results/1_denticles_generic_waveform/helix_swirl_screen/`):**
- The helix angle produces a real swirl that grows steadily with angle, but it is negligible: about 0.04% of bulk velocity at the wall at 45°, and a swirl number of about 4×10⁻⁵.
- The texture does not increase near-wall vortex volume.
- That run used a v1912 workaround without WSS. See its README for the caveats.

---

### Platelet model (`pipeline/platelets.py`, run by `compare_platelets.py` and `seeds.py`)

Platelets are tracked as particles in the computed (pulsatile Carreau) blood flow. The model is one-way coupled: the flow moves the platelets, but platelets don't change the flow. Kinetics follow the continuum platelet-deposition model of **Sorensen et al. 1999** (*Ann Biomed Eng* 27:436–448), converted to particle form. The same Lagrangian approach was used by Longest & Kleinstreuer 2003 (*J Biomech* 36:421).

| Piece | Model | Values |
|---|---|---|
| Transport | dx = u dt + √(2D dt)·ξ | u from the CFD |
| Diffusivity | Shear-enhanced by red-cell collisions: D = D_B + 0.15·a²·Hct·(1−Hct)^0.8·γ̇ (Zydney & Colton 1988) | D_B = 1.58e-13 m²/s, a = 4.2 µm, Hct = 0.40 |
| Platelets | Concentration and size | 250,000 /µL, 3 µm diameter |
| Adhesion to struts | First-order surface reaction J = k·C. For a particle in the reaction layer δ, the chance per step is 1 − exp(−k·dt/δ) | k_rs = 3.7e-6 m/s (resting), k_as = 4.6e-5 m/s (activated), δ = 3 µm |
| Activation | A free platelet that passes within 10 µm of a deposited platelet becomes activated. This is a **simplified** stand-in for Sorensen's ADP/TxA2 agonist transport. | |
| Aggregation | An activated platelet touching a deposited one binds with k_aa | k_aa = 4.6e-5 m/s |
| Surfaces | Stent struts are reactive. The artery wall is intact endothelium and non-adhesive; set `artery_wall_reactive` to change this. | |
| Parcels | Each particle represents N real platelets (printed in the output), so the true platelet flux is simulated | |

Rate constants were measured on collagen. Treat them as an upper bound for a metal or polymer stent, and check them against Sorensen's Table 1 before quoting them.

**Not modelled:**
- red cells (beyond near-wall seeding)
- agonist concentration fields
- detachment and embolisation
- thrombus feedback on the flow
- shear-induced activation

The simulated time is ~2 s, which shows the *initial* adhesion pattern. Real thrombus growth takes minutes.

## 4. Mesh presets and cost

The cell size at the stent sets how many cells resolve a 43 µm denticle:

| Preset | Background cell | Cell at artery wall | Cell at stent | Cells across a 43 µm denticle | Typical cells |
|---|---|---|---|---|---|
| coarse | 80 µm | 40 µm | 10 µm | ~4 | 0.35 M (bare) |
| medium | 60 µm | 30 µm | 7.5 µm | ~6 | ~1 M (estimate, not yet run) |
| fine | 50 µm | 12.5 µm | 3.1 µm | ~14 | several M (estimate, not yet run) |

Measured on a 4-core cloud machine, coarse bare stent:
- snappyHexMesh: 83 s
- steady solve: 4 min (converged in 568 iterations)

Pulsatile, coarse preset: about 1,640 time steps per cardiac cycle (Δt ≈ 0.55 ms at Courant number 1), or **~22 min per cycle**. That is ~45 min per design for the default 2 cycles. Finer meshes cost much more: expect hours per design on a laptop. A university or lab workstation is a better fit for the final runs.

**Mesh-independence:** run `bare` and `D1_baseline` at coarse, medium and fine. Use the coarsest preset whose key metrics change by less than ~5% at the next finer level. Report this in the project; judges will ask.

---

## 5. Results so far: coarse mesh, steady mean flow (PRELIMINARY)

Run on 2026-11-07 with `python3 run.py --mode steady --preset coarse`. The full table is in `results/1_denticles_generic_waveform/coarse-steady/metrics.csv`, with figures alongside it.

**Validation:** in the empty vessel with Newtonian blood, the simulated wall shear stress was 0.760 Pa against 0.780 Pa exact (**−2.5%**). The pressure drop was 9.13 Pa against 9.32 Pa (**−2.0%**).

**Mesh quality:** `checkMesh` flags 10–15 of ~1 M faces as highly skewed (max 15.8, against its warning level of 4). This happens in the **bare** control too, so the denticles do not cause it. Every other check passes. All runs converged and conserve mass to within 1e-6 %.

Values are on the artery wall under the stent unless noted. % = change vs. the bare control.

| Design | Wall TAWSS (Pa) | Wall area < 0.4 Pa | Wall RRT (1/Pa) | Stent area < 0.4 Pa |
|---|---|---|---|---|
| **bare (control)** | 0.601 | 23.6 % | 3.93 | 39.9 % |
| student_sector | 0.564 (−6%) | 27.5 % (+17%) | 5.41 (+38%) | 46.9 % (+18%) |
| D1_baseline | 0.567 (−6%) | 27.2 % (+16%) | 5.46 (+39%) | 40.8 % (+2%) |
| D2_tall (65 µm) | 0.541 (−10%) | 29.9 % (+27%) | 6.65 (+69%) | 43.7 % (+10%) |
| D3_short (25 µm) | 0.585 (−3%) | 25.1 % (+7%) | 4.65 (+18%) | 39.1 % (−2%) |
| D4_dense | 0.564 (−6%) | 27.6 % (+17%) | 5.53 (+41%) | 39.8 % (0%) |
| D5_sparse | 0.578 (−4%) | 26.0 % (+10%) | 4.83 (+23%) | 39.4 % (−1%) |
| D6_smooth | 0.562 (−6%) | 27.7 % (+18%) | 5.80 (+48%) | 42.4 % (+6%) |
| D7_flow_aligned | 0.566 (−6%) | 27.4 % (+16%) | 5.46 (+39%) | 40.3 % (+1%) |
| D8_reversed | 0.567 (−6%) | 27.3 % (+16%) | 5.44 (+38%) | 40.8 % (+2%) |

**What this says so far:**
- **Every denticle design makes the flow worse than the bare stent at this stage.** The artery wall under the stent has lower WSS and a larger low-WSS area.
- **Height is the dominant variable.** The design ranking follows denticle height: tall is worst, short is closest to bare. Sparser denticles are also closer to bare.
  - This matches the clinical literature, where thicker struts give worse hemodynamics and more restenosis. Adding denticles *on top* of a 90 µm strut makes the strut effectively 25–65 µm taller.
- **Riblets help slightly.** D1 with riblets beats the smooth D6, particularly on the stent surface.
- **Orientation (D1, D7, D8) makes almost no difference** at this resolution.
- **Sanhita's design is about as good as D1 on the artery wall**, but it has more low-shear area on the stent itself. That is likely because of the deeper grooves in its crown shape.

**How far these results can be trusted:**
- The mesh is coarse (~4 cells across a denticle).
- The flow is steady, so there is no OSI.
- The waveform is still the approximate one.
- Do **not** report these as final. Next:
  1. Run the mesh-independence check.
  2. Run pulsatile flow with the digitised waveform.

**Suggested experiment fix.** As designed, "denticles" is confounded with "taller strut". Add a **height-matched control**: a bare stent with struts thickened by the denticle height. Also consider denticles that are **recessed** into the strut (same total height as bare). That separates the effect of the texture from the effect of extra height, and is the comparison that actually tests the hypothesis.

### Platelet comparison vs height-matched controls (pulsatile, coarse mesh, PRELIMINARY)

These runs, made on 2026-11-10, add the height-matched controls suggested above. The full results and caveats are in `results/1_denticles_generic_waveform/platelet_comparison/README.md`. In short:
- **Denticles beat a strut thickened by the same height** on every artery-wall metric: 14–17% less low-WSS area. They are still worse than the original 100 µm stent.
- **The parametric denticles (D3, D4) leave platelet adhesion statistically unchanged** compared with the 100 µm stent (±8%, within counting noise). They are 14–24% lower than their thick controls.
- **Sanhita's CAD denticles roughly double adhesion** compared with the 143 µm control (+91%), and give 2.7× the adhesion of the 100 µm stent. D4 has the same height and goes the other way, so the denticle *shape* matters. Her crowns have undercuts and steeper upstream faces, which the parametric ones lack.
- **Aggregation on her design is dominated by two runaway clusters.** Treat it as qualitative.
- **The next step is a medium-mesh repeat** of `student_sector`, `D4_dense` and `bare`, with several seeds.

## 6. Assumptions and limitations (state these in the write-up)

1. **2-ring, 120° sector with symmetry sides** (except the helix sweep). The real stent is periodic every 120°, so cyclic sides are exact. Symmetry planes are a common approximation, but they block any swirl around the vessel axis. They are fine for the axially aligned designs, and wrong for anything meant to make the flow rotate. The helix sweep therefore uses cyclic sides.
2. **Rigid, straight, healthy artery.** There is no wall motion, curvature, plaque, or stent expansion and deformation.
3. **Approximate inlet waveform** until the digitised one is added (see above).
4. **Carreau model:** blood is treated as a single-phase fluid. There are no red cells or platelets, so platelet adhesion itself is not simulated, only the flow conditions linked to it.
5. **Hemodynamic thresholds** (0.4 Pa, OSI 0.1) are literature conventions for "atheroprone/thrombogenic" flow, not exact biological cut-offs.
6. **Denticles are on the luminal strut face only**, and parametric denticles are idealised shapes.

---

## 7. File map

```
cfd/
├── run.py                    # orchestrator (CLI)
├── compare_platelets.py      # platelets: denticle stents vs height-matched bare -> results/1_denticles_generic_waveform/platelet_comparison/
├── render_designs.py         # design sheets of the denticle geometries -> results/1_denticles_generic_waveform/denticle_designs/
├── config/
│   ├── experiment.json       # design matrix + physics + flow settings
│   ├── helix_sweep.json      # helix-angle sweep (inherits experiment.json, cyclic sides)
│   └── waveform_LAD_approx.csv
├── pipeline/
│   ├── geometry.py           # STL repair, sector crop, denticle generator, lumen surface
│   ├── case.py               # OpenFOAM dictionaries (mesh, BCs, Carreau, solver, function objects)
│   ├── waveform.py           # inlet waveform loading/rescaling
│   ├── animate.py            # flow GIFs + per-snapshot data for pulsatile cases
│   ├── platelets.py          # Lagrangian platelet adhesion/aggregation model
│   ├── preview.py            # geometry_out/preview.png: denticle layout of every design
│   └── post.py               # TAWSS/OSI/RRT, recirculation, swirl/helicity/vortex metrics, maps, plots
├── geometry_out/             # cleaned stent STL files (generated)
├── runs/                     # OpenFOAM cases (generated, git-ignored)
└── results/                  # metrics.csv + figures (generated)
```
