# DentiFlow: coronary stent strut shape, blood flow and platelet adhesion

DentiFlow is Sanhita Tummala's science-fair project. It uses computer simulation to ask whether changing the cross-section of a coronary stent's struts can reduce slow flow and platelet adhesion next to the artery wall without making the stent weaker or harder to crimp onto a balloon. It started from shark-skin (dermal denticle) textures, found that textures made flow worse, and moved to reshaping the strut itself.

The model is a 3.2 mm bare-metal-style stent (`cad/original/stent fr.stl`, 100 µm square struts, 16 rings) in left anterior descending (LAD) coronary artery flow.

## Repository layout

| Path | Contents |
|---|---|
| `cad/original/` | Input CAD. `stent fr.stl` is the stent every simulation uses. |
| `cad/denticle_sector/`, `cad/faired_struts/` | Sanhita's denticle sector and exported faired-strut stents (F1, F2) |
| `cfd/run.py`, `cfd/pipeline/` | Geometry, meshing (OpenFOAM snappyHexMesh), pulsatile flow (pimpleFoam), flow metrics |
| `cfd/seeds.py`, `cfd/compare_platelets.py`, `cfd/pipeline/platelets.py` | Lagrangian platelet adhesion model and its multi-seed runs |
| `cfd/strength/` | CalculiX structural tests: crown strength, crimp and expand, fatigue, whole ring with contact |
| `cfd/opt/` | Bayesian design optimizer (rounds 1 to 3) and its results in `cfd/opt/results/round*/` |
| `cfd/validation/` | Checks against Kolandaivelu et al. 2011 and Karino and Goldsmith 1979 |
| `cfd/tools/` | Summary tables, mesh-convergence (GCI) code, cloud worker scripts and job lists |
| `cfd/config/` | `experiment.json` (every design, mesh window, inlet and blood settings) and the LAD waveform |
| `cfd/results/` | Results, one folder per study, each with a README (method, numbers, caveats) |
| `deck/` | Results slide deck and the scripts that build its figures |
| `docs/` | `REPRODUCING.md` (per-experiment guide), `PROJECT_CONTEXT.md` (full history, decisions, costs), `RESULTS_STEPS_1_2.md`, `PROJECT_SUMMARY.md` (research plan review), `science_fair/` (plan documents) |

Results folders:

| Folder | Study |
|---|---|
| `cfd/results/1_denticles_generic_waveform/` | Denticle textures and height-matched controls (coarse mesh, generic waveform; superseded platelet model) |
| `cfd/results/2_mesh_check_generic_waveform/` | Faired struts, coarse vs medium mesh (superseded platelet model) |
| `cfd/results/3_lad_waveform/` | Main flow and platelet results with the LAD waveform: `fixed_model_medium/` (current platelet model), `mesh_convergence/` (three-grid GCI and the extra seeds), `sensitivity/` (including the O3b_02 robustness run), `s12_flow_cases/` (flow metrics per case) |
| `cfd/results/4_structural/` | Crown strength, crimp and expand, fatigue, whole ring with contact, ring mesh check |
| `cfd/results/5_validation/` | Validation against published experiments |
| `cfd/opt/results/round1/` to `round3/` | Optimizer rounds; `round3/` holds the recommended design O3b_02 and its tolerance study. A later round goes in `round4/`. |

## Methods in brief

* Flow: OpenFOAM v2406 (Docker image `opencfd/openfoam-default:2406`), 120 degree two-ring sector with symmetry sides, rigid wall, Carreau blood (Cho and Kensey 1991), laminar pulsatile flow with the LAD waveform of Chiastra et al. 2013 (Case A, mean 42.2 mL/min), two cycles, metrics from the second. Mesh presets: coarse 10 µm, medium 7.5 µm and fine5 5 µm cells at the stent.
* Platelets: one-way-coupled Lagrangian particles with Sorensen et al. 1999 kinetics (shear-enhanced diffusion, first-order adhesion, activation and aggregation), 1.8 s simulated, several random seeds per design. Only design-vs-bare ratios are reported; absolute counts are not mesh-converged.
* Structure: CalculiX 2.21 with large deformation and plasticity on L605 cobalt-chromium; crown unit and whole 18-arm ring; crimp to 1.1 mm, expand, recoil, 10% crush, fatigue (Goodman).
* Optimizer: multi-objective Bayesian optimization (BoTorch, qLogNEHVI) over shoulder radius, base fillet, side taper and strut width, with crush, metal and crimp constraints.

Every setting, command and software version is in `docs/REPRODUCING.md`.

## Key results

Platelet and flow numbers below use the corrected platelet model (fixes of 7 and 14 December 2026). Earlier numbers in old documents, such as "faired struts cut adhesion 38 to 47%", are superseded.

* Denticle textures made wall flow worse than the plain stent in every variant, so the project moved to strut shape.
* Platelets adhered vs bare, medium mesh: R2 (rounded shoulders) -21.8%, F2 -20.3%, O1_17 -16.4%, O3b_02 -16.3%, H2 -14.5%, F1 -11.8%, H1 -5.8% (10 seeds for bare, R2 and O3b_02; 5 for the others).
* Mesh convergence, platelets vs bare on coarse / medium / fine5 (10, 10 and 15 seeds): R2 -18.0 / -21.8 / -17.4%, no trend with mesh; O3b_02 -17.7 / -16.3 / -12.2% (95% CI on fine5 -14.6 to -9.8%), a real narrowing (p = 0.0007) that has not levelled off. Slow-flow area vs bare on fine5: R2 -18.9% (larger than the mesh uncertainty) and O3b_02 -20.7% (steady across meshes, but its formal mesh uncertainty is not robust). Pressure drop is mesh-converged; the 5 to 7% wall-shear gain is within the mesh uncertainty.
* R2 beats bare by 17.5 to 23.6% under every sensitivity change (hyperemia, Newtonian blood, strut embedding, kinetic constants, activation radius, Ito drift). O3b_02 keeps an 11.7 to 19.1% advantage in every check run on it.
* R2 loses 21% of bare's crush resistance. The recommended design O3b_02 (R2 widened to 115.4 µm, 48.6 µm shoulders, no taper, +5.8% metal) restores it: crown crush 97.0 kPa vs bare 92.7, whole-ring crush 6 to 8% above bare (40 and 60 µm ring meshes), crimps to 1.1 mm without contact, fatigue safety factor about 0.9 like bare. It holds bare's limits only within about ±2.5 µm of strut width and ±5 µm of shoulder radius.
* Designs with base fillets (H1, H2, round-1 shapes) win on flow but collide when crimped.

These are simulation results with a simplified platelet model; no lab tests have been run.

## Reproducing

Start with `docs/REPRODUCING.md`. Short version, with Docker running:

```bash
git clone https://github.com/adityatummala5/sanhita-s-science-fair-project.git
cd sanhita-s-science-fair-project/cfd
python3 -m venv ../.venv && ../.venv/bin/pip install -r requirements-lock.txt
../.venv/bin/python run.py --list
../.venv/bin/python run.py --preset medium --mode pulsatile --only bare --np 8 --cycles 2 --snapshots 20 --keep-snapshots
../.venv/bin/python seeds.py --design bare --seeds 1-3 --jobs 3 --threads 2 --weight 8 --no-media --out-root /tmp/bare_seeds
```

Raw OpenFOAM fields are not committed. The regenerated coarse, medium and fine5 cases for bare, R2 and O3b_02 (18 December 2026) are kept compressed in the Blob volume `dentiflow-flows-1218`.

## License and citation

No license has been chosen yet, so default copyright applies until the owners add one. To cite this work, use `CITATION.cff`.
