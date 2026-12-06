# DentiFlow: stent strut shapes and blood flow

Sanhita Tummala's science-fair project. It tests whether the cross-section shape of a coronary stent's struts changes blood flow next to the artery wall, platelet sticking, and the strength of the stent, using computer simulations. `PROJECT_SUMMARY.md` describes the research plan.

## Where things are

| Folder | What is in it |
|---|---|
| `docs/science_fair/` | Research plan and notes (`rp2027_.docx`, `2027_proj.docx`, `sf27.docx`) |
| `cad/original/` | The original stent CAD files (`stent fr.stl` is the stent every simulation uses) |
| `cad/denticle_sector/` | Sanhita's shark-denticle sector, cut down for the flow model |
| `cad/faired_struts/` | Exported smoothed-strut stents (F1, F2) for CAD software |
| `cfd/` | Simulation code: `run.py` (meshing and blood flow), `compare_platelets.py` and `seeds.py` (platelet runs), `pipeline/` (geometry, meshing, platelet model), `config/experiment.json` (every design and the flow settings) |
| `cfd/strength/` | Structural tests of one stent crown: `crown_fea.py` (crimp, expand, release, crush) and `crimp_expand.py` (crimp onto a balloon and expand), with per-run summaries in `runs/` |
| `cfd/opt/` | The design optimizer: shape parameters, cloud evaluator, Bayesian batch selection, and round 1 results in `results/round1/` |
| `cfd/tools/` | Scripts that rebuild the summary tables (`seeds_summary.py`, `new_designs_summary.py`) and export CAD (`export_faired_stl.py`) |
| `cfd/results/` | Results, one folder per study (below) |
| `deck/` | The results slide deck (PowerPoint and PDF) and the scripts that build it |
| `archive/` | Superseded material, kept for the record |

## Results by study

| Folder | Study |
|---|---|
| `cfd/results/1_denticles_generic_waveform/` | Round 1: shark-denticle textures, coarse mesh, generic heartbeat waveform |
| `cfd/results/2_mesh_check_generic_waveform/` | Medium-mesh check of the smoothed struts, generic waveform |
| `cfd/results/3_lad_waveform/` | Main results: medium mesh, the real coronary (LAD) waveform, all seven strut shapes with five platelet runs each (`new_designs_medium_lad/` has the summary tables) |
| `cfd/results/4_structural/` | Crown strength test (`strength/`) and crimp-and-expand test (`crimp_expand/`) |
| `cfd/opt/results/round1/` | Optimizer round 1: screen, chosen batch and full runs |

Each results folder has its own README with the method, numbers and caveats. New pipeline runs write into `cfd/results/3_lad_waveform/` (flow and platelets) and `cfd/results/4_structural/` (strength); the folder paths live in `cfd/pipeline/paths.py`.

## Running

See `cfd/README.md` for installing OpenFOAM and running the flow pipeline, `cfd/results/4_structural/strength/README.md` for the strength test, and `deck/README.md` for rebuilding the deck. Cloud computers that run optimizer work should check out the whole branch (`git fetch origin <branch> && git checkout -f FETCH_HEAD`), not only `cfd/`, because the stent CAD file lives in `cad/original/`.

## Archive

`archive/cfd_scripts/preliminary.py` and `archive/results/preliminary/` are the first bare-stent check (Newtonian against Carreau blood, generic waveform), replaced by the later platelet comparisons. The script still runs from `cfd/`.
