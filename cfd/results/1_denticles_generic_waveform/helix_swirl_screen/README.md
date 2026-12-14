# Helix-angle swirl screen (DIAGNOSTIC, steady flow, coarse mesh)

Do angled denticles (`config/helix_sweep.json`) make the blood swirl? Run on 2026-11-29.

> ⚠️ **Diagnostic only, not a pipeline result.** Docker Hub was unreachable from the machine used, so this ran on Ubuntu's OpenFOAM **v1912**, in which every function object crashes (see the main README). `swirl_screen_v1912.py` therefore:
> - runs `simpleFoam` with **no function objects**, so there is no WSS, pressure drop or mass-balance check
> - computes vorticity and Q from VTK gradients of U, which is less accurate than OpenFOAM's own
>
> Mesh, sides, inlet, blood model and solver settings are otherwise identical to `run.py`. Re-run properly with `python3 run.py --config config/helix_sweep.json --mode steady` on v2406.

Setup:
- steady mean flow (42.2 mL/min), Carreau blood, coarse mesh (10 µm at the stent)
- **cyclic sides**, with AMI `lowWeightCorrection 0.2`
- all designs converged in 459–464 iterations
- 25 µm denticles, trimmed to the strut

| Design | Net near-wall swirl velocity (% of bulk) | Sideways velocity, any direction (% of bulk) | Swirl coherence | Swirl number, 1–4 mm downstream | Helicity h2 (m/s²) | Helicity h4 | Near-wall vortex volume (mm³) |
|---|---|---|---|---|---|---|---|
| bare_cyclic | 0.0008 | 0.65 | 0.001 | 0.9e-5 | 0.080 | 0.02 | 0.148 |
| H00_axial (0°) | 0.0026 | 0.69 | 0.004 | 1.6e-5 | 0.093 | 0.02 | 0.142 |
| H15_helix | 0.016 | 0.69 | 0.023 | 2.9e-5 | 0.093 | 0.02 | 0.141 |
| H30_helix | 0.029 | 0.70 | 0.042 | 4.0e-5 | 0.092 | 0.05 | 0.138 |
| H45_helix | 0.037 | 0.70 | 0.053 | 4.2e-5 | 0.092 | 0.07 | 0.137 |

## What this shows

1. **The angle does bias the flow, and the effect grows steadily with angle.**
   - Net near-wall swirl rises from 0.0026% to 0.037% of bulk velocity between 0° and 45°.
   - At 45° that is about 50× the bare-stent noise floor, so it is real and not numerical noise.
2. **It is far too small to matter.**
   - 0.037% of the 89 mm/s bulk velocity is about **33 µm/s**.
   - The lumen swirl number is about 4×10⁻⁵. Helical flow in arteries and spiral-flow grafts has swirl numbers of order 0.1, roughly 2,500× larger.
   - Even at 45°, only 5% of the sideways motion near the wall turns one way (coherence 0.05). The rest is the local, cancelling flow around the zig-zag struts, and the texture does not change that (0.65–0.70% for every design).
3. **The texture does not add microvortices.**
   - Near-wall vortex volume (Q-criterion) is slightly *lower* with denticles (0.137–0.142 vs 0.148 mm³), and falls a little further with angle.
   - Helicity intensity h2 rises by about 17% with any texture. Angle hardly changes it, and only shifts the balance toward one handedness (h4 goes from 0.02 to 0.07).
4. **This matches the Stokes-flow estimate.** At the denticle scale the Reynolds number is about 0.1. A 25 µm texture in a 3.2 mm vessel can only nudge the flow at the wall, and the nudge scales with texture depth over vessel radius (≈ 1.6%).

**Conclusion:** a helical denticle texture is not a usable way to create swirl or microvortices in a coronary stent. Taller denticles would strengthen the swirl, but they cost wall shear stress roughly in proportion to their height (see `results/platelet_comparison`). This is a negative result with a clear mechanism, which is reportable.

**Not checked here:**
- pulsatile flow
- mesh independence
- wall shear stress for these designs, which needs function objects
