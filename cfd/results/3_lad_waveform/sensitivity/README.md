# Sensitivity: does R2 still beat bare? (step 1D)

Run 14-15 December 2026 by Blobbert. Bare vs R2, with H2 added; medium mesh; 3 seeds per design and variant; parcel weight W = 8 and k_rs = 3.7e-5 m/s as in step 1A. The baseline rows are the step-1A results (bare and R2 10 seeds, H2 5). Full table: `summary.csv` (from `tools/sensitivity_summary.py`).

## Variants

* (a) Hyperemia: inlet flow x3 (mean 126.6, peak 237.3 mL/min), same waveform shape. Factor: Kern et al. 1996 measured coronary flow velocity reserve 2.80 ± 0.6 in angiographically normal arteries of chest-pain patients (3.1 ± 0.9 in heart-transplant recipients), with intracoronary adenosine and a Doppler guide wire. In a stented segment the diameter is fixed, so velocity reserve equals flow reserve; 3 is at the top of the normal range. The platelet time step stays 1e-4 s.
* (b) Newtonian blood, 3.45 mPa s (the Carreau model's high-shear limit), against Carreau.
* (c) Strut embedding 25 and 50 um (10 um in the standard geometry). The lumen radius stays 1.59 mm; every strut vertex moves radially outward by 15 or 40 um (`run.py embed_struts`), so the cross-section keeps its shape and protrusion falls from 90 to 75 and 50 um. Angles are kept, so arc widths grow by 1.0% and 2.6%.
* (d) Kinetics, on the 1A flow cases: all three adhesion constants (k_rs, k_as, k_aa) x0.5 and x2; k_rs at its pre-14-December value 3.7e-6 m/s; activation radius 5 and 20 um (10 um standard).
* (e) Ito drift: the random walk with shear-enhanced diffusivity D(x) needs a drift term grad D in an Ito scheme (dx = (u + grad D) dt + sqrt(2 D dt) N); the standard model leaves it out. `PlateletParams.ito_drift = True` adds it, with the shear-rate gradient fitted by least squares over the 12 nearest mesh points per snapshot.

## Results (adhered platelets, mean ± SD)

| Variant | bare | R2 | R2 vs bare (Welch p) | H2 vs bare (Welch p) |
|---|---|---|---|---|
| Baseline (1A) | 15,755 ± 409 | 12,318 ± 275 | -21.8% (< 0.001) | -14.5% (< 0.001) |
| (a) Hyperemia x3 | 35,840 ± 463 | 29,339 ± 96 | -18.1% (0.001) | -4.3% (0.06) |
| (b) Newtonian | 15,680 ± 213 | 12,051 ± 1,066 | -23.1% (0.02) | -14.6% (0.03) |
| (c) Embedding 25 um | 12,880 ± 416 | 10,131 ± 246 | -21.3% (0.002) | -8.2% (0.03) |
| (c) Embedding 50 um | 9,749 ± 44 | 8,043 ± 312 | -17.5% (0.01) | -13.6% (0.001) |
| (d) Rate constants x0.5 | 10,885 ± 169 | 8,349 ± 326 | -23.3% (0.001) | -15.9% (0.008) |
| (d) Rate constants x2 | 20,315 ± 594 | 16,443 ± 151 | -19.1% (0.005) | -15.4% (0.008) |
| (d) k_rs 3.7e-6 (old value) | 9,301 ± 420 | 5,707 ± 752 | -38.6% (0.005) | -38.0% (< 0.001) |
| (d) Activation radius 5 um | 15,827 ± 772 | 12,400 ± 342 | -21.7% (0.008) | -18.4% (0.01) |
| (d) Activation radius 20 um | 16,120 ± 304 | 12,896 ± 361 | -20.0% (< 0.001) | -16.4% (0.002) |
| (e) Ito drift | 16,427 ± 183 | 12,557 ± 144 | -23.6% (< 0.001) | not run |

* R2 beats bare under every change, by 17.5 to 23.6% with the corrected k_rs (p <= 0.02 with 3 seeds).
* The drift correction leaves the headline in place: bare +4.3%, R2 +1.9%, R2 vs bare -23.6% against -21.8% without it. It supports the step-1A conclusion that the fixed model gives the faired designs a 6 to 22% benefit, not the old 38 to 47%.
* The old k_rs alone brings R2 and H2 back to -38%, the size of the old headline. The k_rs slip, together with the 7 December tracking fix, accounts for most of the drop.
* H2's margin is smaller and less stable: 4% under hyperemia (not significant) and 8% at 25 um embedding.
* Flow: hyperemia raises wall TAWSS about 2.7 times (bare 0.64 to 1.71 Pa); Newtonian blood lowers it (bare 0.49 Pa) and enlarges slow-flow area (bare 4.18 against 3.37 mm2); deeper embedding shrinks slow-flow area (bare 2.54 and 1.71 mm2 at 25 and 50 um). Flow metrics per case are in `summary.csv` and `../s12_flow_cases/medium/`.

## Caveats

* Three seeds per arm; seed-to-seed spread is 1 to 9%.
* Hyperemia keeps the resting waveform shape scaled by 3; a real hyperemic waveform differs in shape.
* Embedding widens each strut's arc by up to 2.6%, a small confound.

## Reference

Kern MJ, Bach RG, Mechem CJ, Caracciolo EA, Aguirre FV, Miller LW, Donohue TJ. Variations in normal coronary vasodilatory reserve stratified by artery, gender, heart transplantation and coronary artery disease. J Am Coll Cardiol 1996;28(5):1154-60. https://pubmed.ncbi.nlm.nih.gov/8890809/ (abstract read 14 December 2026).
