# Seed check: 5 random seeds per design (medium mesh, real LAD waveform)

The platelet model is random: where platelets enter, their diffusion steps, and adhesion are all random draws. The single-seed results in `../platelet_comparison_medium_lad/` quoted a counting-noise z-score. This folder measures the real run-to-run spread instead.

**How it was run**
- Each design (bare, F1, F2 and H1) has the same flow solution and 5 random seeds.
- Seed 1 is the run in `../platelet_comparison_medium_lad/<design>/`. Seeds 2–5 are in `<design>/seed<N>/`.
- Run on 2026-12-03 with `python3 seeds.py --design <design> --seeds 2,3,4,5 --jobs 4` on each design's existing flow case.
- The tables come from `python3 seeds_summary.py`, which writes `seeds_summary.csv` and `seeds_pairwise.csv`.

## Spread per design

Mean ± SD over 5 seeds, with a t-based 95% CI.

| Design | Adhered to struts | 95% CI | Spread between seeds | Deposits per mm² of stent |
|---|---|---|---|---|
| bare | 6,827 ± 930 | 5,673–7,982 | 14% | 1,813 ± 256 |
| F1 rounded | 3,967 ± 702 | 3,095–4,839 | 18% | 1,102 ± 185 |
| F2 taper | 3,811 ± 412 | 3,299–4,322 | 11% | 1,296 ± 156 |
| H1 hybrid | 4,136 ± 518 | 3,493–4,779 | 13% | 1,005 ± 133 |

- **The seed-to-seed spread is 11–18%.** That is about twice the counting noise the single-seed z-scores assumed (~7–8%).
- So single-seed differences under about 25% between designs are not meaningful. That includes the "H1 −40% vs F1 −25%" in `../platelet_comparison_medium_lad/README.md`.

## Pairwise comparisons

Difference in the means, with a bootstrap 95% CI over seeds and a Welch t-test p-value.

| Comparison | Adhered | Deposits per mm² |
|---|---|---|
| F1 vs bare | **−42%** (−52 to −32), p = 0.0007 | **−39%** (−50 to −29), p = 0.001 |
| F2 vs bare | **−44%** (−52 to −37), p = 0.0008 | **−29%** (−39 to −18), p = 0.007 |
| H1 vs bare | **−39%** (−48 to −31), p = 0.001 | **−45%** (−53 to −36), p = 0.0008 |
| H1 vs F1 | +4% (−11 to +25), p = 0.68 | −9% (−22 to +9), p = 0.37 |
| H1 vs F2 | +9% (−4 to +23), p = 0.31 | **−22%** (−32 to −11), p = 0.014 |
| F1 vs F2 | +4% (−13 to +21), p = 0.68 | −15% (−29 to −1), p = 0.11 |

The H1-vs-F1 and H1-vs-F2 rows are the inverses of the same comparisons in `seeds_pairwise.csv`.

## Conclusions

1. **Faired struts cut platelet adhesion by about 40% vs the sharp-edged bare strut.** All three designs are firmly below bare, with p ≈ 0.001 on 5 seeds per design. This is the robust headline.
2. **F1, F2 and H1 are indistinguishable on platelets adhered per stent.** All the 95% CIs cross zero. H1's lead in the single-seed run was chance.
3. **Per unit of stent surface, H1 is lowest.**
   - It beats F2 on deposits per mm² (−22%, p = 0.014).
   - It is not clearly better than F1 (−9%, p = 0.37).
   - F2's low per-stent count partly comes from having 23% less surface.
4. **Choosing between the faired designs therefore rests on the flow metrics and on manufacturability, not on platelets.**
   - F2 and H1 cut the low-shear artery wall by 42% and 54%; F1 cuts it by 8%. See `../platelet_comparison_medium_lad/README.md`.
   - F2 removes 40% of the strut metal, which matters for radial strength (not modelled here).
5. **Aggregation varies 25–50% between seeds.** It stays qualitative only.

**Caveat:** n = 5 per design gives wide CIs, and the bootstrap with n = 5 is approximate. The flow field is fixed across seeds, so this measures the platelet model's randomness only, not mesh or waveform uncertainty.
