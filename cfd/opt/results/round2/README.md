# Optimizer round 2: base fillet inside the strut footprint

Run on 7 December 2026. Round 1's base fillets widened the strut and collided during crimping (`results/4_structural/crimp_expand/`), so round 2 carved the fillet into the 100 µm footprint instead. Candidates (`opt/make_round2.py`, `opt/round2_candidates.json`): O1_15 and O1_17 with their fillet inset and capped at 30 µm (`O2_C15`, `O2_C17`), plus 19 scrambled Sobol points (seed 11) over shoulder radius 0 to 35 µm, inset fillet radius 5 to 30 µm and side taper 0 to 40 µm (edge 25 µm). Each shape got the screen (`opt/evaluate.py screen`: steady mean flow on the coarse mesh plus the coarse crown test) and the crimp test (`opt/evaluate.py crimp`: crimp to 1.1 mm, expand to 3.4 mm, release). 18 of the 21 have results; O2_14, O2_15 and O2_16 have none in the repository, and why is not recorded.

## Results

Sorted by screen slow-flow area. Bare and R2 are reference rows from the round 1 screen (`../round1/screen/`) and the crimp test in `results/4_structural/crimp_expand/`. Bare's crush resistance in the standard crown test is 92.7 kPa.

| Shape | Shoulder, inset fillet, taper (µm) | Slow-flow area, screen (mm²) | Crush, screen (kPa) | Metal vs bare | Crimps to 1.1 mm | Crimp / expand strain (99.9th pct) | Pressure to 3.2 mm (kPa) |
|---|---|---|---|---|---|---|---|
| O2_17 | 9.6, 9.4, 37.3 | 2.06 | 23.8 | -33.1% | yes | 0.25 / 0.48 | 28 |
| O2_03 | 17.5, 7.2, 31.6 | 2.18 | 28.2 | -27.5% | yes | 0.26 / 0.50 | 34 |
| O2_13 | 5.8, 12.1, 34.7 | 2.24 | 22.2 | -32.9% | yes | 0.24 / 0.45 | 25 |
| O2_08 | 17.3, 18.6, 37.7 | 2.32 | 14.6 | -40.2% | yes | 0.23 / 0.42 | 17 |
| O2_19 | 21.4, 11.9, 28.3 | 2.44 | 25.3 | -28.2% | yes | 0.25 / 0.45 | 28 |
| O2_10 | 29.1, 25.8, 35.8 | 2.54 | 11.3 | -49.9% | yes | 0.22 / 0.40 | 12 |
| O2_06 | 22.4, 27, 26.7 | 2.57 | 11.0 | -51.0% | yes | 0.22 / 0.40 | 12 |
| O2_18 | 34.8, 29.5, 5.9 | 2.58 | 10.7 | -53.0% | yes | 0.22 / 0.40 | 11 |
| O2_12 | 0, 23.6, 29.8 | 2.58 | 11.9 | -43.2% | yes | 0.23 / 0.41 | 13 |
| O2_C15 | 26.4, 30, 36.7 | 2.64 | 10.6 | -55.6% | yes | 0.22 / 0.40 | 11 |
| O2_02 | 31, 21.6, 14.2 | 2.64 | 12.5 | -41.5% | yes | 0.23 / 0.41 | 14 |
| O2_04 | 7.8, 23.9, 0 | 2.65 | 11.9 | -42.8% | yes | 0.23 / 0.41 | 13 |
| O2_01 | 12.4, 17.3, 22.6 | 2.68 | 18.4 | -33.2% | yes | 0.24 / 0.43 | 19 |
| O2_C17 | 35.3, 30, 27.9 | 2.71 | 10.7 | -55.3% | yes | 0.22 / 0.40 | 11 |
| O2_11 | 24.9, 15.3, 18.2 | 2.72 | 20.1 | -27.6% | yes | 0.25 / 0.45 | 24 |
| O2_07 | 27.2, 14, 9.1 | 2.72 | 25.0 | -25.3% | yes | 0.25 / 0.48 | 31 |
| O2_05 | 0, 10.4, 15 | 2.78 | 36.6 | -19.5% | yes | 0.28 / 0.54 | 41 |
| O2_09 | 14.8, 5.3, 7.3 | 2.86 | 61.7 | -8.4% | yes | 0.34 / 0.68 | 73 |
| bare (round 1) | 0, 0, 0 | 3.40 | 93.1 | 0.0% | yes | 0.30 / 0.67 | 107 |
| R2 (round 1) | 45, 0, 0 | 2.82 | 73.3 | -9.2% | yes | 0.31 / 0.64 | 86 |

All 18 crimp to 1.1 mm without collision, but the inset fillet removes 8 to 56% of the metal, and screen crush resistance falls to 11 to 62 kPa, against bare's 93 and R2's 73. No shape beats R2 on both slow-flow area and crush resistance, so round 2 was dropped and round 3 made strut width a variable (`../round3/README.md`).

## Files

* `screen/<name>.json`: screen result (flow metrics, crush, metal); `screen/wss_maps_<name>.png`: wall shear maps.
* `crimp/<name>.json`: crimp test result.
* `summary.csv`: the table above with the raw values, from `tools/build_tables.py`.

## Rebuilding the table

From `cfd/` (numpy only):

```bash
python3 tools/build_tables.py round2
```

It writes `summary.csv` here and prints the Markdown table.
