# O3b_02 manufacturing tolerance check

Run by Blobbert on 16 and 17 December 2026. O3b_02 (115.4 µm wide, 48.6 µm shoulders, no taper) is the recommended design from round 3. This folder asks whether it still meets bare's limits if laser cutting and electropolishing miss the shoulder radius by 10 µm or the width by 5 µm.

Short answer: O3b_02 itself passes every limit, but its window is narrow. Narrower struts or larger shoulders lose crush resistance (88 to 89 kPa against bare's 93.5 at screen fidelity). Wider struts or smaller shoulders add metal and strength until the crimp rules trip. Of the 6 corners tested, only the narrow-and-sharp one (110.4 µm, 38.6 µm shoulders) passes everything. Every variant crimps to 1.1 mm without collision and has a fatigue safety factor within 4% of bare's.

## Variants

Names are in `opt/round3t_candidates.json` (results file under round 3).

| Name | Width (µm) | Shoulder (µm) |
|---|---|---|
| O3b_02 | 115.4 | 48.6 |
| O3t_s38 | 115.4 | 38.6 |
| O3t_s58 | 115.4 | 58.6 |
| O3t_w110 | 110.4 | 48.6 |
| O3t_w120 | 120.4 | 48.6 |
| O3t_s38w110 | 110.4 | 38.6 |
| O3t_s58w120 | 120.4 | 58.6 |

At 58.6 µm the shoulder radius is larger than half the strut width for 110.4 and 115.4 µm struts. The two shoulder arcs then meet at the top instead of leaving a flat; the peak height is unchanged (99.9 µm at 115.4 µm wide).

## Method

Each variant got:

* the screen (`opt/evaluate.py screen`: steady mean flow on the coarse mesh plus the coarse crown test). O3b_02 itself was never screened in round 3, so it was screened here for a like-for-like baseline;
* the crimp test (`opt/evaluate.py crimp`: crimp to 1.1 mm, expand to 3.4 mm, release);
* the fatigue test in the artery case (`strength/fatigue.py --mode vessel`, standard mesh, 80/160 mmHg, Goodman with S_e 207 MPa and S_u 1,449 MPa), summarized in `results/4_structural/fatigue_tolerance/`.

O3t_s38 also got the full evaluation (`opt/evaluate.py fullflow`, then `fullplatelets` with 3 seeds at parcel weight 8, the fixed platelet model).

Limits, all against bare: screen crush at least bare's 93.5 kPa; metal at most +10%; the crimp pass rule from `results/4_structural/crimp_expand/README.md` (reaches 1.1 mm without a strut passing 3 µm through a mirror plane, and no measure more than 10% worse than bare, with half a point of slack on recoil and foreshortening); fatigue safety factor at the worst 0.1% of metal no more than 10% below bare's 0.924.

## Results

| Design | Slow-flow area, screen (mm²) | Crush, screen (kPa) | Metal vs bare | Crimp strain vs bare | Expand strain vs bare | Balloon pressure vs bare | Fatigue SF, 0.1% | Fails |
|---|---|---|---|---|---|---|---|---|
| bare | 3.40 | 93.5 | 0 | | | | 0.924 | |
| O3b_02 | 2.66 | 98.3 | +5.8% | +5.3% | +3.2% | +2.8% | 0.894 | none |
| O3t_s38 | 2.83 | 106.9 | +9.9% | +6.1% | +2.5% | +12.7% | 0.917 | balloon pressure |
| O3t_s58 | 2.48 | 88.3 | +0.7% | +7.2% | -1.6% | -6.2% | 0.886 | crush |
| O3t_w110 | 2.66 | 89.2 | +0.2% | +7.1% | +1.4% | -6.5% | 0.911 | crush |
| O3t_w120 | 2.66 | 108.2 | +11.4% | +12.9% | +9.6% | +13.2% | 0.920 | metal, crimp strain, balloon pressure |
| O3t_s38w110 | 2.83 | 97.6 | +4.3% | +7.3% | +2.7% | +1.8% | 0.933 | none |
| O3t_s58w120 | 2.48 | 97.7 | +6.3% | +12.9% | +7.0% | +1.8% | 0.914 | crimp strain |

All 7 reach 1.1 mm with no collision (deepest mirror-plane crossing -0.01 to -0.19 µm, that is, none). Recoil is 5.0 to 5.4% (bare 5.8%) and foreshortening 6.4 to 6.5% (bare 6.4%) for all of them.

Full evaluation of O3t_s38 (medium mesh, LAD waveform):

| | bare | O3b_02 | O3t_s38 |
|---|---|---|---|
| Slow-flow area (mm²) | 3.37 | 2.59 | 2.72 |
| Adhered platelets | 15,755 ± 409 (10 seeds) | 13,205 ± 335 (5 seeds) | 13,896 ± 744 (3 seeds) |
| Platelets vs bare | | -16.2% | -11.8% (Welch p = 0.04) |
| Crush, standard crown test (kPa) | 92.7 | 97.0 | 106.0 |
| Metal vs bare | 0 | +5.8% | +9.9% |

Sharper shoulders cost flow: 10 µm smaller shoulders take back about a quarter of O3b_02's platelet gain (13,896 against 13,205, p = 0.24 with 3 seeds, so not separable yet) and 0.13 mm² of slow-flow area.

## What sets the window

Rough slopes from the screen, around O3b_02:

* Crush rises about 1.9 kPa per µm of width and falls about 0.9 kPa per µm of shoulder radius. O3b_02 has 4.8 kPa of margin over bare, so the width must stay above about 113 µm (-2.5 µm) and the shoulder below about 54 µm (+5 µm).
* Metal rises about 1.1 points per µm of width and falls about 0.5 points per µm of shoulder. O3b_02 has 4.2 points of margin, so the width must stay below about 119 µm (+3.8 µm).
* At 120.4 µm the crimp strain is 12.9% above bare's in both wide variants, over the 10% rule.
* The balloon-pressure failure of O3t_s38 comes from its extra strength. The model's pressure covers only the stent's own resistance (no balloon or artery), so the 13% is a ratio, not a clinical number.

So O3b_02 holds within about ±2.5 µm of width and ±5 µm of shoulder radius. Errors in opposite directions partly cancel (O3t_s38w110 and O3t_s58w120 both keep crush near 98 kPa). Electropolishing usually goes the other way, removing metal so struts come out narrower with rounder corners; that untested corner is the weakest (an estimated 79 kPa, about 14 kPa short of bare). Cutting O3b_02 slightly oversize, or with sharper shoulders, would leave room for polishing.

## Files

* `summary.csv`: the table above with the raw values.
* Per-design results: `../screen/<name>.json`, `../crimp/<name>.json`, `../full/O3t_s38.json` and `O3t_s38_flow.json`, `results/4_structural/fatigue_tolerance/`, platelet seeds in `results/3_lad_waveform/fixed_model_medium/O3t_s38/`.

## Caveats

* Screen crush uses the coarse crown mesh; it reads 0.9 kPa above the standard test for bare (93.5 against 92.7 kPa) and 1.3 kPa above for O3b_02 (98.3 against 97.0 kPa).
* One variable per side at a time plus two corners; the opposite corners (narrow with large shoulders, wide with sharp shoulders) were not run. From the slopes, narrow with large shoulders would fail crush by about 14 kPa and wide with sharp shoulders would fail metal by about 6 points.
* O3t_s38 has 3 platelet seeds, not 5.

## Rerun with the crown-tip snap fix (18 December 2026)

The results above came from the crown model before the 18 December fix, which left the outer half of each crown-tip cut face unconstrained and made every crown, crimp and fatigue result too soft (see `docs/REPRODUCING.md`, strength crown test). The structural part was rerun with the fix (`opt/jobs_snapfix_tol.txt`, one 16-vCPU computer, 1 h 24 min, under $1). Flow and metal are unaffected and reused. Per-run files are in `snapfix/`; `python3 tools/build_tables.py tolerance_snapfix` writes `summary_snapfix.csv` and prints this table.

| Design | Slow-flow area, screen (mm²) | Crush, screen (kPa) | Metal vs bare | Crimp strain vs bare | Expand strain vs bare | Balloon pressure vs bare | Fatigue SF, 0.1% | Fails |
|---|---|---|---|---|---|---|---|---|
| bare | 3.40 | 142.6 | 0 | | | | | |
| O3b_02 | 2.66 | 163.4 | +5.8% | +15.5% | +14.2% | +14.5% | | crimp strain, expand strain, balloon pressure |
| O3t_s38 | 2.83 | 175.8 | +9.9% | +13.3% | +13.0% | +22.5% | 2.021 | crimp strain, expand strain, balloon pressure |
| O3t_s58 | 2.48 | 149.5 | +0.7% | +18.8% | +17.8% | +5.4% | 1.863 | crimp strain, expand strain |
| O3t_w110 | 2.66 | 145.8 | +0.2% | +15.7% | +13.9% | +2.9% | 2.002 | crimp strain, expand strain |
| O3t_w120 | 2.66 | 181.7 | +11.4% | +17.5% | +16.3% | +26.7% | 1.883 | metal, crimp strain, expand strain, balloon pressure |
| O3t_s38w110 | 2.83 | 157.2 | +4.3% | +12.9% | +13.1% | +10.3% | 2.077 | crimp strain, expand strain, balloon pressure |
| O3t_s58w120 | 2.48 | 166.6 | +6.3% | +21.1% | +19.5% | +16.8% | 1.845 | crimp strain, expand strain, balloon pressure |

* With the fix every design is stiffer: bare's screen crush rises from 93.5 to 142.6 kPa, and every variant now clears it, so crush no longer limits the window.
* The crimp rule now fails for O3b_02 itself and for every variant: permanent strain after crimping and after expansion is 13 to 21% above bare's, past the 10% limit. Balloon pressure also fails for O3b_02 (+14.5%) and the wider or sharper variants. Under the fixed model O3b_02 does not meet bare's crimp limits as drawn.
* Fatigue safety factors of the variants roughly double (1.85 to 2.08 against 0.87 to 0.93 before). Bare's and O3b_02's fixed-model fatigue runs are on branch `blob/new-designs-2026-12-18`; the fatigue column fills in for them once those are merged into `results/4_structural/fatigue/`.
