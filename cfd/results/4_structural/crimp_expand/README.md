# Crimp and expand: can every design be put on a balloon and opened like bare?

Each design's crown unit (the same model as the strength test, `strength/crown_fea.py`) was crimped from 3.2 mm to 1.1 mm, expanded to 3.4 mm, and released (`strength/crimp_expand.py`). Run on 6 December 2026 for the 7 original designs and the 7 round-1 shapes, on 8 cloud computers, standard crown mesh (15 µm, 3 layers).

## Rerun with the crown-tip snap fix (18 December 2026)

The 6 December results further down used the crown model before the 18 December fix (see `../strength/README.md`), which left half of each crown-tip cut face free and made every crimp result too soft. The 7 designs without base fillets plus H1 and O3b_02 were rerun with the fix (`bash strength/run_crimp_all.sh 4 4` from `cfd/`, one 16-vCPU computer, about $1.70). The filleted round 1 shapes and H2 ran past the 90-minute CalculiX limit with the fix and were not rerun; H1's rerun shows the fillet collision is unchanged (2.26 mm, against 2.27 before), so their earlier collision diameters are kept and marked. `python3 tools/build_tables.py crimp_expand` writes `summary.csv` (with a `crown_model` column) and this table.

| Design | Reaches 1.1 mm crimp? | Strain, crimp | Strain, expand | Pressure to 3.2 mm | Recoil | Foreshortening | Wall coverage | Verdict |
|---|---|---|---|---|---|---|---|---|
| bare | yes | 0.18 | 0.30 | 178 kPa | 6.7% | 4.9% | 22% | reference |
| F1 | yes | 0% | 0% | −6% | 6.8% | 4.9% | 22% | pass |
| R2 | yes | +7% | +4% | −17% | 6.9% | 4.9% | 22% | pass |
| F2 | yes | +77% | +91% | −75% | 6.3% | 6.2% | 22% | fail |
| T2 | yes | +101% | +107% | −81% | 6.9% | 5.9% | 22% | fail |
| H1 | no, collides at 2.26 mm | +24% | +20% | +16% | 6.1% | 5.4% | 34% | fail |
| H2 | no, collides at 2.47 mm | not rerun | not rerun | not rerun | n/a | n/a | n/a | fail (collision; earlier model, rerun timed out) |
| O1_17 | no, collides at 2.53 mm | not rerun | not rerun | not rerun | n/a | n/a | n/a | fail (collision; earlier model, rerun timed out) |
| O1_15 | no, collides at 2.44 mm | not rerun | not rerun | not rerun | n/a | n/a | n/a | fail (collision; earlier model, rerun timed out) |
| O1_01 | no, collides at 2.40 mm | not rerun | not rerun | not rerun | n/a | n/a | n/a | fail (collision; earlier model, rerun timed out) |
| O1_05 | no, collides at 2.40 mm | not rerun | not rerun | not rerun | n/a | n/a | n/a | fail (collision; earlier model, rerun timed out) |
| O1_25 | no, collides at 2.32 mm | not rerun | not rerun | not rerun | n/a | n/a | n/a | fail (collision; earlier model, rerun timed out) |
| O1_03 | no, collides at 2.46 mm | not rerun | not rerun | not rerun | n/a | n/a | n/a | fail (collision; earlier model, rerun timed out) |
| O1_14 | no, collides at 2.38 mm | not rerun | not rerun | not rerun | n/a | n/a | n/a | fail (collision; earlier model, rerun timed out) |
| O3b_02 | yes | +16% | +14% | +15% | 6.2% | 5.1% | 25% | fail |


* Bare now needs 178 kPa to reach 3.2 mm (107 before) and recoils 6.7% (5.8%).
* F1 and R2 still pass. F2 and T2 now fail: their thin tapered edges carry 77 to 107% more permanent strain than bare once the crown tips are held properly (they were 22 to 34% below bare before).
* O3b_02 now fails three measures: crimp strain +16%, expansion strain +14%, balloon pressure +15%.
* The round 4 shapes (`../../../opt/results/round4/`) were crimp-tested with the same fixed model; TVW120_90 passes every measure there (crimp strain +0.5%, balloon pressure +8.6%).

## Pass rule

A design passes ("at least almost as well as bare") when none of these is more than 10% worse than bare:

1. reaching the 1.1 mm crimp target without a strut running into its neighbour (or, if bare also collides, colliding at a diameter no more than 10% larger than bare's);
2. permanent strain after crimping and after expansion (99.9th percentile by metal volume);
3. balloon pressure needed to reach the 3.2 mm nominal diameter;
4. recoil after release, and foreshortening (ring length crimped against released), each with half a percentage point of slack because the numbers are small.

Better than bare always passes. The single highest strain at the crown tip is above L605's fracture strain (0.37) in every design, bare included, so strain is judged against bare and not against the absolute limit. Metal coverage of the artery wall is reported but not scored.

A strut "runs into its neighbour" when any point passes more than 3 µm through one of the crown-tip mirror planes, where the neighbouring strut sits. The model has no contact, so results after that point are not physical.

## Results from 6 December (before the snap fix; superseded)

| Design | Reaches 1.1 mm crimp? | Strain, crimp | Strain, expand | Pressure to 3.2 mm | Recoil | Foreshortening | Wall coverage | Verdict |
|---|---|---|---|---|---|---|---|---|
| bare | yes | 0.30 | 0.67 | 107 kPa | 5.8% | 6.4% | 21% | reference |
| F1 | yes | +2% | −2% | −6% | 5.8% | 6.4% | 21% | pass |
| R2 | yes | +2% | −5% | −20% | 5.8% | 6.4% | 21% | pass |
| F2 | yes | −23% | −34% | −81% | 4.6% | 6.6% | 21% | pass |
| T2 | yes | −22% | −34% | −88% | 4.3% | 6.6% | 21% | pass |
| H1 | no, collides at 2.27 mm | −27% | −46% | +93% | 6.1% | 5.4% | 34% | fail |
| H2 | no, collides at 2.47 mm | −6% | −9% | +164% | 5.3% | 5.7% | 42% | fail |
| O1_17 | no, collides at 2.53 mm | +3% | +8% | +195% | 4.9% | 5.9% | 45% | fail |
| O1_15 | no, collides at 2.44 mm | +6% | +14% | +206% | 4.8% | 5.7% | 46% | fail |
| O1_01 | no, collides at 2.40 mm | −7% | −8% | +133% | 5.2% | 5.7% | 42% | fail |
| O1_05 | no, collides at 2.40 mm | −2% | +6% | +189% | 5.0% | 5.8% | 44% | fail |
| O1_25 | no, collides at 2.32 mm | −10% | −19% | +129% | 5.5% | 5.5% | 40% | fail |
| O1_03 | no, collides at 2.46 mm | n/a | n/a | n/a | n/a | n/a | n/a | fail (expansion run diverged) |
| O1_14 | no, collides at 2.38 mm | n/a | n/a | n/a | n/a | n/a | n/a | fail (expansion run diverged) |

Strain and pressure percentages are against bare. `summary.csv` and the per-design JSON files have every number.

## What the results show

Every design without a base fillet (F1, R2, F2, T2) crimps to 1.1 mm and expands as well as bare or better. The tapered designs need less pressure and strain less because they are weaker, which is the trade-off the strength test already showed.

Every design with a base fillet fails, for the same reason: the fillets add width at the base of each strut, and when the ring closes, the fillets of the two arms meeting at a crown run into each other. That happens between 2.27 and 2.53 mm diameter, far short of the 1.1 mm target. The collision starts in the V between the two arms just inside the crown, where the fillets of both arms merge. These designs also need 2 to 3 times bare's pressure to reach nominal size, because they are 2 to 3 times as strong. The model's pressures include only the stent's own resistance (no balloon, no artery), so the absolute values are low, and the ratio to bare is the useful number.

So the fillet designs that won on blood flow and strength (H2, O1_17, O1_15) cannot be crimped onto a balloon as drawn.

## Smallest fix

Keep the base fillet inside the original 100 µm footprint instead of adding it outside. In other words, carve the concave base curve into the strut's side walls so the base is no wider than bare's. The struts would then be no wider than bare's when crimped, which is what lets bare reach 1.1 mm. The cost is that most of the extra crush resistance came from the added width, so an inset fillet will be weaker than H2. A fillet only on the outer side of each crown would not help much, because once crimped, the arms lie almost parallel, and every arm edge faces a neighbour along its length. Neither change has been run yet. The inset fillet is the obvious first candidate for optimizer round 2, with "crimps to 1.1 mm" as a hard constraint.

## Limits of this test

* One flattened crown unit with mirror-plane neighbours. A whole-stent crimp onto a folded balloon, with contact, would show crown-to-crown contact between rings and uneven (dog-bone) expansion, which this model cannot.
* No contact: collision is flagged, not resolved, so crimp forces and strains after the first collision are not physical.
* Coverage uniformity along the stent can't be judged from one repeating unit. The coverage column is the share of artery wall under metal after release, which roughly doubles with the fillets.
* Expansion diverged for O1_03 and O1_14 after they had already collided during crimping, so only their crimp result is available.
