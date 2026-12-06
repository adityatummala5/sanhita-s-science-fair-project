# Strength test: one stent crown, seven strut shapes

This folder holds the structural (finite element) test of all seven strut designs: bare, F1, F2, H1, R2, H2 and T2. It answers the trade-off left open by the blood-flow results. F2 and T2 remove a lot of metal and H1 and H2 add some, and the question is what that does to the strength of the stent.

The model is in `../../../strength/crown_fea.py`, the strain statistics in `../../../strength/postprocess.py`, and the tables and figures here come from `../../../strength/summarize.py`. The small per-run files (results, strain statistics, strain maps, solver status) are in `../../../strength/runs/`. The raw CalculiX output (about 100 MB per run) is not kept.

## Model

The stent ring is a zig-zag of straight arms joined by tight crowns. The model is the piece that repeats around the ring: half a crown, one straight arm and half of the next crown, cut at the two crown tips. The crown tips are mirror planes of the ring, so they stay flat, and opening or closing the ring moves one tip plane relative to the other. The piece is laid flat, without the curvature of the cylinder. Stent finite element studies such as Migliavacca et al. (J Biomech 2002;35:803) and Etave et al. (J Biomech 2001;34:1065) measure recoil and crush resistance of whole stents. This crown-level model uses the same quantities on a repeating unit, so every design can be run with the same loads in about 25 minutes.

Geometry, measured from `stent fr.stl` and shared by all designs:

* strut width 100 µm (the widest distance to a strut edge is 50 µm) and thickness 100 µm;
* crown centre-line radius 75 µm (inner edge radius about 25 µm), 9 crowns on each side of a ring, arms at 18 degrees to the stent axis;
* the cross-section of each design is built from the same thickness rules the blood-flow geometry uses (`FairingParams` in `pipeline/geometry.py`), including the base fillets of H1 and H2 and the 7 µm thin edges of the tapered designs.

The strut is meshed as a height field over its footprint: a two-dimensional triangle mesh, extruded in layers and split into 10-node tetrahedra. Midside nodes sit on straight edges, so the vertical step where a fillet meets the strut side does not turn elements inside out.

Material: cobalt-chromium L605, the alloy of most current coronary stents. Stiffness 243 GPa and Poisson ratio 0.30 (Hashim et al., Appl Bionics Biomech 2022:7232809). Yield 552 MPa (80 ksi), tensile strength 1,103 MPa (160 ksi) and elongation 45% for annealed stent tubing (Minitubes L605 data sheet). Hardening is linear in true stress from yield to the tensile strength, converted to true stress at an assumed 40% uniform elongation. The fracture strain used for comparison is ln(1.45) = 0.37.

Solver: CalculiX 2.21 with large deformation and plasticity; mesh by gmsh 4.15.

Load history, applied to every design:

1. crimp the ring from 3.2 mm to 2.0 mm diameter;
2. expand it to 3.5 mm;
3. release it (the springback is the recoil);
4. squeeze it by 10% of its released diameter (the outside pressure needed is the crush resistance).

A separate small elastic step gives the radial stiffness and the peak elastic stress per unit hoop force. Hoop force is converted to pressure with p = N / (R L), where N is the force through one strut, R the mean strut radius and L the stent length per ring (20.1 mm / 16).

For H2 the release in step 3 did not converge when the support was removed at once. It was run with the end-of-expansion force (0.519 N) ramped to zero over the step instead, which is the same unloading done gradually (`--release-force`).

## Results

| Design | Metal vs bare | Crush resistance at 10% (kPa) | vs bare | Stiffness (kPa per 1%) | Recoil | Elastic peak stress per unit force, vs bare |
|---|---|---|---|---|---|---|
| bare | 0% | 92.7 | | 18.4 | 5.0% | 1.0 |
| F1 | −3% | 85.4 | −8% | 17.0 | 5.0% | 1.9 |
| F2 | −39% | 17.3 | −81% | 4.5 | 4.0% | 12.8 |
| H1 | +6% | 163.4 | +76% | 33.2 | 5.2% | 1.6 |
| R2 | −10% | 73.0 | −21% | 14.8 | 5.0% | 2.4 |
| H2 | +10% | 233.0 | +152% | 60.2 | 4.3% | 1.2 |
| T2 | −57% | 11.3 | −88% | 3.1 | 3.8% | 15.7 |

Metal here is the volume of the crown unit, which differs slightly from the blood-flow slice (H2 adds 10% here and 7% there).

The full table, with crimp and expansion forces and strain statistics, is `summary.csv`. `crush_curves.png` plots crush pressure against squeeze for every design, and `crown_strain_maps.png` shows where the metal is permanently stretched after expansion.

## What the results show

Crush resistance at the crown depends on the metal near the strut edges, because the crown bends in the plane of the stent wall and the edges carry most of that bending. Tapering the edges removes exactly that metal. F2 keeps 19% of the bare strut's crush resistance and T2 keeps 12%. They also concentrate stress: under the same hoop force, the peak elastic stress is 13 and 16 times that of bare, at the thin tapered edges of the crown tip.

Rounding the top edges costs much less. F1 loses 8% and R2 loses 21%, because the rounded part sits on the luminal side and most of the width stays full height.

The base fillets of H1 and H2 add metal at the far edges of the strut, where it widens the section in the bending direction. H1 is 76% stronger than bare with 6% more metal, and H2 is 2.5 times as strong with 10% more metal. H2's extra metal buys a large gain in strength, far more than its share of extra metal.

Recoil is between 3.8% and 5.2% for every design. Etave et al. (2001) computed 5.4% recoil for a tubular stent and 2.6% for a coil stent, so the bare strut's 5.0% is in a believable range. That is a plausibility check, not a validation.

Taken with the blood-flow results, H2 is the best all-round design in this model: the least slow-moving blood of the designs whose results can be trusted, platelet counts tied with the other smoothed designs, and the strongest strut. R2 keeps most of the platelet benefit and about 80% of the strength. A rough beam-theory estimate says a strut about 10% wider would recover the rest; that is untested. F2 and T2 would need several times their bending strength back, which would mean adding back the metal they remove, so they are not strong enough as drawn.

## Mesh check (bare)

| Mesh | Nodes | Crush resistance (kPa) | Stiffness (kPa per 1%) | Recoil | 99th-percentile plastic strain | Highest plastic strain |
|---|---|---|---|---|---|---|
| coarse (20 µm, 2 layers) | 25,485 | 93.7 | 18.50 | 5.05% | 0.147 | 1.05 |
| standard (15 µm, 3 layers) | 57,771 | 92.7 | 18.42 | 5.00% | 0.147 | 1.07 |
| fine (10 µm, 4 layers) | 149,247 | 91.4 | 18.37 | 4.93% | 0.146 | 1.85 |

Crush resistance, stiffness, recoil and the 99th-percentile strain change by less than 2% across the three meshes, so the standard mesh is used for all designs. The single highest plastic strain sits at the crown tip and grows with mesh refinement, so it is not used to rank designs. F1 and R2 were also run once with curved midside nodes before the meshing fix; their crush resistance differed by less than 1.5%.

## Limitations

* One flattened crown unit, with no balloon, no artery and no contact. The whole-stent response (foreshortening, uneven expansion, links between rings) is not modelled.
* Material values come from data sheets, not from tests of this tubing. Several commercial stents have thinner struts than the 100 µm modelled here (81 µm for Xience V and 91 µm for Endeavor, Table 1 of Jiménez and Davies 2009).
* The crimp-and-overexpand history at this tight crown radius is severe. The highest plastic strain at the crown tip passes the fracture strain in every design, and about 0.05 to 0.14% of the metal volume passes it. Treat these values as a comparison between designs, not as a prediction that any design cracks.
* The fillets in H1 and H2 fill the inside of each crown with thin metal. That metal may limit how tightly those designs can be crimped onto a balloon, which this model does not check.
* No fatigue test. At 70 beats a minute the heart loads a stent about 37 million times a year, and the high elastic stress concentration of F2 and T2 would matter there.
