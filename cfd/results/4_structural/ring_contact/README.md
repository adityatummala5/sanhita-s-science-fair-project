# Whole ring with contact: crimp to 1.1 mm, recoil and crush

The crown-unit tests (`strength/crown_fea.py`, `strength/crimp_expand.py`) model one repeating piece of a ring with mirror planes at the crown tips and no contact, so a "collision" there is only a strut crossing a mirror plane. This folder checks those results on one whole ring (all 18 arms) with contact between neighbouring arms and no symmetry imposed, for bare, R2 and the two round-3 finalists O3b_02 and O3b_01.

Short answer: the crown-unit conclusions hold.

* All four designs crimp to 1.1 mm in the whole ring without arms touching. At 1.1 mm the closest approach between neighbouring arms is 10.6 µm for bare and R2 and 7.1 to 7.6 µm for the wider finalists. Contact never engaged in any of the four. A bare ring with contact switched off gives the same numbers to four digits.
* The contact model does catch real collisions. H2, a base-fillet design that collides in the crown unit, touches in the ring too: its arms close to under 1 µm between 1.91 and 1.70 mm and the crimp stops converging at 1.28 mm, so it cannot reach 1.1 mm.
* Crush resistance ranks the same in the ring and the unit: O3b_02 highest, bare and O3b_01 about equal, R2 lowest. The ring's values are 20 to 27% higher than the unit's at the same mesh, mostly because of how the ring is squeezed (below). Recoil is about 0.8 to 0.9 percentage points lower in the ring.

## Model

`cfd/strength/ring_fea.py`, CalculiX 2.21 with large deformation and plasticity, L605 as in `crown_fea.py`.

* Geometry: the crown unit's mesh (same cross-section code, strut width from `params.width_um` for the finalists) mirrored and repeated 18 times around the ring, nodes on the crown-tip planes merged, then wrapped onto the cylinder: hoop angle = s / 1.5 mm, radius = 1.6 mm minus the height above the strut base, so the base is the outer (abluminal) surface and the strut sides are radial, as in a laser-cut tube. The ring's metal volume is 3.3% above 18 flat units, from the curvature.
* Contact: surface-to-surface penalty contact (frictionless, 10^7 MPa/mm) between the side faces of odd and even arms, the pairs that face each other across every crown. Faces nearly flat on top are left out (`--flat-tol`, 0.9; 0.999 for H2, whose fillets meet at shallow slopes). Contact is switched off after expansion, when the arms are far apart.
* Loading, job 1: the outer surface's nodes get a prescribed radial displacement (in a cylindrical system) and slide freely in the hoop and axial directions, as inside a crimper or on a balloon. Crimp 3.2 to 1.1 mm, expand to 3.4 mm, release (the radial support is removed; where that jump did not converge, the end-of-expansion reactions were ramped to zero instead). Three crown-tip nodes at 0, 120 and 240 degrees are held in the hoop and axial directions against rigid-body motion. Diameters use the crown-unit measure, 3.2 mm × mean strut radius / 1.55 mm.
* Loading, job 2 (crush): the same three steps again, then every outer node is moved toward the axis from its released position by 12% of its radius, in displacement control. The total radial force over 2π R L (R mean radius, L stent length per ring) is the crush pressure, the crown-unit definition, read at 10%. The force needed to hold the released shape before the squeeze was below 10^-4 N, so the crush starts from the true released state.
* Mesh: 60 µm in-plane elements (24 µm at the strut edges), one 10-node tetrahedron layer through the thickness, about 52,000 to 54,000 nodes per ring. This CalculiX build factors the equations on one thread only, and a 40 µm, two-layer ring was on course for about 5 hours per run, so the ring comparison is made at the coarse mesh, against the crown unit run at the same mesh and load history (`--reference`).
* Closest approach: for every node on an odd arm's contact faces, the distance to the nearest even-arm contact face, over node-face pairs that were at least 20 µm apart in the undeformed ring (so the continuous surface across a crown tip does not count).

## Results

Ring and crown unit at the same mesh (60 µm, 1 layer), crimp 1.1 mm, expand 3.4 mm, release, crush:

| Design | Ring reaches 1.1 mm | Closest approach at 1.1 mm | Unit: strut crosses mirror plane? | Recoil, ring / unit | Crush at 10%, ring / unit (kPa) | Ring / unit crush | Foreshortening, ring |
|---|---|---|---|---|---|---|---|
| bare | yes, no contact | 10.6 µm | no | 5.47% / 6.28% | 127.3 / 106.1 | 1.20 | 6.10% |
| R2 | yes, no contact | 10.6 µm | no | 5.59% / 6.51% | 98.7 / 80.2 | 1.23 | 6.11% |
| O3b_02 | yes, no contact | 7.1 µm | no | 5.08% / 5.96% | 137.2 / 111.4 | 1.23 | 6.12% |
| O3b_01 | yes, no contact | 7.6 µm | no | 5.27% / 6.21% | 126.8 / 99.7 | 1.27 | 6.07% |
| bare, contact off | yes | 10.6 µm | | 5.47% | 127.3 | | 6.10% |
| H2 (check) | no: arms touch between 1.91 and 1.70 mm, crimp stalls at 1.28 mm | 0 | yes, at 1.98 mm | | | | |

Against bare (ring / unit): R2 crush -22% / -24%, O3b_02 +8% / +5%, O3b_01 0% / -6%. The 99.9th-percentile plastic strain after crimping is within 0.3 to 7% of the unit's (0.39 to 0.48 in both), and after expansion within 2 to 13%.

What the numbers mean:

* Crimp. Mirror planes did not hide a collision for the four designs: in the whole ring, with no symmetry imposed and the cylinder's curvature included, neighbouring arms stay 7 to 11 µm apart at 1.1 mm. The finalists are 15 to 19% wider than R2, which uses up about a third of the clearance. The gap falls almost linearly with diameter (`crimp_gap.png`), so neither finalist is close to touching.
* Crush. The ring's crush pressure is higher than the unit's by a similar 20 to 27% for every design, so it is mostly the loading: the ring is squeezed with the whole outer surface held round, like a crimp head, which stops the struts from twisting and tilting, while the unit is squeezed only at its two crown-tip planes. The ranking is unchanged. In the ring O3b_01 equals bare instead of falling 6% short; the standard crown test put O3b_01 at 93.0 and O3b_02 at 97.0 kPa against bare's 92.7.
* Recoil. The ring recoils 0.8 to 0.9 points less than the unit for every design. The ring is curved and its outer surface stays round while released; the unit is flat.
* Contact switched off changes nothing for bare, as expected when arms never touch.

## Files

* `summary.csv`: the table above with strain percentiles, released diameters and how the release was done.
* `ring_<design>.json`: full ring results, with the crimp gap curve and the crush curve. `ring_bare_no_contact.json`: the same without contact. `ring_H2_round_bigfillet_crimp_gap.json`: H2's gap curve (job 1 did not finish, so no recoil or crush).
* `unit_<design>_h0.06_nz1.json`: crown unit at the ring's mesh and load history (with crush to 12%); `unit_<design>_h0.04_nz2.json`: bare and R2 at a 40 µm, 2-layer unit mesh (crush 105.5 and 82.0 kPa, recoil 6.12% and 6.20%), within about 2% of the 60 µm unit.
* `crush_curves.png`: crush pressure against diameter loss, ring and unit. `crimp_gap.png`: closest approach between arms during the crimp.
* Rerun from `cfd/`: `python3 strength/ring_fea.py --design bare --h 0.06 --nz 1 --threads 1 --out <dir>`, `... --reference` for the unit, then `python3 strength/summarize_ring.py results/4_structural/ring_contact` after copying the JSON files in. Job 1 took about 20 minutes per design on one core with a plain release (about twice that where the release had to be ramped and rerun), and the crush job 20 to 25 minutes.

## Caveats

* Coarse mesh, one element layer through the thickness. The comparison with the unit is like for like, but the absolute crush values are not the standard ones (bare 106 kPa in the unit at this mesh and history against 92.7 kPa in the standard crown test, which crimps only to 2.0 mm and expands to 3.5 mm). No ring mesh check was run.
* One ring, no connectors and no neighbouring rings, so ring-to-ring contact at the crowns and non-uniform (dog-bone) expansion along the stent are not covered.
* The crimper and balloon are a prescribed radial displacement of the outer surface, not contact with a crimp head or a folded balloon. It keeps the outer surface round and stops struts from rising out of the cylinder (fish-scaling) while crimped.
* The closest-approach measure skips node-face pairs closer than 20 µm in the undeformed ring, so it cannot see the crown's own inner curve folding shut. CalculiX's contact search covers those faces, and it found no contact for the four designs.
* For bare and R2 the plain release did not converge in the ring and the end-of-expansion reactions were ramped to zero instead; for the finalists the plain release converged.
* Pressure-controlled crush (a uniform pressure ramp on the outer faces) stalled at the load peak, so it was replaced by the displacement-controlled crush above.
