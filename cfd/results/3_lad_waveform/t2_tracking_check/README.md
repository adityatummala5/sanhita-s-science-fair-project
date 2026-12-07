# T2 platelet tracking check

Short platelet runs (0.45 s of simulated time, steady mean flow on the coarse mesh, seed 1, parcel weight 32.7 platelets as in the full runs) made with `tools/platelet_tracking_check.py` on 7 December 2026, to find why T2 showed about 10 times the adhesion of every other design.

## Cause

`pipeline/platelets.py` measured a platelet's distance to the struts as `(x - q) . n`, with `q` the nearest sampled point of the strut surface and `n` its face normal. That is the distance to the face's plane, which is only the distance to the surface over the face. Past a convex edge it is wrong. At T2's crest, where its two 60 µm tapers meet in a ridge of about 80 degrees, it put blood 10 to 30 µm above the ridge inside the strut or inside the 3 µm reaction layer. A step that ended "inside" was undone, so platelets carried up to the crest were held there, each step counted as in the reaction layer, until they stuck. At bare's square corners the same error counts a 3 µm thick slab beyond each edge as reaction layer.

## Fix

Past an edge (the platelet lies more than 3.75 µm to the side of its nearest surface sample) the distance is the distance to that sample, signed by the mean normal of the 8 nearest samples (`Surface`, `surface_distance="edge"`). A step that ends inside a strut is mirrored off the strut surface instead of undone (`wall_mode="reflect"`). `surface_distance="plane"` with `wall_mode="stay"` is the old model.

## Results

| Design | Old model (plane, stay) | Edge distance only (edge, stay) | Reflection only (plane, reflect) | Fixed model (edge, reflect) |
|---|---|---|---|---|
| T2 | 2,750 platelets; 8.8 million steps held at a strut | 98 | 327 | 65 |
| bare | 717 | | | 130 |
| R2 | 391 | | 228 | 228 |

Old-model T2 had 4,669 free parcels held 50 or more steps at the end of the run, against 29 for R2, and 63 of its 84 adhered parcels stuck while held (median 369 steps held). With the edge distance the holding stops (38,000 held steps, as for R2).

The fix lowers every design, not only T2: bare's count fell by about 5 times, mostly on the strut sides (587 to 65 platelets), and R2's by about 40%. The counts after the fix are 2 to 7 parcels per run, too few to rank designs. Earlier platelet comparisons, including the 38 to 47% reduction of faired designs against bare, were made with the old model and need rerunning with the fixed one.
