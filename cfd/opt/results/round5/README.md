# Round 5: optimizer rerun with thickness and arm width, and denticle-shaped struts

Work by Blobbert (Aditya's agent) on 26 to 28 December 2026, branch `blob/round5-optimizer-2026-12-26`. Rounds 1 to 3 ran on the strength model with the crown-tip fault and never varied thickness or arm width. Round 4 fixed the model and added both, but its shapes were chosen by hand. This round runs the optimizer on the fixed model with both as variables.

## Optimizer

* Variables: crown width (95 to 140 µm), mid-arm width (70 to 140 µm), thickness (60 to 100 µm), shoulder radius (0 to 50 µm). No tapers or fillets.
* Rules, all against bare on the fixed model: crush at least equal; crimp strain, expansion strain, balloon pressure and metal at most +10%; crimps to 1.1 mm.
* Models (`opt/round5_model.py`): Gaussian processes on 36 round 4 strength results (52 after batch 1; leave-one-out error for crush 0.45 points), and a platelet model that is linear in the wetted section perimeter plus a Gaussian process on the remainder (1.4% leave-one-out error on the nine designs with fixed-model seeds).
* Batch 1 (`opt/round5_propose.py`, qLogNEHVI on platelets and crush): 16 shapes, crown and crimp tests only. All crimp to 1.1 mm. Five pass every rule. The search went to 60 to 77 µm thick struts with 127 to 139 µm crowns.
* From batch 2 crowns stop at 125 µm. The crown arc has a 75 µm centreline radius, so the slot inside it is 150 minus the crown width: 11 µm at 139 µm, 25 µm at 125 µm. A laser kerf is roughly 20 to 50 µm (a supplier guide's figure, not checked with a stent maker).
* Batch 2 (qLogNEI, fewest platelets with predicted crush at least 3% over bare): three shapes with full medium-mesh flow, crown and crimp tests and 8 platelet seeds.

| Shape | Crown, arm, thickness, shoulder (µm) | Crush | Crimp strain | Balloon pressure | Slow-flow area | Platelets vs bare (95% CI) | vs TVW120_90 (95% CI) |
|---|---|---|---|---|---|---|---|
| R5_203 | 125, 101, 74, 39 | +3.4% | +6.2% | +2.3% | −43% | −35.6% (−37.5 to −33.6) | −8.2% (−11.5 to −4.8) |
| R5_202 | 125, 100, 71, 30 | +4.9% | +7.6% | +3.3% | −42% | −35.3% (−37.2 to −33.4) | −7.9% (−11.2 to −4.4) |
| R5_201 | 125, 88, 70, 24 | +3.9% | +6.3% | +2.9% | −40% | −34.8% (−37.6 to −32.0) | −7.2% (−11.4 to −2.8) |
| TVW120_90 | 120, 90, 85, 38 | +8.8% | +0.5% | +8.6% | −31% | −29.8% (−32.1 to −27.4) | |

The three cannot be told apart on platelets. The models had predicted −39 to −41%, so they were 4 to 6 points too optimistic. After refitting, the best pick with crush at least +3% and crowns up to 125 µm is R5_203 itself (predicted −36%), so the search has converged for these rules. With no crush margin the prediction is about −39%.

### R5_203 checks (27 December)

* 5 µm mesh, 10 seeds (references 15): platelets −32.1% vs bare (95% CI −34.9 to −29.3) and −10.3% vs TVW120_90 (−13.9 to −6.6). Slow-flow area −41% vs bare, against −28% for TVW120_90.
* Whole ring with contact (40 µm, 2 layers): crimps to 1.1 mm with no contact, closest gap 13.1 µm. Ring crush 184.0 kPa, +0.6% vs bare (182.8), against +5.6% for TVW120_90. Recoil 5.7%.
* Fatigue (vessel mode): safety factor 2.10 at the worst 0.1% of metal, against 2.23 for bare and 2.19 for TVW120_90.
* Tolerance (`R5t_*`): every variant crimps to 1.1 mm. Crush falls below bare's with crowns 2.5 µm narrower (−1.4%), 5 µm thinner (−5.0%), shoulders 5 µm larger (−0.9%), crowns and arms both 2.5 µm narrower (−1.9%) and 2.5 µm lost from every face (−16.5%). 5 µm thicker breaks the balloon-pressure rule (+10.4%).

R5_203 has the fewest platelets of any shape checked on the 5 µm mesh, but it has almost no strength margin in the ring and little tolerance.

### Batch 3: a sturdier version (27 December)

Three shapes proposed with predicted crush at least 6% over bare, crown and crimp tests only, plus five off-size versions of R5_301 (`R5u_*`). R5_301 has 125 µm crowns, 86 µm arms, 76 µm thickness and 34 µm shoulders.

| Shape | Crush | Crimp strain | Balloon pressure | Passes every rule |
|---|---|---|---|---|
| R5_301 | +6.5% | −0.1% | +6.1% | yes |
| R5_301, crowns −2.5 µm | +1.8% | +2.1% | +1.6% | yes |
| R5_301, crowns −5 µm | −2.9% | +0.4% | −2.9% | no |
| R5_301, thickness −5 µm | −1.5% | +0.7% | −1.8% | no |
| R5_301, shoulders +5 µm | +2.7% | −0.5% | +2.6% | yes |
| R5_301, 2.5 µm off every face | −13.3% | −0.6% | −12.7% | no |
| R5_302 (125, 75, 75, 26) | +6.4% | −2.3% | +6.5% | yes |
| R5_303 (124, 72, 78, 28) | +6.7% | −5.1% | +7.3% | yes |

### R5_301 checks (28 December)

* 5 µm mesh, 10 seeds (references 15): platelets −28.8% vs bare (95% CI −31.4 to −26.2) and −5.9% vs TVW120_90 (−9.2 to −2.5, p = 0.002). Slow-flow area −35% vs bare. It has 4.9% more platelets than R5_203 (p = 0.045), where the model had predicted about 1 point of difference. It was not run on the medium mesh.
* Whole ring with contact: crimps to 1.1 mm with no contact, closest gap 11.5 µm. Ring crush 188.6 kPa, +3.1% vs bare. Recoil 6.0%.
* Fatigue: safety factor 2.19 at the worst 0.1% of metal, the same as TVW120_90.

| 5 µm mesh and ring | TVW120_90 | R5_301 | R5_203 |
|---|---|---|---|
| Platelets vs bare | −24.4% | −28.8% | −32.1% |
| Ring crush vs bare | +5.6% | +3.1% | +0.6% |
| Crown crush vs bare | +8.8% | +6.5% | +3.4% |

The three shapes trade platelets against strength. R5_301 is the recommended compromise. The robustness checks TVW120_90 has (hyperemia, Newtonian blood, embedding depth) have not been run on it.

R5_115 (139, 71, 62, 32 µm) was meant to test the platelet model on very thin struts. Its flow is solved, but its seeds were stopped to stay under the day's spending cap. Slow-flow area is 1.62 mm² (−52% vs bare). The flow fields were not kept, so platelet seeds would need the medium flow solved again.

## Denticle-shaped struts

Relief carved into TVW120_90 (`denticle_relief_um` in `pipeline/geometry.py`, same shape in `strength/crown_fea.py`), so nothing is thicker than the smooth strut.

* `R5D_groove`: one groove 12 µm deep and 30 µm wide, 25 µm in from each strut edge. The grooves are concentric arcs around every crown and leave three ridges.
* `R5D_scale`: ten overlapping scales per ring length (111 µm each) that climb 15 µm downstream and drop at a swept trailing edge.
* `R5D_both`: both.

Strength ran on a finer mesh (h 10 µm, 4 layers) with bare and TVW120_90 repeated on it. Flow ran on the 5 µm mesh (fine5) with 8 seeds; the references have 15.

| Design | Crush | Crimp strain | Passes every rule | Wetted area vs TVW120_90 | Platelets vs bare (95% CI) | vs TVW120_90 (95% CI) |
|---|---|---|---|---|---|---|
| TVW120_90 | +9.3% | +0.8% | yes | | −24.4% (−26.2 to −22.5) | |
| R5D_groove | +4.3% | +2.4% | yes | +3.9% | −21.2% (−23.9 to −18.5) | +4.2% (+0.8 to +7.6) |
| R5D_scale | −2.7% | −2.8% | no, crush | −3.5% | −27.2% (−30.4 to −24.0) | −3.8% (−7.9 to +0.3) |
| R5D_both | −8.2% | −2.9% | no, crush | not computed | −23.6% at 1.58 s | +4.6% at 1.58 s |

* The platelet change matches the change in wetted area for the grooves and the scales. Platelets per mm² are the same as on the smooth strut to within 1%, so the texture itself has no measurable effect here.
* The scales have fewer platelets because carving them makes the strut thinner on average. That also costs 12 points of crush. A smooth thinner strut (R5_203) gets a larger gain and keeps its strength.
* `R5D_both` was stopped at 1.58 of 1.8 s to stay under the spending cap. Its numbers come from the seed logs (`logs/dboth/`), compared with the references at the same time.
* The grooves are about ten times wider than a platelet. The model treats platelets as points with a 3 µm reaction layer, so it says nothing about textures near platelet size (about 1 to 5 µm).

## Files and cost

`summary_platelets.csv` (from `tools/round5_summary.py`), `strength/`, `crimp/`, `strength_h10/`, `crimp_h10/`, and `logs/`. Job lists are in `tools/round5_jobs.py`; the worker script is `tools/round5_worker.sh`. Seeds are in `results/3_lad_waveform/fixed_model_medium/R5_*` and `mesh_convergence/platelets/fine5/R5D_*`. Seeds marked failed in the logs were cancelled for cost, except `strength_R4_TVW120_90`, which failed on a missing design entry and was rerun. Cost: about $73 of cloud compute on 26 December and about $18 on 27 December and about $16 on 28 December.
