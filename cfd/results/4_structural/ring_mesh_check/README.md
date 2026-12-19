# Whole-ring mesh check: 40 µm, 2 layers against 60 µm, 1 layer

Run by Blobbert on 16 December 2026. This folder repeats the whole-ring contact test from `../ring_contact/` for bare and O3b_02 on a finer mesh, which that folder listed as missing.

Short answer: the ring results hold on the finer mesh. Both designs still crimp to 1.1 mm without arms touching, and O3b_02 is still stiffer than bare in crush (+6.1%, against +7.8% on the coarse mesh). Crush values fall 4 to 6% with refinement.

## Model

Same model and load history as `../ring_contact/` (`strength/ring_fea.py`: crimp 3.2 to 1.1 mm, expand to 3.4 mm, release, then a displacement-controlled 12% crush read at 10%). Contact between neighbouring arms, penalty 10^7 MPa/mm. Only the mesh changes: 40 µm in-plane elements and two 10-node tetrahedron layers through the thickness, about 155,000 nodes per ring (the coarse ring had about 53,000). The crown unit was run at the same mesh (`--reference`) for the like-for-like ratio.

Commands, from `cfd/`, with `CCX_TIMEOUT_S=36000`:

```
python3 strength/ring_fea.py --design bare --h 0.04 --nz 2 --threads 1 --out <dir>
python3 strength/ring_fea.py --design O3b_02 --h 0.04 --nz 2 --threads 1 --out <dir>
python3 strength/ring_fea.py --design bare --h 0.04 --nz 2 --threads 1 --reference --out <dir>
python3 strength/ring_fea.py --design O3b_02 --h 0.04 --nz 2 --threads 1 --reference --out <dir>
```

Run time on one core: bare 2.0 h (crimp job) plus 2.2 h (crush job), O3b_02 3.0 h plus 2.6 h. The unit runs took 2 to 3 minutes. Both rings released with the plain release; neither needed the ramped one.

## Results

| | bare, 60 µm × 1 | bare, 40 µm × 2 | O3b_02, 60 µm × 1 | O3b_02, 40 µm × 2 |
|---|---|---|---|---|
| Ring reaches 1.1 mm | yes, no contact | yes, no contact | yes, no contact | yes, no contact |
| Closest approach between arms at 1.1 mm | 10.6 µm | 10.7 µm | 7.1 µm | 6.6 µm |
| Ring crush at 10% | 127.3 kPa | 122.1 kPa | 137.2 kPa | 129.6 kPa |
| Unit crush at 10% | 106.1 kPa | 104.9 kPa | 111.4 kPa | 108.5 kPa |
| Ring / unit crush | 1.20 | 1.16 | 1.23 | 1.19 |
| Ring recoil | 5.47% | 5.35% | 5.08% | 4.85% |
| Ring foreshortening | 6.10% | 6.20% | 6.12% | 6.27% |
| Ring strain after crimp, 99.9th percentile | 0.39 | 0.40 | 0.41 | 0.43 |
| Ring strain after expansion, 99.9th percentile | 0.69 | 0.81 | 0.84 | 0.88 |

* Crimp: the gap at 1.1 mm barely moves with refinement (bare +0.1 µm, O3b_02 -0.5 µm). CalculiX's contact search found no contact in either ring.
* Crush: refinement lowers the ring's crush by 4.1% for bare and 5.5% for O3b_02, and the unit's by 1.1% and 2.6%. O3b_02 against bare goes from +7.8% to +6.1% in the ring and from +5.0% to +3.5% in the unit. The ranking does not change. The ring still reads 16 to 19% above the unit, from how it is squeezed (see `../ring_contact/README.md`).
* Strain after expansion rises with refinement, by 18% for bare (0.69 to 0.81) and 4% for O3b_02 (0.84 to 0.88). An earlier version of this table showed O3b_02's crown-unit strains (0.44 and 0.97) in the 60 µm column; the ring values are in `../ring_contact/ring_O3b_02.json`. This is the crown-tip hot spot, which is mesh-sensitive in every model so far, so it is not used to rank designs.

## Files

* `ring_bare_h0.04_nz2.json`, `ring_O3b_02_h0.04_nz2.json`: full ring results with the crimp gap and crush curves.
* `unit_bare_h0.04_nz2.json`, `unit_O3b_02_h0.04_nz2.json`: crown unit at the same mesh and load history.

## Caveats

Two mesh levels only, so this is a convergence check, not a converged value: crush may drop a few percent more on a finer mesh. The other caveats in `../ring_contact/README.md` still apply (one ring, no connectors, prescribed radial displacement in place of a crimp head or balloon).


The table is rebuilt by `python3 tools/build_tables.py ring_mesh_check` (from `cfd/`), which writes `summary.csv`.

## With the crown-tip snap fix (18 December 2026)

Everything above used the crown builder before the 18 December fix, which also left the outer half of every crown-tip cut unmerged between neighbouring units in the ring. The 40 µm, 2-layer ring was rerun with the fix twice: on branch `blob/new-designs-2026-12-18` (`../ring_round4/`: bare 182.8, R2 147.2, O3b_02 207.3, TVW120_90 193.0 kPa) and again here (`opt/jobs_snapfix_ring_fat.txt`, files in `snapfix_40um/`). The second run reproduced bare exactly (182.8 kPa, closest gap at 1.1 mm 15.6 µm, recoil 6.09%) and O3b_02's crimp exactly (gap 12.2 µm, recoil 5.68%); its O3b_02 crush step was stopped half-way as redundant. Crown-unit references at the same mesh: bare 160.6, O3b_02 177.8 kPa. The 60 µm ring was not rerun with the fix, so the 60 against 40 µm comparison above has not been repeated on the corrected model.
