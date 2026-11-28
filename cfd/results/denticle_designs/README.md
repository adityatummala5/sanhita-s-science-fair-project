# Denticle designs: Sanhita's CAD, D3 short, D4 dense

These are the exact geometries used in the CFD and platelet runs (`results/platelet_comparison/`). Each one is cut from `geometry_out/<design>.stl`. To regenerate everything from `cfd/` (~1 min):

```bash
xvfb-run -a python3 render_designs.py
```

All three are shown on the same 0.42 mm straight strut segment of ring 1, together with the bare 100 µm stent for scale. Everything is at **true scale**.

## Files

| File | What it shows |
|---|---|
| `designs_3d.png` | 3D render of the same strut segment for each design, coloured by height above the bare strut. The red arrow is the blood-flow direction. |
| `single_denticle.png` | One denticle per design, in four views: 3D close-up, top view from the lumen, a cut along the strut, and a cut across it |
| `profiles.png` | All designs overlaid: the crest line (highest point across the strut) and a cut along the strut centreline |
| `turntable_<design>.gif` | The strut segment rotating through 360° |
| `<design>_strut_patch.stl` | The strut segment as a watertight STL. Units are mm. x = along the strut (downstream), y = across, z = toward the lumen (0 = bare strut surface). |
| `<design>_single_denticle.stl` | One denticle on a short piece of strut, in the same frame. The D3 and D4 ones are the exact template from `pipeline/geometry.py` on a flat block. |
| `design_specs.csv` | Dimensions and shape statistics (below) |

The STLs open in any CAD or mesh viewer: Fusion 360, Onshape, MeshLab, or Windows 3D Viewer.

## Specifications

| | **Sanhita's denticles** | **D3 short** | **D4 dense** |
|---|---|---|---|
| Source | Her CAD (`cad models/…/stent_denticle_CFD_sector.zip`), measured | Parametric: D1 template with height 25 µm | Parametric: D1 template with spacing 65 µm |
| Height above strut | **42.5 µm** | **25 µm** (24.3 µm measured) | **43 µm** (41.8 µm measured) |
| Footprint, length × width | 90 × 72 µm | 100 × 70 µm | 100 × 70 µm |
| Spacing along strut | 86 µm (separate crowns) | 85 µm (slightly overlapping, since each is 100 µm long) | **65 µm (strongly overlapping)** |
| Riblets | Irregular crown with an arrowhead outline and side fins | 3 per denticle | 3 per denticle |
| Orientation | Long axis about 13° off the strut, toward the flow direction (the flow is 23° off the strut). Weakly defined, because the crown is nearly as wide as it is long. | Along the strut | Along the strut |
| Denticles in the 120° sector | about 174 (same spacing as D1) | 174 | 228 |
| Strut top covered (seen from the lumen) | 49% | 63% | 70% |
| Denticle surface area | 1.89 mm² | 1.31 mm² | 1.95 mm² |
| **Undercut surface** (faces pointing back toward the artery wall) | **27%** | 0% | 0% |
| Surface facing upstream | 18% | 9% | 12% |
| Total strut volume (bare = 0.1345 mm³) | 0.1483 mm³ | 0.1466 mm³ | 0.1585 mm³ |

## How the designs differ, and why it matters

- **Sanhita's denticles are mushroom-shaped.** Each one is a crown sitting on a narrow stalk, with gaps between neighbouring crowns. This is clear in the along-strut cut in `single_denticle.png` and in `profiles.png`. It is closer to a real shark denticle, whose crown sits on a pedicel. It is also the only design with undercuts.
- **D3 and D4 are solid bumps.** They are shield-shaped heightfields: blunt upstream end, pointed downstream end, three riblets. They have no overhangs, because the parametric generator raises the surface but cannot fold it back.
  - **D3** is the same footprint as D1, at 25 µm instead of 43 µm.
  - **D4** is the full 43 µm height, packed at 65 µm so that neighbouring denticles overlap into a continuous scaly ridge.
- **This shape difference is the leading explanation for the platelet results.** In `results/platelet_comparison/`, Sanhita's design gave about 2× the platelet adhesion of a bare strut of the same height, while D4, at the same height, gave less. Her crowns also have steeper upstream faces (18% vs 9–12%), and her stent surface had the lowest shear stress of the three. It is not yet proven which of these features is responsible. A parametric denticle with an undercut would test it directly.

## Notes

- "Height" means height above the 100 µm bare strut's luminal surface, toward the vessel centre.
- Sanhita's dimensions come from the mesh:
  - **Spacing:** the repeat distance of the height profile along the strut. The same method gives 84 and 64 µm for D3 and D4, against design values of 85 and 65.
  - **Footprint:** the crown nearest the centre of the segment, as seen from the lumen.
- In her close-up, the small pieces at the edges are fins of the neighbouring crowns, which overlap this one when seen from above.
- Her CAD was cleaned for the CFD: inside-out normals fixed, the 64 bodies merged, and 3 loose fragments removed. Otherwise it is unchanged. See `geometry_out/student_sector.json`.
