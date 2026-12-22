# Master Sloper stomp pad

A 3D-printed snowboard stomp pad: graffiti text "MASTER SLOPER SNOWBOARDER", 120 × 71 mm, with a Voronoi grip texture on the letters.

**Print files (v12, latest):**

| File | Size | Notes |
|---|---|---|
| [`OnePiece170_v12`](models/OnePiece170_v12_MasterSloper.stl) | 170 × 101 × 6.6 mm | one print, fits a 180 × 180 mm plate |
| [`TwoPiece240_v12_LEFT`](models/TwoPiece240_v12_LEFT_MasterSloper.stl) + [`RIGHT`](models/TwoPiece240_v12_RIGHT_MasterSloper.stl) | 240 × 143 × 6.8 mm together | print one at a time; the seam runs between the letters |

Status: v12 is not print-tested yet. Do not resize it in the slicer: that moves the heights off the print layers.

![v12 heat maps](docs/Heatmap_v12_both_sizes.png)

Earlier 120 mm version: [`models/Voronoi_v9_MasterSloper_120mm.stl`](models/Voronoi_v9_MasterSloper_120mm.stl)

## Printing

| Setting | Value |
|---|---|
| Printer | Bambu Lab A1 mini, 0.4 mm nozzle, single filament |
| Material | TPU 95A (Bambu TPU 95A HF profile) |
| First layer | 0.20 mm |
| Other layers | 0.16 mm (keep this: letter tops and peaks are designed to end on these layers) |
| Walls / infill | v12: 4 walls, 50 % infill (v9 was set up for 2 walls, 15 %) |
| Orientation | as imported, flat side down, grip up |
| Size | see the table above (v9: 119.8 × 71.1 × 5.81 mm) |

Tip: test-print one letter first (cut the model in Bambu Studio) to check the small flat peak tops.

## Folders

| Folder | What is in it |
|---|---|
| `models/` | v12 print files, the 120 mm v9, and the clean-letters base model (v7) |
| `source/` | The original model (STL and Bambu 3MF project) |
| `scripts/` | Python scripts that build the models, maps and grip heat map |
| `data/` | Height data the scripts read |
| `viewer/` | Interactive viewer page (height map, layers, grip heat map, drawing tool) |
| `docs/` | v12 heat maps, layer diagram, grip comparison, preview of the v9 grip change |

## Layers of v9 (heights as printed)

| Layer | Name | Height |
|---|---|---|
| L1 | Base plate | 0 – 1.15 mm |
| L2 | Outer rim | 0.3 – 1.1 mm |
| L3 | Middle layer (between letters) | 1.1 – 1.5 mm |
| L4 | Hole floors (inside small letter holes) | 1.75 mm |
| L5 | Letter wall (steep lower side) | 1.5 – 2.7 mm |
| L6 | Letter shoulder (upper side) | 2.7 – 4.04 mm |
| L7 | Letter top (flat) | 4.04 mm |
| L8 | Grip elements | 4.04 – 5.80 mm |

See `docs/Layers_L1-L8_side_cut.svg`.

## Version history

| Version | What changed |
|---|---|
| Original | Letters with small pyramids (~0.8 mm), 2.3 mm base |
| v1 TallPyramids | Taller pyramids |
| v2 ThinBase | Base plate halved to 1.15 mm |
| v3 | Rejected (broke the small B) |
| v4 Try2Pyramids | All original pyramids kept, 2.5× taller |
| v5–v6 | Pyramids removed, letter tops levelled |
| v7 CleanLetters | Clean letters: level tops, clean edges, no grip. Base model for the grip. |
| v8 Voronoi | 342 Voronoi grip elements (each at least 1.2 mm wide and 4.5 mm²) |
| **v9 Voronoi** | 389 elements; grip starts an even 0.3–0.4 mm inside each letter top; one row of elements along every letter edge; true pyramids with 0.36 mm flat tops; letter tops at 4.04 mm and peaks at 5.80 mm so both end on print layers; faces at most 60° |
| v10 EvenGrip | 120 mm preview: bigger elements at mostly one height (2.4 mm), letter tops lowered to 3.24 mm |
| v11 | Bigger sizes, 170 mm in one piece and 240 mm in two, with grip rebuilt for each size |
| **v12** | v11 with sharp tips blunted: every tip at least 0.9 mm wide. 170: 156 elements, 111 at full height (3.36 mm). 240: 151 elements, 143 at full height (3.52 mm) |

## Grip heat map

`docs/GripCompare_Original_v8_v9.png` scores how well each spot grips a boot (0–100): how deep a boot sole sinks in there (body weight spread over the high points) times how much the faces push back when the boot slides, averaged over 16 directions. It is an estimate from the shape, not a lab measurement. Known limits: it ignores snow and scores wide flat tops too high, so do not read it as proof that one design grips better.

| | Original | v8 | v9 |
|---|---|---|---|
| Average grip where the boot touches | 46 | 55 | 58 |
| Weakest direction | 44 | 49 | 53 |

## Rebuilding

The scripts were run from one working folder that held the `data/` files. To rebuild v9: `grip2.py all 60 150`, then compose the printed heights and run `build.py <out.stl> 500000` (needs `numpy scipy scikit-image scikit-learn trimesh fast_simplification`). Main settings are at the top of `grip2.py`: cell size 9 mm², edge margin 0.4 mm, minimum width 1.2 mm, minimum area 4.5 mm², maximum face angle (argument, 60°).

The viewer's 3D views load models from Claude's artifact storage, so outside Claude only the 2D maps work.

The v12 scripts are in `scripts/v12/`. They are working scripts kept for reference: they expect intermediate files from one working folder, some of which are not in this repository.
