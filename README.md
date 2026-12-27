# 3D-printed snowboard stomp pads

Storage for printable stomp pad models. One folder per model, print files in its `print` folder.

## master-sloper

Graffiti text "MASTER SLOPER SNOWBOARDER" with grip elements on the letters. **Not print-tested yet.**

Files in [`master-sloper/print`](master-sloper/print):

| File | What it is |
|---|---|
| `TestM_v12`, `TestM_v13` | Letter M only, about 52 × 43 mm. **Print these first** and compare the tips. |
| `OnePiece170_v13` | 170 × 101 × 6.8 mm, latest: narrower tops, about 0.9 mm wide |
| `OnePiece170_v12` | 170 × 101 × 6.6 mm, wider tops, mostly 1.1–1.4 mm |
| `TwoPiece240_v12_LEFT`, `TwoPiece240_v12_RIGHT` | 240 × 143 × 6.8 mm together, printed one at a time |

The 170 fits a 180 × 180 mm plate. [`Original_MasterSloper_120mm_TPU95.3mf`](master-sloper/Original_MasterSloper_120mm_TPU95.3mf) is the 120 mm model everything started from.

**Print settings:** TPU 95A, 0.4 mm nozzle, 0.20 mm first layer, 0.16 mm layers, 4 walls, 50 % infill, flat side down, no supports. Keep the scale at 100 %: the heights are set to land on these layers.

![Peak heights and estimated grip, v12](master-sloper/Heatmap_v12_both_sizes.png)

Heat maps of v12. Left: peak heights. Right: grip estimated from the shape. It ignores snow and is not a measurement.

## Adding and updating models

- New model: add a folder with a `print` folder inside, and a section here.
- New version: raise the number in the file name (v13 → v14). Once a version is print-tested, delete the older ones; they stay in git history.
- Commit straight to `main`.
