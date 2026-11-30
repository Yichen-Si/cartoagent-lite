# Burst draw: a worked example of one Dataset's values

Moved here on 2026-11-30 from the appendix of `skills/cartoscope-burst-draw/SKILL.md`, so that the skill names no
Dataset. These numbers are calibration results of one Dataset, not constants of the module. They let a returning
session on the same Dataset skip measuring `cal` and fitting the drift. Do not copy them into `js/`, and do not use
them on another Dataset or after the Catalog was rebuilt without checking them with fresh reference ROIs (step 3 of
the skill).

Dataset: `xenium-prime-mouse-pup-ffpe-v2-20251221` (registry key `t18` in `data/catalogs.json`, zoom 18).

```
cal   = { scale: 9.0e-6, offX: 0.000034, offY: 0.0002425 }
fitDx = { a: 3.7757,  b_sx: -0.001872,   c_sy:  0.0000002 }   # X drift, about f(sx)
fitDy = { a: 26.966,  b_sx: -0.0000004,  c_sy: -0.001874  }   # Y drift, about f(sy)
```

Where the numbers came from: `cal` was measured near spatial Y about 14400, X about 2000; the drift fits came from
about 5 reference ROIs over spatial X 1600 to 1900 and Y 13400 to 13800, and were reproduced 400 µm away to 4 or more
significant figures. Raw drift before correction: X 0.3 to 0.8 µm, Y 1.1 to 1.7 µm. Residual after correction: under
0.001 µm. Every existing ROI of the Dataset uses `zoomLevel: 18`.
