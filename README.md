# Particle-and-grain-tracking
Image processing tool to track particles/grains and measure various indicators
# ACC Particle Tracking & Diffusiophoresis Analysis

MATLAB pipeline for tracking amorphous calcium carbonate (ACC) particles in
time-lapse microscopy images and analysing their motion relative to growing
calcite grains.

## What it does

Given a folder of `.tif` frames from a time-lapse acquisition, the script:

1. **Loads** the image sequence (capped at `nFrames_max` frames).
2. **Detects calcite grains** in every frame (intensity thresholding +
   shape filtering on area, solidity, circularity).
3. **Computes a per-frame distance map** to the nearest grain.
4. **Detects moving ACC particles** via frame differencing, excluding
   pixels that fall on (or near) a calcite grain, and exports a TIFF
   sequence of each grayscale frame with detected ACC particles
   highlighted in red (outline or filled, configurable).
5. **Tracks** ACC particles across frames with nearest-neighbour linking,
   tolerating a few missed frames per track.
6. **Filters tracks** on physically plausible criteria: minimum length,
   maximum step speed, and a maximum coefficient of variation of speed
   (to reject erratic mis-links).
7. **Computes statistics and figures**:
   - Velocity vs. distance to the nearest grain
   - Mean-square displacement (MSD) and the anomalous diffusion exponent α
   - Directionality tests (net bias toward/away from a grain, and
     axial/radial-vs-tangential alignment), split by speed regime
   - Radial velocity distributions and maps
   - Trajectory and velocity-vector overlays
   - Calcite grain growth rates over time

All figures, `.fig` files, and summary text/CSV-like tables are written to
a `PostProcessingData/` subfolder created next to the images.

## Requirements

- MATLAB (developed/tested informally on recent releases; no specific
  minimum version enforced)
- **Image Processing Toolbox** (uses `regionprops`, `bwconncomp`,
  `bwareaopen`, `bwdist`, `imgaussfilt`, `imcomplement`, `imfill`,
  `graythresh`, `strel`/`imdilate`, etc.)

## Input data

- A folder containing a sequence of 16-bit (or similar) `.tif` images,
  one per time point, ideally named so that alphabetical/`dir` order
  matches acquisition order.
- Run the script and select the **first** image of the sequence in the
  file picker; the rest of the folder's `.tif` files are loaded
  automatically.


## Key parameters

All tunable parameters live at the top of the script. The most
experiment-dependent ones:

| Parameter | Meaning | Default |
|---|---|---|
| `dt` | Time between frames (s) | `2` |
| `px2m` | Pixel size (m/px) | `0.18e-6` |
| `MaxDisp` | Max tracking linking distance (px/frame) | `70` |
| `minGrain` / `maxGrain` | Grain area bounds (px²) | `2000` / `60000` |
| `minACC_px` / `maxACC_px` | ACC blob area bounds (px²) | `10` / `400` |
| `grain_margin_px` | Safety margin excluded around grains (px) | `5` |
| `acc_overlay_mode` | ACC highlight style in exported TIFFs: `'contour'` or `'filled'` | `'contour'` |
| `acc_overlay_color` | RGB colour used to highlight ACC | `[255 0 0]` (red) |
| `acc_overlay_thick_px` | Contour thickness in px (only used if `'contour'`) | `1` |
| `v_max_phys` | Max physically plausible ACC speed (µm/s) | `10` |
| `cv_max` | Max coefficient of variation of track speed | `3` |
| `minTrackLen` | Minimum track length kept for analysis (frames) | `3` |
| `nFrames_max` | Cap on number of frames processed | `100` |

A copy of every parameter used for a given run is written to
`PostProcessingData/parameters.txt` for reproducibility.

## Output

```
PostProcessingData/
├── parameters.txt                                  # run parameters
├── ACC_overlay/                                     # per-frame grayscale + red ACC overlay (.tif)
├── Distance_map.png / .fig
├── MSD.png / .fig, MSD_stat.png / .fig
├── Directionality_*.png / .fig                       # All / Slow / Fast subsets
├── Directionality_summary.txt                         # tab-separated stats table
├── Radial_velocity_vs_distance.png / .fig
├── MeanRadialVelocity_vs_Distance_AllGrains.png / .fig
├── Color_mapVelocity.png / .fig
├── Color_mapRadialVelocity.png / .fig
├── Velocity_vectors.png / .fig
├── Velocity_vs_distance.png / .fig
├── TrackedPositions.png / .fig
├── ACC_trajectories.png / .fig
├── Brownian.png / .fig
├── Detections.png / .fig
├── MeanVelocity_vs_Distance_AllGrains.png / .fig
├── CalciteGrowthCurves_Matched.png / .fig
├── CalciteGrowthRates_Matched.txt
└── RadialVelocity_distribution.png / .fig
```

## Notes / known limitations

- Grain-to-grain matching across frames (`matchedGrains`) uses a simple
  nearest-centroid heuristic with a fixed 20 px distance cutoff; it is
  not robust to grains merging, splitting, or moving faster than that
  cutoff between frames.
- ACC detection thresholds (`mean + 4*std` of the differenced/filtered
  image) are dataset-dependent; inspect `Detections.png` and the
  `ACC_overlay/` outputs to confirm the segmentation is reasonable
  before trusting downstream statistics.
- The directionality z-tests assume independent steps; steps from the
  same track are autocorrelated, so p-values should be interpreted as
  indicative rather than strictly rigorous.

## Attribution

Sophie Roman, 2026.
