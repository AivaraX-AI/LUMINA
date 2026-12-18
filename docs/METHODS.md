# Evaluate registration

Use the scoring environment in [requirements.txt](../requirements.txt). Existing wsireg exports can be evaluated without rerunning registration. Keep original detections and the transformed copies of those same detections. Re-segmenting the output changes the object set and confounds comparisons.

## Batch scoring

```bash
python analysis/ihc_qc.py results/ihc results/ihc_qc.csv --complete-only
python analysis/vectra_qc.py results/vectra results/vectra_qc.csv --source-dir data/vectra_cells
```

Each destination must be new. For a pilot, add `--core "Array_A2"`. The default filters are `--flag-um 2 --min-cells 500`. Set your own thresholds in advance for a new dataset. Record them alongside the CSV.

**IHC.** The scorer searches recursively for core directories containing registered H&E images and emits one row per moving stain. `--complete-only` requires all four registered IHC images. It does not guarantee four paired scores. Omit it for partial runs. New runs list their expected stains in `lumina_run.json`. Legacy folders default to all four stains. If the directory contains separate passes, the scorer uses the last setup file by sorted name that lists the corresponding stain. Check that the exported H&E grid is consistent between passes.

**Vectra.** Supply a parent folder with one immediate subdirectory per core. One row represents DC relative to Immune. The reference remains the original Immune detection set. The moving set consists of raw and transformed DC cells. New runs record paths in `lumina_sources.json`. Legacy runs use the setup YAML and look for matching original cell files in the core directory or `--source-dir`.

## Expected exports

The readers target the filename conventions used by the supplied wsireg workflows. Here `K` denotes the project name and `M` a moving IHC stain. Keep the setup file ending in `configuration-setup.yaml`.

| Image | Registered image | Corresponding cells |
|---|---|---|
| H&E | `K-he_registered.ome.tiff` | `K-he_gjson-he-registered.geojson` |
| IHC | `K-M_to_he_registered.ome.tiff` | `K-M_gjson-M_to_he-transformed_shapes.geojson` |
| DC | `K-DC_to_Immune_registered.ome.tiff` | `K-DC_cells_gjson-DC_to_Immune-transformed_shapes.geojson` |

Use trusted run configurations. The readers follow local paths in those files. IHC looks for source cells in nearby `core_gjson` folders before using configured locations. Audit file identities if relocating a project. If a backend writes different names or schemas, check one folder before adapting the readers.

## What the score measures

The [shared metrics](../analysis/metrics.py) use the area centroid of each outer cell polygon. GeoJSON may be a feature list or FeatureCollection. Each cell needs a single-ring Polygon and a cell label such as `objectType: cell`, `object_type: cell` or a legacy PathCellObject identifier. Source coordinates use configured µm per pixel. Registered coordinates use X and Y spacing from OME metadata. Inspect missing or degenerate polygons, incompatible calibration and changes in cell counts.

For sets A and B in micrometers, find the nearest point in B for each point in A and repeat in reverse. Pool **all** squared distances, weighting each detected cell equally.

```text
RMS(A,B) = sqrt((sum of squared A-to-B distances + sum of squared B-to-A distances)
                / (number of cells in A + number of cells in B))
delta_um = after_rms_um - before_rms_um
```

The original comparison uses the raw core grids, with their origins treated as coincident. The after comparison uses the registered grid. Any rotation or crop change can affect this difference. Matching is many-to-one and recomputed at each stage. Consecutive sections may contain different cells.

| CSV fields | Interpretation |
|---|---|
| status, detail | `paired` has both scores. `post_only` has only a registered score. `no_registered_cells` or `error` requires inspection. Missing changes remain blank. |
| n_he, n_ihc or n_immune, n_dc | Detected cell counts on each side |
| before_rms_um, after_rms_um | Original and final nearest-neighbor RMS distances in µm |
| delta_um, flag | Positive values indicate increased distance. By default only increases strictly greater than 2 µm are flagged. |
| sparse | By default fewer than 500 cells in either field. The row is retained. |
| before_um2, after_um2 | Mean squared distances in µm² |
| reduction_um2 | Legacy field for compatibility. It subtracts after from before in µm², so its sign is opposite to delta_um. |

Inspect the final score and overlay as well as the change. A large decrease can leave a high residual. A small change may reflect an initially aligned pair or a transform that barely moved the tissue. Dense detections can mask poor alignment, and sparse detections can inflate distances. Flags prioritize review and do not classify accuracy.

## Optional mask evaluation

For comparable binary masks, calculate the Dice coefficient as twice the intersection divided by the sum of the foreground sizes.

```bash
python analysis/mask_qc.py demo-output/reference_mask.png demo-output/query_mask.png demo-output/aligned_mask.png
```

Supply single-plane masks with background 0 and foreground 1 or 255. All three must already share the same dimensions, physical sampling and origin. Use nearest-neighbor interpolation when resampling labels. The command checks shape and values but cannot infer whether origins match. Two empty masks are undefined. This score measures overlap of the structures you segmented. A positive `delta_dice` indicates increased overlap. The demo uses point masks and a known shift.

[Inspect and re-score a correction](REVIEW.md)
