# Prepare core images and detections

Each source image needs a stable array identifier, a position on that array and a panel label. Pair only corresponding cores. An A1 on another array is a different sample.

## From a QuPath brightfield project

Open a slide with a TMA grid. For centroid evaluation, create cell detections using a protocol appropriate to that slide. Inspect segmentation and missing-core labels before export.

1. In the script editor, open [export_cores.groovy](../preparation/export_cores.groovy). Set `slide` to a common array name and `stain` to the current panel. Run once per image. Use a different array name for every distinct TMA.
2. Inspect the TIFFs in `lumina/<slide>/core_tiffs` and matching cell GeoJSONs in `core_gjson` under the project directory. The script exports full-resolution rectangular crops, skips missing or out-of-bounds cores, and stops on existing output names.
3. Check a crop against its polygons. The exporter subtracts the integer crop origin from each outer cell ROI, including cells below annotations. It creates new objects without nuclear polygons, classifications or measurements. The source hierarchy is unchanged. A core without cells produces only an image.

The script is optional. Pilot it on a copy of one project and check the image writer and GeoJSON fields against your QuPath version. Vectra users can start with individual component images and matching core-relative polygons.

## Build a manifest from files

Point the builder at a directory of source files. It searches subdirectories and writes a new folder. The pixel sizes here illustrate two acquisitions. Verify your images before using them.

```bash
python registration/prepare.py ihc data/brightfield data/ihc-jobs --pixel-um 0.2517
python registration/prepare.py vectra data/fluorescence data/vectra-jobs --pixel-um 0.4967
```

| Input | Example filename | How matching works |
|---|---|---|
| Brightfield | `Array_H&E_2-A.tiff` | A-2, 2-A and A2 normalize to A2. Labels include he, H&E, CD8, CTNNB1, p38 and phos p38. |
| Fluorescence | `Array Immune_Scan1_Core[1,2,A]_[130,400]_component_data.tif` | Pair with the DC file by identical array prefix and position A2. Scan coordinates may differ. Only the illustrated first grid is recognized. |
| Cells | `Array_CD8_A-2.geojson` | Match the image stem. Vectra also accepts the full TIFF filename followed by ` - resolution #1cells.geojson`, optionally prefixed by the slide and panel name. |

Check **cores.inventory.csv** for ignored files, missing partners and duplicate matches. Ambiguous cores are excluded. A core absent from every file cannot be discovered. Check against your expected grid. **cores.manifest.csv** contains the included images with absolute paths and zero initial rotations. Inspect it before using it.

- For an H&E reference and a subset of stains, pass `--allow-partial` during preparation and registration. For images without polygons, add `--images-only` at both steps.
- To supply known slide orientations, pass `--rotations path/to/rotations.csv` using the [example schema](../examples/rotations.csv). This sets one angle per slide and panel. Unlisted images use zero. Verify the visual orientation for each slide. The example angle is illustrative.
- If the scans have different array aliases, multiple grids, mixed spacing or other naming conventions, write the manifest directly.

## Manual manifest

Use [ihc.csv](../examples/ihc.csv) or [vectra.csv](../examples/vectra.csv). One row represents one image. Quote CSV fields containing commas, especially acquisition filenames.

| Column | Meaning |
|---|---|
| core | Stable key such as Array_A2. Use letters, digits, spaces, underscores, dots or hyphens. Start with a letter or digit. |
| panel | Exact label `he`, `cd8`, `ctnnb1`, `p38`, `phos_p38`, or the Vectra labels `Immune`, `DC` |
| image | Core TIFF path, absolute or relative to this manifest |
| cells | Corresponding source cell GeoJSON on that image grid. Optional in image-only mode. |
| pixel_um | Positive, isotropic µm per pixel for this image |
| rot_cc | Counterclockwise preprocessing rotation in degrees. Supply zero for a pre-oriented image. |

Include unique paths per panel within each core. For Vectra centroid evaluation, keep Immune and its polygons pre-oriented together with `rot_cc=0`. On an image with already cropped pixels, do not subtract the slide offset a second time.

[Run automated registration](REGISTRATION.md)
