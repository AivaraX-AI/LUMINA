# Review and re-score a pair

## HTML viewer

Download and open [LUMINA-Viewer.html](../viewer/LUMINA-Viewer.html) in a modern browser. The self-contained page processes files locally. A current Chromium-based browser is recommended. The interface includes a synthetic example under **Try demo**.

1. Load H&E on the left and one IHC image in the middle, or Immune on the left and DC in the middle. For Vectra, select corresponding channels such as DAPI. Load registered files to inspect an existing fit. **Original** shows the images exactly as loaded.
2. Inspect the overlay with the blend slider or cyan and magenta mode. Scroll to zoom and drag to pan. You can export the current overlay immediately.
3. For refinement, alternate clicks on matching reference and moving features. Spread at least three non-collinear pairs across the tissue. Compare **Original** with **Aligned** and inspect additional features omitted from fitting. Three points can give zero fitting residual even with a poor anatomical match.
4. Export the transform JSON. The matrix maps moving to reference coordinates in zero-based pixel centers. Its landmark RMS uses the fitting points in reference pixels. Overlay and aligned PNG exports are 8-bit display copies. Keep calibrated originals.

## Python viewer

Use [review.py](../viewer/review.py) for single-plane images. It converts RGB images to grayscale. For multichannel or multipage TIFFs, export a shared plane such as DAPI from both images at the original resolution or use the HTML viewer.

Run from the repository root with an interactive Matplotlib backend and a graphical display. Run `python demo.py demo-output` first if you have not generated the example images.

```bash
python -m pip install -r viewer/requirements.txt
python viewer/review.py demo-output/reference.png demo-output/query.png demo-output/my_fit.json
```

1. Supply the fixed reference first, the moving image second and a new JSON output path last. The parent folder must exist.
2. Click a feature in the reference, then the same feature in the query. For the demo, use the bright squares at the centers of the four clusters. Turn off the Matplotlib zoom and pan tools before placing points.
3. The preview updates after three non-collinear pairs. The reference is green and the moving image is magenta. Check additional tissue features away from the landmarks.
4. **Undo** removes the last click. **Reset** clears all landmarks. **Export** saves the transform and paired points without overwriting an existing file. Close the window when finished.

To inspect the Python fit in the browser, open the same images in the same order and use **Load JSON** with `my_fit.json`. The Python interface starts a new fit each time. Either viewer’s new JSON export works with the scoring command below. Substitute your exported file for `example_affine.json`.

## Apply the saved matrix to cells

```bash
python analysis/score_pair.py demo-output/reference.geojson demo-output/query.geojson demo-output/example_affine.json --pixel-um 0.5 --mapped-tsv demo-output/corrected.tsv
```

Replace the files and spacing for your pair. The two sets must share one positive isotropic pixel size. Use the same resolution, origin, orientation and direction as the loaded images. If refining an automatic result, supply the corresponding registered polygons. In that case the before score is the automatic result and the after score includes the new correction. Preserve the original automatic outputs.

Each input may also be a TSV with `center:geometric:x` and `center:geometric:y` in **pixels**. Confirm the units of any external table. The optional output preserves original table columns and adds `lumina:reference:x` and `lumina:reference:y` for the mapped moving points. For polygon inputs it writes centroid coordinates. No polygons or images are overwritten. This command accepts a LUMINA pixel-space JSON. wsireg transformation files use different conventions.

## HTML viewer image limits

Use individual cores up to 512 MiB per file, 42 million pixels per plane and 16,384 pixels per side. Support includes common PNG and JPEG files and selected TIFF and BigTIFF layouts, including unsigned 8/16-bit grayscale or RGB and single-sample 32-bit floating-point planes. The selector reads matching full-size pages among the first 128 main directories. Check channel names and order. For unsupported files, export the corresponding single plane on its original pixel grid. Browser capabilities and available memory vary.

The page has no upload service. JSON exports include filenames and landmarks. Use approved storage for downloads and avoid synchronized folders for sensitive data.
