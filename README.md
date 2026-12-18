# LUMINA

**Spatial registration of multimodal images from human tissue microarrays**

LUMINA (Linking and Unifying Multimodal Images of tissue through spatial Navigation and Alignment) pairs images of the same tissue microarray (TMA) core, runs automated registration through [wsireg](https://doi.org/10.5281/zenodo.6561996), and measures how the spatial agreement of detected cells changes. A reviewer can inspect the aligned images, refine individual pairs with landmarks, and evaluate the correction on the same cells.

| Workflow | Fixed reference | Moving images | Unit of evaluation |
|---|---|---|---|
| Brightfield | H&E | CD8, β-catenin, p38, phospho-p38 | One stain and core |
| Multiplex fluorescence | Vectra Immune | Vectra DC | One panel pair per core |

Use separate manifests for the two collections. Each moving image maps directly to its own reference.

[Repository guide](#repository-guide) · [Synthetic demo](#try-the-toolset-on-synthetic-data) · [Run your own cores](#register-and-evaluate-your-own-cores)

## Choose a starting point

1. **Prepare inputs.** [Export cores from QuPath or match existing files](docs/INPUTS.md). Review duplicate and missing panels, pixel calibration, and slide rotations.
2. **Register images.** [Pilot one core and scale to a batch](docs/REGISTRATION.md). Export OME-TIFF images, transformation parameters and, when supplied, transformed cell polygons.
3. **Evaluate alignment.** [Calculate before and after distances](docs/METHODS.md) from existing exports or new runs. Inspect residual distance, change, detection counts and missing inputs together. Binary mask overlap is also available.
4. **Review selected pairs.** Inspect overlays and fit a correction with the [HTML viewer](viewer/LUMINA-Viewer.html) or the [Python viewer](viewer/review.py). [Re-score the correction](docs/REVIEW.md) and export mapped coordinates.

## Repository guide

All paths start at the repository root. The [examples](examples/) folder contains templates. To generate working sample inputs, run the [synthetic demo](#try-the-toolset-on-synthetic-data).

### Workflow files

| Folder | File | What it does |
|---|---|---|
| [preparation/](preparation/) | [export_cores.groovy](preparation/export_cores.groovy) | Exports brightfield TMA cores from QuPath as TIFFs and shifts existing cell polygons into each crop’s pixel coordinates. |
| [registration/](registration/) | [prepare.py](registration/prepare.py) | Matches images and cell files by array, core and panel. Writes a registration manifest and an inventory of included, excluded and ignored inputs. |
| | [register.py](registration/register.py) | Checks the manifest and runs wsireg for one core or a batch. Saves registered images, transforms and optional cell polygons. |
| [analysis/](analysis/) | [ihc_qc.py](analysis/ihc_qc.py) | Scores each IHC stain against H&E and writes one CSV row per stain and core. |
| | [vectra_qc.py](analysis/vectra_qc.py) | Scores DC against Immune and writes one CSV row per core. |
| | [metrics.py](analysis/metrics.py) | Provides shared functions for polygon centroids, pixel calibration, bidirectional nearest-neighbor distances and review flags. |
| | [mask_qc.py](analysis/mask_qc.py) | Calculates Dice overlap before and after registration from three binary masks on the same grid. |
| | [score_pair.py](analysis/score_pair.py) | Evaluates a saved viewer correction using GeoJSON polygons or TSV coordinates. Optionally exports mapped centroids alongside the originals. |
| [viewer/](viewer/) | [LUMINA-Viewer.html](viewer/LUMINA-Viewer.html) | Opens locally in a browser for overlay inspection, landmark fitting and export of a transform or display images. |
| | [review.py](viewer/review.py) | Opens a Matplotlib window for single-plane landmark review and exports an affine transform as JSON. |
| | [viewer/requirements.txt](viewer/requirements.txt) | Installs the Python viewer dependencies, including Matplotlib. The HTML viewer runs without Python. |

[registration/__init__.py](registration/__init__.py), [analysis/__init__.py](analysis/__init__.py) and [viewer/__init__.py](viewer/__init__.py) mark Python packages. You can import their modules in your own scripts.

### Templates, guides and project files

| Location | Files and purpose |
|---|---|
| [examples/](examples/) | [ihc.csv](examples/ihc.csv) and [vectra.csv](examples/vectra.csv) show the expected panel labels and paths for each workflow. [rotations.csv](examples/rotations.csv) sets slide and panel angles. [array.sh](examples/array.sh) runs one core per Slurm array task. |
| [docs/](docs/) | [INPUTS.md](docs/INPUTS.md) explains image naming and export. [REGISTRATION.md](docs/REGISTRATION.md) covers registration settings and batch execution. [METHODS.md](docs/METHODS.md) defines metrics and QC fields. [REVIEW.md](docs/REVIEW.md) covers landmark correction and re-scoring. [PROVENANCE.md](docs/PROVENANCE.md) records component origins and validation limits. |
| [tests/](tests/) | [test_release.py](tests/test_release.py) checks input pairing, registration calls, scoring and coordinate transformations on synthetic examples. [test_viewer.py](tests/test_viewer.py) checks the Python viewer and its JSON exports. |
| [.github/workflows/](.github/workflows/) | [checks.yml](.github/workflows/checks.yml) runs the tests and example commands on GitHub Actions. |
| Repository root | [README.md](README.md) is this guide. [demo.py](demo.py) creates the synthetic inputs and known correction. [requirements.txt](requirements.txt) lists dependencies for the demo and evaluation. Automated registration also requires wsireg. |
| Repository root | [LICENSE](LICENSE) contains the MIT license. [.gitignore](.gitignore) lists local data and output patterns excluded from Git by default. |

**Where your files go.** The examples use `data/` for your own inputs and `results/` for registration and QC outputs. The commands below create `demo-output/` and `demo-jobs/` for synthetic data and manifests. These working folders are separate from the distributed files.

## Try the toolset on synthetic data

Run commands from the repository root in a Python 3.12 environment. The example needs no patient data or registration engine.

```bash
python -m pip install -r requirements.txt
python demo.py demo-output
python registration/prepare.py ihc demo-output demo-jobs --pixel-um 0.5 --allow-partial
python registration/register.py ihc demo-jobs/cores.manifest.csv results/pilot --allow-partial --check
python analysis/score_pair.py demo-output/reference.geojson demo-output/query.geojson demo-output/example_affine.json --pixel-um 0.5 --mapped-tsv demo-output/mapped.tsv
```

The demo creates a deliberately displaced pair. The check validates the input files. Applying the known synthetic correction reduces the centroid RMS distance from about 5.01 µm to zero. This example tests coordinate handling. For a visual check, load `reference.png` and `query.png` from `demo-output`, then choose **Load JSON** and select `example_affine.json`.

To try the Python viewer after generating the demo, run these commands from the repository root on a computer with a graphical display.

```bash
python -m pip install -r viewer/requirements.txt
python viewer/review.py demo-output/reference.png demo-output/query.png demo-output/my_fit.json
```

See the [review guide](docs/REVIEW.md) for landmark selection and scoring with either viewer.

## Register and evaluate your own cores

Use a compatible wsireg environment for registration and the requirements above for evaluation. Copy the [IHC](examples/ihc.csv) or [Vectra](examples/vectra.csv) template to your data folder and replace its example values, or use the manifest builder. These commands show a complete IHC batch.

```bash
python registration/register.py ihc data/ihc.csv results/ihc --check
python registration/register.py ihc data/ihc.csv results/ihc
python analysis/ihc_qc.py results/ihc results/ihc_qc.csv --complete-only
```

Already have registered images and cell exports? Start at the QC step. For Vectra, run `python analysis/vectra_qc.py results/vectra results/vectra_qc.csv --source-dir data/vectra_cells`.

**Interpret the output.** Read `status` first. For paired rows, `delta_um` is the registered RMS distance minus the original RMS distance. The defaults flag increases above 2 µm and separately label pairs with fewer than 500 detected cells on either side. Both settings are configurable. A flag calls for inspection. A small distance alone cannot establish anatomical correspondence.

## Development and credit

Run `python -m unittest discover -s tests -v` for synthetic checks. The registration tests use a mock wsireg graph. See [component origins and validation](docs/PROVENANCE.md) and the [license](LICENSE). Keep identifiable files, run configurations, and local output paths out of source control.

Please cite H. Patterson and T. Manz, *NHPatterson/wsireg: wsireg v0.3.5*, Zenodo, 2022, [doi:10.5281/zenodo.6561996](https://doi.org/10.5281/zenodo.6561996) for the registration engine. LUMINA is a research toolset.
