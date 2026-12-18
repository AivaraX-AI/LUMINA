# Automated registration

[register.py](../registration/register.py) constructs a wsireg graph per core. The same entry point handles local runs and scheduler tasks. Every graph uses one fixed image. Each moving image follows a direct path to it.

## Environment and pilot

The manifest utilities use the Python standard library. Actual registration requires a separate environment with a compatible wsireg installation. The registration engine and its native dependencies are outside the scoring requirements. In an environment where your wsireg workflow runs, verify the import and inspect the plan before launching a job.

```bash
python -c "from wsireg import WsiReg2D; print(WsiReg2D)"
python registration/register.py vectra examples/vectra.csv results/test --plan
python registration/register.py ihc examples/ihc.csv results/test --plan
```

`--plan` validates the schema and panel pairing only. It prints the zero-based task, core, moving panels, fixed panel and method. `--check` also checks that the selected input files exist. Neither runs registration or verifies biological identity.

After [preparing inputs](INPUTS.md), run one real core and inspect the exports before scaling up. The examples assume the manifest builder's output paths.

```bash
python registration/register.py ihc data/ihc-jobs/cores.manifest.csv results/pilot-ihc --task-index 0
python registration/register.py vectra data/vectra-jobs/cores.manifest.csv results/pilot-vectra --task-index 0
```

Use `--core "Array_A2"` instead of the index to select a named core. Omit both selectors to run all cores sequentially. The script refuses to replace a core directory. Keep each pilot, alternative fit and new batch in a separate output root.

## Presets

| Setting | Brightfield | Vectra |
|---|---|---|
| Path | Each listed IHC stain → he | DC → Immune |
| Estimation | Brightfield, invert intensities on both sides | Fluorescence, invert DC. Immune uses channels 0 and 6 with contrast enhancement. DC uses the backend channel defaults. |
| Shared preprocessing | 8-bit conversion, fivefold downsampling, per-image rotation | Same |
| Shapes | Attach and export H&E and moving cell polygons | Transform DC cells. Use original Immune polygons for evaluation. |
| Images | Export the reference and each moving image | Export the registered moving image. Keep the original Immune file available. |

The Vectra configuration contains the original eight-channel labels and colors in `NAMES` and `COLORS`. Check the actual order, including DAPI at index 0 and CK at index 6. For a different assay, adapt those constants and the preprocessing indices before registration.

Rigid registration is the default. `--method rigid_affine` requests sequential rigid and affine stages from wsireg. This optional alternative requires a backend that supports both parameter names. Check the geometry for excess scale and shear. It is distinct from a user-fitted landmark correction.

By default IHC requires all four moving stains. Use `--allow-partial` to process H&E and one or more listed stains. Separate passes can use different manifests and output roots. With `--images-only`, no shape files are attached. Evaluate these runs visually or with independently generated masks.

## Cluster execution

Use the printed plan to set the number of array tasks. For example, for two cores, activate the registration environment and submit from the repository root.

```bash
sbatch --array=0-1 examples/array.sh vectra data/vectra-jobs/cores.manifest.csv results/vectra
```

The [Slurm example](../examples/array.sh) passes one task index per job. Indices follow the first appearance of each core in the CSV. Keep the input immutable during a batch. Set cluster-specific resources when submitting. A failed run may leave an incomplete folder. Inspect it and retry in a new destination.

## Inspect output

Each core directory contains the backend exports and a local `lumina_run.json` with input metadata and registration choices after a successful run. Shape-enabled runs also save `lumina_sources.json`. Preserve the wsireg setup YAML, transformed GeoJSONs, transform files and OME-TIFF names together. Configurations and manifests can include absolute paths.

Check image orientation, tissue clipping, channel identity, physical pixel sizes and agreement of the transformed cells with the displayed tissue. A saved transform alone does not establish successful registration.

[Calculate QC metrics](METHODS.md)
