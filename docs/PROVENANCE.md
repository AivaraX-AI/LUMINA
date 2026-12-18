# Components and validation

LUMINA connects core preparation, wsireg execution, spatial evaluation and interactive correction. These are portable adaptations of the following workflows.

| Source | Components used in LUMINA |
|---|---|
| Brian Isett, hn_tma_hdab_analysis | The QuPath core exporter, sample preparation notebook 04 and core_reg_job_v0.py informed full-resolution cropping, local cell coordinates, position normalization, per-slide rotation, multiple IHC paths and optional shape propagation. |
| Brian Isett, jluke_167_hn_vectra | Notebook 01 and core_vectra_to_vectra_reg_job_v0.py informed panel matching, eight-channel labels and colors, asymmetric preprocessing, and DC shape export. Both original batch workflows informed the scheduler example. |
| Chris Deitrick, VectraTools | The coregistration GUI and apply_coregistration modules informed paired landmark fitting, moving-to-reference mapping and preservation of original coordinates. The local HTML and Python viewers both export floating-point transforms. |

The brightfield, fluorescence and VectraTools source snapshots were respectively `94db7ac3526146a63ca3d25f14b9d0c4335bafeb`, `202b5ea472a10b037456a94b0b32d5ebf50b2621` and `d25ed7a96dd45cf54d294f9a4da471452850d02e`.

## Differences that affect interpretation

- LUMINA requires explicit calibration and checks panel identity. The preset follows the actual Vectra batch calls. Only the Immune call explicitly selected channels 0 and 6. Both presets request saved transforms.
- The distance implementation in the reviewed VectraTools snapshot takes a one-way mean squared distance. Its tests and other workflow outputs motivated checking the convention explicitly. LUMINA pools both directions and reports RMS in µm, using after minus before for the change. Do not combine scores calculated under different conventions.
- The optional mask utility reports the Dice similarity coefficient on supplied masks. The upstream example thresholded intensities and calculated a dissimilarity. These quantities differ.
- QuPath detection, scanner-specific segmentation, phenotype assignment and clinical linkage remain outside the toolset. No study images, measurement tables or institutional paths are distributed.

## Validation scope

The automated suite covers pairing, rotations, mock registration graphs, synthetic export layouts, geometry, metric direction, missing data, thresholds and coordinate mapping. The demo uses known shifts. Archived brightfield examples were also used to check the output reader. The browser decoder was exercised on example brightfield and fluorescence images. These checks do not validate a particular installation of wsireg or QuPath. Pilot the external components on a representative core before batch processing.

## Attribution

H. Patterson and T. Manz, *NHPatterson/wsireg: wsireg v0.3.5*, Zenodo, 2022. [DOI 10.5281/zenodo.6561996](https://doi.org/10.5281/zenodo.6561996). This citation identifies the software. The exact historical environment is unconfirmed.

The [MIT notice](../LICENSE) retains the VectraTools copyright attribution. External dependencies have their own licenses. ChatGPT (OpenAI) assisted with code adaptation, tests and documentation.
