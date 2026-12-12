# Third-party notices

NMRSCOUT is licensed under the Apache License, Version 2.0 (see `LICENSE`).
It includes or depends on the third-party components listed below. Each
component remains under its own license.

## Code included in this repository

### SGNN chemical shift predictor (`backend/ml_dependencies/`)

- **Source:** [AstraZeneca/hsqc_structure_elucidation](https://github.com/AstraZeneca/hsqc_structure_elucidation),
  folder `nmr_sgnn/`
- **License:** Apache License 2.0
- **Original work:** [hjm9702/nmr_sgnn](https://github.com/hjm9702/nmr_sgnn), code for
  J. Han, H. Kang, S. Kang, Y. Kwon, D. Lee and Y.-S. Choi,
  *Scalable graph neural network for NMR chemical shift prediction*,
  Phys. Chem. Chem. Phys. 24, 26870-26878 (2022), doi:[10.1039/D2CP04542G](https://doi.org/10.1039/D2CP04542G)
- **Also derived from:** [DGL-LifeSci](https://github.com/awslabs/dgl-lifesci)
  (`dgllife/model/gnn/pagtn.py`), Apache License 2.0

Files taken unchanged from the source: `main.py`, `train.py`, `util.py`,
`run.sh`, `gnn_models/mpnn_baseline.py`.

Files modified for NMRSCOUT (each one carries a notice at its top, as
required by section 4(b) of the Apache License 2.0):

- `model.py`
- `dataset.py`
- `gnn_models/mpnn_proposed.py`
- `data/nmrshiftdb2_get_data.py`

## Data and binaries distributed outside Git

The following files are not stored in this repository but are shipped in
the Docker images and release assets. Their terms of use are separate from
the Apache License of NMRSCOUT.

| Component | Use | Status |
|---|---|---|
| Trained SGNN models (`*.pt`) | 1H and 13C prediction | Provided by the AstraZeneca repository (Apache 2.0) |
| NMRShiftDB2 data (`*.sd`, `*.npz`) | Model training and data | Terms of use to be checked: https://nmrshiftdb.nmr.uni-koeln.de/ |
| `predictorh.jar` | 1H prediction | License to be checked before redistribution |

## Main runtime dependencies

These are installed separately and are not part of this repository. Refer to
each project for its exact license.

- Python: PyTorch, DGL, DGL-LifeSci, RDKit, NumPy, pandas, nmrglue
- R: data.table, jsonlite
- JavaScript: Express, React and their dependencies (see `package-lock.json`)

## Citation

If you use NMRSCOUT, please also cite the work it builds on, in particular
Han et al. (2022) for the SGNN chemical shift predictor and the AstraZeneca
`hsqc_structure_elucidation` project.
