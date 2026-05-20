# Grouting Monitoring

This project organizes a reproducible grouting monitoring workflow built from:

- a COMSOL Richards-equation and electric-current forward model;
- MATLAB/EIDORS time-lapse differential inversion;
- optional fracture-guided inversion using prior fracture geometry;
- Python utilities for field grouting monitoring records and warning analysis.

The current COMSOL/EIDORS source material comes from `D:\new_modle`, especially
the initial model `zy_1_1.mph`.

## Main Workflow

Use the standard EIDORS differential inversion chain as the primary research line:

1. `comsol/scripts/zy1_1.m`
   Runs COMSOL forward simulations for Wenner electrode measurements and exports
   voltage-difference data.
2. `comsol/scripts/export_small_comsol_mesh.m`
   Exports the COMSOL tetrahedral mesh.
3. `eidors/pipeline/build_eidors_fmdl_from_comsol_mesh_small.m`
   Converts the COMSOL mesh into an EIDORS forward model.
4. `eidors/pipeline/build_small_wenner_stimulation.m`
   Builds the Wenner stimulation and measurement protocol.
5. `eidors/pipeline/calc_small_jacobian.m`
   Computes the EIDORS Jacobian matrix.
6. `eidors/pipeline/run_eidors_standard_diff_inversion.m`
   Runs the standard cumulative and incremental time-lapse inversion.
7. `eidors/visualization/*.m`
   Generates section, clean 3D anomaly, and focused grouting-process figures.

See `docs/pipeline.md` for detailed inputs, outputs, and file dependencies.

## Method Branches

- `eidors/pipeline/`: core COMSOL-to-EIDORS workflow.
- `eidors/visualization/`: final visualization scripts to keep for papers and reports.
- `eidors/fracture_guided/`: fracture-prior inversion branch, kept as an enhanced method.
- `archive/early_experiments/`: earlier multiscale, incremental, and path-extraction trials.
- `src/grouting_monitoring/`: Python monitoring-data analysis package for pressure, flow,
  density, cumulative injection, and threshold warnings.

## Data Policy

Large binary files are intentionally not tracked by default:

- `.mph` COMSOL models;
- large `.mat` inversion outputs;
- raw or processed generated datasets.

Keep them in `D:\new_modle` or another external data location, then document their paths in
`docs/data_manifest.md`.

## Focused Grouting Visualization

After generating `D:\new_modle\eidors_standard_diff_result.mat`, run this in MATLAB GUI:

```matlab
cd('D:\new_modle')
plot_grouting_process_focus
```

Expected outputs:

```text
D:\new_modle\figures\grouting_process_focus_t1.png
D:\new_modle\figures\grouting_process_focus_t2.png
D:\new_modle\figures\grouting_process_focus_t3.png
D:\new_modle\figures\grouting_process_focus.gif
```

The script hides the background model and keeps only the strongest low-resistivity anomaly
associated with grouting.

## Python Quick Start

```powershell
python -m pip install -e .[dev]
grouting-monitor analyze data/sample_readings.csv --config config/thresholds.json
pytest
```

## MATLAB/EIDORS Requirements

- COMSOL Multiphysics with LiveLink for MATLAB.
- MATLAB with EIDORS installed and added to the MATLAB path.
- The external model/data directory `D:\new_modle` unless scripts are updated.
