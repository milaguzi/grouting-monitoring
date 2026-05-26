# Grouting Monitoring

This project organizes a reproducible grouting monitoring workflow built from:

- a COMSOL Richards-equation and electric-current forward model;
- MATLAB/EIDORS time-lapse inversion with a sparse tilted-ridge RBF
  parameterization for grouting-path recovery;
- Python utilities for field grouting monitoring records and warning analysis.

The current COMSOL/EIDORS source material comes from `D:\new_modle`, especially
the initial model `zy_1_1.mph`.

## Main Workflow

Use the tilted-ridge RBF EIDORS inversion chain as the primary research line:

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
6. `eidors/pipeline/run_eidors_rbf_tilt_ridge_inversion.m`
   Runs the selected sparse tilted-ridge RBF inversion.
7. `eidors/visualization/plot_rbf_tilt_ridge_truth_vs_eidors_sections.m`
   Compares the RBF inversion with COMSOL truth on validation sections.
8. `eidors/visualization/plot_rbf_tilt_ridge_3d_timelapse.m`
   Generates the final 3D anomaly time-lapse figures and GIF.

See `docs/pipeline.md` for detailed inputs, outputs, and file dependencies.

## Method Branches

- `eidors/pipeline/`: core COMSOL-to-EIDORS workflow.
- `eidors/visualization/`: final visualization scripts to keep for papers and reports.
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

## Final Grouting Visualization

After generating `D:\new_modle\eidors_diff_result_rbf_tilt_ridge_hp2e-3_l1p1e-2.mat`,
run this in MATLAB GUI:

```matlab
cd('D:\new_modle')
plot_rbf_tilt_ridge_truth_vs_eidors_sections
plot_rbf_tilt_ridge_3d_timelapse
```

Expected outputs:

```text
D:\new_modle\figures\rbf_tilt_ridge_3d_timelapse_panels.png
D:\new_modle\figures\rbf_tilt_ridge_3d_timelapse.gif
D:\new_modle\figures\rbf_tilt_ridge_3d_t02.png
...
D:\new_modle\figures\rbf_tilt_ridge_3d_t11.png
```

The selected inversion uses only measured voltage changes and the EIDORS Jacobian.
COMSOL truth is used only for validation plots, not as an inversion prior.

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
