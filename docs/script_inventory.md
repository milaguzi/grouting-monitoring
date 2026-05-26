# Script Inventory

## Keep as Main Workflow

| Repository Path | Original File | Reason |
| --- | --- | --- |
| `comsol/scripts/zy1_1.m` | `D:\new_modle\zy1_1.m` | COMSOL Wenner forward simulation |
| `comsol/scripts/export_small_comsol_mesh.m` | `D:\new_modle\export_small_comsol_mesh.m` | Mesh export from COMSOL |
| `eidors/pipeline/build_eidors_fmdl_from_comsol_mesh_small.m` | same name | COMSOL mesh to EIDORS fmdl |
| `eidors/pipeline/build_small_wenner_stimulation.m` | same name | Wenner stimulation protocol |
| `eidors/pipeline/calc_small_jacobian.m` | same name | Jacobian computation |
| `eidors/pipeline/run_eidors_rbf_tilt_ridge_inversion.m` | same name | Selected sparse tilted-ridge RBF inversion |

## Keep for Final Figures

| Repository Path | Reason |
| --- | --- |
| `eidors/visualization/plot_rbf_tilt_ridge_truth_vs_eidors_sections.m` | 2D validation against COMSOL truth |
| `eidors/visualization/plot_rbf_tilt_ridge_3d_anomaly.m` | Final 3D anomaly at one time step |
| `eidors/visualization/plot_rbf_tilt_ridge_3d_timelapse.m` | Final 3D time-lapse PNG/GIF |

## Archive as Early Experiments

These files are preserved but are not the recommended main narrative:

- `archive/early_experiments/build_small_multiscale_coarse_map.m`
- `archive/early_experiments/run_small_fast_timelapse_inversion_multiscale.m`
- `archive/early_experiments/run_small_fast_timelapse_inversion_incremental.m`
- `archive/early_experiments/plot_small_resistivity_xyz_sections.m`
- `archive/early_experiments/plot_small_resistivity_xyz_sections_incremental.m`
- `archive/early_experiments/plot_small_drho_xyz_sections_incremental.m`
- `archive/early_experiments/plot_small_grout_path_3d_incremental.m`
- `archive/early_experiments/plot_connected_low_resistivity_path_cumulative.m`
- `archive/early_experiments/plot_low_resistivity_path_slice.m`
- `archive/early_experiments/plot_eidors_standard_diff_drho_sections_masked_by_redcontour.m`
- `archive/early_experiments/plot_eidors_standard_diff_drho_3d_masked.m`

They record useful exploration: multiscale inversion, incremental inversion, connected low-resistivity
path extraction, and masked contour plotting.
