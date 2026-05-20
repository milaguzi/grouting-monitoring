# Script Inventory

## Keep as Main Workflow

| Repository Path | Original File | Reason |
| --- | --- | --- |
| `comsol/scripts/zy1_1.m` | `D:\new_modle\zy1_1.m` | COMSOL Wenner forward simulation |
| `comsol/scripts/export_small_comsol_mesh.m` | `D:\new_modle\export_small_comsol_mesh.m` | Mesh export from COMSOL |
| `eidors/pipeline/build_eidors_fmdl_from_comsol_mesh_small.m` | same name | COMSOL mesh to EIDORS fmdl |
| `eidors/pipeline/build_small_wenner_stimulation.m` | same name | Wenner stimulation protocol |
| `eidors/pipeline/calc_small_jacobian.m` | same name | Jacobian computation |
| `eidors/pipeline/run_eidors_standard_diff_inversion.m` | same name | Baseline inversion |

## Keep for Final Figures

| Repository Path | Reason |
| --- | --- |
| `eidors/visualization/plot_eidors_standard_diff_drho_sections.m` | Section figures |
| `eidors/visualization/plot_eidors_standard_diff_drho_3d_clean.m` | Clean grouting anomaly volume |
| `eidors/visualization/plot_eidors_3d_from_elements_clean.m` | Element-based 3D result, less interpolation artifact |
| `eidors/visualization/plot_grouting_process_focus.m` | Focused grouting-process PNG/GIF with background hidden |

## Keep as Enhanced Method

| Repository Path | Reason |
| --- | --- |
| `eidors/fracture_guided/build_small_fracture_guided_coarse_map.m` | Fracture-prior parameterization |
| `eidors/fracture_guided/run_small_fracture_guided_cumulative_inversion.m` | Fracture-guided inversion |
| `eidors/fracture_guided/plot_fracture_guided_low_res_path_slice.m` | Fracture path slice plot |
| `eidors/fracture_guided/plot_fracture_guided_sn_path.m` | Fracture-coordinate visualization |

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
