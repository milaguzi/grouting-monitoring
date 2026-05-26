# COMSOL + EIDORS Pipeline

This document records the keep-worthy execution order for the current `D:\new_modle`
workflow.

## External Source Files

- `D:\new_modle\zy_1_1.mph`: initial COMSOL model.
- `D:\new_modle\zy1_1.m`: COMSOL Wenner forward simulation script.
- `D:\new_modle\*.mat`: generated MATLAB/EIDORS data products.

The repository copies the MATLAB scripts, but large binary data should remain external.

## Primary Pipeline

### 1. COMSOL forward simulation

Script:

```text
comsol/scripts/zy1_1_fixed53_superposition.m
```

Purpose:

- loads `zy_1_1.mph`;
- keeps electrode 53 as the fixed return electrode;
- runs one solve per variable current electrode `p`, using `p -> 53`;
- records all electrode voltages in parallel for each fixed-remote solve;
- reconstructs the original Wenner `A -> B` measurement by superposition:
  `dU = (V_A53(M)-V_A53(N)) - (V_B53(M)-V_B53(N))`;
- exports reconstructed voltage differences, fixed-remote voltage fields, and
  measurement metadata.

Expected output:

```text
forward_fine_Wenner_fixed53_superposition_data.mat
```

The older `comsol/scripts/zy1_1.m` and `zy1_1_parallel_voltage.m` scripts are
kept for reproducing earlier workflows.

### 2. Export COMSOL mesh

Script:

```text
comsol/scripts/export_small_comsol_mesh.m
```

Expected output:

```text
fine_mesh_complex.mat
```

### 3. Convert mesh to EIDORS model

Script:

```text
eidors/pipeline/build_eidors_fmdl_from_comsol_mesh_small.m
```

Expected output:

```text
fine_mesh_complex_eidors_fixed.mat
```

Status: regenerated in `D:\new_modle` on 2026-05-20. Use this file before rebuilding
the stimulation and Jacobian steps from scratch.

### 4. Build Wenner stimulation

Script:

```text
eidors/pipeline/build_small_wenner_stimulation.m
```

Inputs:

```text
fine_mesh_complex_eidors_fixed.mat
forward_fine_Wenner_fixed53_superposition_data.mat
```

Expected output:

```text
small_fmdl_with_stim.mat
```

Status: regenerated in `D:\new_modle` on 2026-05-20.

### 5. Compute Jacobian

Script:

```text
eidors/pipeline/calc_small_jacobian.m
```

Expected output:

```text
small_jacobian.mat
```

Status: regenerated in `D:\new_modle` on 2026-05-20.

### 6. Run sparse tilted-ridge RBF EIDORS inversion

Script:

```text
eidors/pipeline/run_eidors_rbf_tilt_ridge_inversion.m
```

Expected output:

```text
eidors_diff_result_rbf_tilt_ridge_hp2e-3_l1p1e-2.mat
```

This is the retained inversion algorithm. It parameterizes the conductivity
change as nonnegative amplitudes of tilted ridge-like RBF bases, which helps
recover a continuous grouting path without using COMSOL truth as an inversion
prior.

### 7. Generate final visualizations

Recommended scripts:

```text
eidors/visualization/plot_rbf_tilt_ridge_truth_vs_eidors_sections.m
eidors/visualization/plot_rbf_tilt_ridge_3d_anomaly.m
eidors/visualization/plot_rbf_tilt_ridge_3d_timelapse.m
```

The 2D section script uses COMSOL truth only for validation. The 3D scripts
plot the retained EIDORS inversion result.

Purpose:

- plot x/y/z sections;
- produce clean 3D low-resistivity anomaly figures;
- reduce boundary artifacts and interpolation artifacts.
- generate a focused grouting-process GIF and PNG frames with the background model hidden.

Status: rerun needed after the 2026-05-20 standard inversion result. Existing clean
visualization products in `D:\new_modle` are older than the regenerated inversion result.

For the focused grouting-process visualization, run this in MATLAB GUI:

```matlab
cd('D:\new_modle')
plot_grouting_process_focus
```

Expected outputs:

```text
figures/grouting_process_focus_t1.png
figures/grouting_process_focus_t2.png
figures/grouting_process_focus_t3.png
figures/grouting_process_focus.gif
grouting_process_focus_result.mat
```

## Enhanced Method: Fracture-Guided Inversion

Keep this as a comparison or improved method branch.

Scripts:

```text
eidors/fracture_guided/build_small_fracture_guided_coarse_map.m
eidors/fracture_guided/run_small_fracture_guided_cumulative_inversion.m
eidors/fracture_guided/plot_fracture_guided_low_res_path_slice.m
eidors/fracture_guided/plot_fracture_guided_sn_path.m
```

Expected outputs:

```text
small_fracture_guided_coarse_map.mat
small_fracture_guided_cumulative_result.mat
```

## Archived Experiments

Files under `archive/early_experiments/` are kept for reference:

- multiscale coarse-map inversion;
- adjacent incremental inversion;
- early low-resistivity path extraction;
- masked contour and 3D plotting variants.

They should not be the main workflow unless later experiments show they outperform the
standard or fracture-guided pipelines.
