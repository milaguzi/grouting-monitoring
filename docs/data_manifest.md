# Data Manifest

Large simulation and inversion files are kept outside the repository.

## External Directory

```text
D:\new_modle
```

## Core Inputs

| File | Role | Keep |
| --- | --- | --- |
| `zy_1_1.mph` | Initial COMSOL coupled hydro-electric model | Yes |
| `zy1_1.m` | COMSOL Wenner forward simulation script | Copied to repo |
| `forward_fine_Wenner_data.mat` | Voltage-difference data from COMSOL | External |
| `fine_mesh_complex.mat` | COMSOL mesh export | External |

## Required Generated Products

| File | Status in `D:\new_modle` | Role |
| --- | --- | --- |
| `fine_mesh_complex_eidors_fixed.mat` | Present, regenerated 2026-05-20 | Intermediate EIDORS fmdl after mesh conversion |
| `small_fmdl_with_stim.mat` | Present, regenerated 2026-05-20 | EIDORS fmdl with Wenner stimulation |
| `small_jacobian.mat` | Present, regenerated 2026-05-20 | Jacobian matrix |
| `eidors_diff_result_rbf_tilt_ridge_hp2e-3_l1p1e-2.mat` | Present, retained 2026-05-24 | Selected sparse tilted-ridge RBF inversion |
| `rbf_tilt_ridge_3d_anomaly.mat` | Present, retained 2026-05-24 | Single-time 3D anomaly visualization data |
| `rbf_tilt_ridge_3d_timelapse.mat` | Present, retained 2026-05-24 | 3D time-lapse visualization data |

## Git Policy

Do not commit `.mph`, large `.mat`, raw generated datasets, or lock files. Document their
external paths here instead.
