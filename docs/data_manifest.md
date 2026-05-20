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
| `eidors_standard_diff_result.mat` | Present, regenerated 2026-05-20 | Baseline EIDORS inversion |
| `eidors_3d_clean_result.mat` | Present, older than regenerated inversion | Clean 3D visualization result |
| `eidors_3d_element_based_result.mat` | Present, older than regenerated inversion | Element-based clean 3D result |

## Fracture-Guided Products

| File | Status | Role |
| --- | --- | --- |
| `small_fracture_guided_coarse_map.mat` | Present | Fracture-prior coarse map |
| `small_fracture_guided_cumulative_result.mat` | Present | Fracture-guided cumulative inversion |

## Git Policy

Do not commit `.mph`, large `.mat`, raw generated datasets, or lock files. Document their
external paths here instead.
