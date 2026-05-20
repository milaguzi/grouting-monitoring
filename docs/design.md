# Design Notes

## Goal

The project links field grouting monitoring and numerical inversion:

1. COMSOL provides coupled hydro-electric forward simulation.
2. EIDORS reconstructs time-lapse conductivity/resistivity anomalies from voltage changes.
3. Optional fracture-guided inversion injects geological prior information.
4. Python monitoring utilities process field records and can later compare measured curves
   with simulated or inverted results.

## Core Scientific Question

The current code is best framed as:

> Can time-lapse surface DC measurements identify the spatial evolution of a low-resistivity
> grouting anomaly, and can fracture-prior parameterization improve the reconstruction?

This framing keeps the existing COMSOL model, Wenner measurements, EIDORS inversion, and
fracture-guided scripts in one coherent line.

## Recommended Branches

- **Baseline inversion:** standard EIDORS difference inversion.
- **Enhanced inversion:** fracture-guided coarse parameterization.
- **Operational monitoring:** pressure/flow/cumulative-volume warning analysis in Python.

The early multiscale and incremental scripts are useful history, but should not be the
main narrative until their advantages are clearly demonstrated.
