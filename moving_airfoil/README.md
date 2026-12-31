# Moving plate: plunge ramps and the viscous indicial function

> **Since December this folder covers six Reynolds numbers (100–1000) and a second kernel for pitch.** For the current
> state read [`../STATUS.md`](../STATUS.md) and `analysis/cross_re/FINDINGS.tex`. Each Re has its own folder
> (`re100/`, `re200/`, `re300/`, `re400/`, `re1000/`; Re 500 is the original set described below), run names follow
> [`NAMING.md`](NAMING.md), and the flow-field analysis and hypothesis register are in `analysis/coherent/`.
> The rest of this page describes the original Re 500 plunge study and is kept as written.

This folder holds the zero-thickness plate at Re 500, mesh E800 (168 000 cells), set into motion. Five plunge
ramps raise the effective incidence from 0 to 0.5° over $T_p$ = 0.05, 0.1, 0.2, 0.5 and 1 convective time. Their
lift histories are deconvolved into **one indicial function**, $A(t) = m\,\delta(t) + A_c(t)$: the viscous
counterpart of Wagner's function.

**Start with [`analysis/DECONVOLUTION_REPORT.md`](analysis/DECONVOLUTION_REPORT.md).** It covers the method step
by step (Section 6), the results, and what the data cannot determine. The run log and design notes are in
[`../static_airfoil/zero_thickness_plate/PITCHUP_DESIGN.md`](../static_airfoil/zero_thickness_plate/PITCHUP_DESIGN.md),
§10–12.

## Main results

- The response is linear and time-invariant at 0.5°, to 0.1–0.2 %. This rests on two independent tests: amplitude
  scaling and convolution consistency between ramps.
- Fitted to four runs, the kernel predicts the fifth ($T_p$ = 0.5, never seen) with a relative rms error of
  1.1e-4.
- Circulatory lift is 15–41 % below Wagner's at every resolved time. It settles to 4.94 per radian (79 % of 2π)
  and, normalised by its own final value, settles faster than Wagner's function.
- Below t ≈ 0.05 only the impulse is resolved: $m + \int_0^{0.02} A_c = 1.689 \pm 0.003$. The added mass is
  consistent with the inviscid π/2.
- Still open: at t = 40 the lift is still rising, 3.9e-4 above the steady value.

## Contents

| path | what |
|---|---|
| `make_plunge.sh`, `run_plunge.sh`, `decompose_coded.sh` | build and run a plate-frame plunge case (coded freestream and frame acceleration) |
| `make_harmonic.sh` | the sinusoidal-plunge case (k = 0.5) that tests the blind prediction; not yet run |
| `matrix/run_local_series.sh`, `build_remote/run_cfdtest_series.sh` | run series on the local box and on cfd-test |
| `sync_hub.sh` | pulls remote runs and copies them to Drive (redacted; see its header) |
| `dynamicMeshDict.plunge` | the moving-mesh variant used for validation (PITCHUP_DESIGN §10–11) |
| `sample_cases/plunge_da0.5_Tp0.5/` | dictionaries of one run. Field values are stripped: the run starts from the converged steady 0° state. The mesh regenerates from `static_airfoil/zero_thickness_plate/` |
| `frame_Tp0.1_clean/README` | how the $T_p$ = 0.1 force history was assembled (the gap was recovered from the solver log) |
| `analysis/plunge_data.py` | loads and merges the force records; wind-axis lift |
| `analysis/superposition_check.py` | convolution-consistency test |
| `analysis/deconvolve.py` | the fit → `deconv/A.dat`, `deconv/report.txt` |
| `analysis/plot_deconv.py`, `report_figs.py`, `method_figs.py` | figures in the report |
| `analysis/export_lift.py` | writes `deconv/lift_records.dat`, the fit's input data |
| `analysis/predict_harmonic.py`, `plot_harmonic.py` | frequency response and the blind k = 0.5 prediction |
| `analysis/predict_pitch.py`, `plot_pitch.py` | blind mid-chord pitch-ramp predictions (¾-chord rule) |

## Results included as data

The repo normally holds code and notes only. These small outputs are included because they *are* the results:

| file | content |
|---|---|
| `analysis/deconv/A.dat` | $A_c$ at the 261 nodes, per radian; $m$ and λ in the header |
| `analysis/deconv/lift_records.dat` | the fit's input data: wind-axis C_L of all five runs at the 7101 row times |
| `analysis/deconv/report.txt`, `report_figs/method_numbers.txt`, `report_figs/m_fixed.dat` | fit log, worked numbers, fixed-m refits |
| `analysis/harmonic/H_viscous.dat` | viscous frequency response H(ω) |
| `analysis/harmonic/prediction_k0.5.dat.gz`, `analysis/pitch/prediction_mid_Tp*.dat.gz` | **blind predictions**, written 2026-10-31 before any simulation of those cases; gzipped |

After `gunzip`, the sha256 of each prediction matches the value recorded when it was written (PITCHUP_DESIGN
§12.8–12.9):

```
86995943dd22d8fdba9048757e9b442683aca97b6cab848604e646cdd8631a1c  prediction_k0.5.dat
6f22ddd7e2205dea3aeac4b3e8cfa5f623b76fe69fd9db9fb790ebff89c3452d  prediction_mid_Tp0.5.dat
7be62ec03d6196f9404846c100b5fec2509ea6d6ee4ad811e10cd42e8a44b0ee  prediction_mid_Tp1.0.dat
```

## Reproducing without the raw force histories

`deconvolve.py` reads the raw OpenFOAM force files through `plunge_data.py`. Those files stay in the workspace.
To refit from this repo alone, replace the `Y[T]` loop in `deconvolve.py` with the columns of
`deconv/lift_records.dat`: `Y` is exactly those values. The PDF of the report is not committed (`*.pdf` is
ignored). Rebuild it with:

```
cd analysis && pandoc DECONVOLUTION_REPORT.md -o DECONVOLUTION_REPORT.pdf --pdf-engine=xelatex
```
