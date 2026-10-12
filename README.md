# ISAV2026 — Spectral characterization and adaptive band-pass filtering

**MATLAB companion code for one merged conference manuscript.**

The work joins (i) FFT/STFT characterization of *individual* photoacoustic array traces and (ii) a constrained, sensor-dependent adaptive band-pass search. The combined paper examines **how descriptors measured before filtering are associated with the bands selected by the algorithm**, rather than claiming that the FFT/STFT features were inputs to the feedback optimizer.

## Reproduce the numbers and the new joint figure (no raw waveform needed)

From the repository root, in MATLAB:

```matlab
run_all
% or
addpath('matlab');
s = run_archived_joint_analysis(pwd);
```

This uses two CSV files included under `reference_outputs/`, exported **without modification from the two source paper packages**. It writes `results/archive_reproduction/joint_analysis.csv`, `summary_metrics.csv`, `bandwidth_quartiles.csv`, and `Fig_joint_spectral_vs_adaptive.png`.

```matlab
addpath('tests');
test_archived_joint
```

Expected archived joint findings: Spearman rank association between original effective spectral bandwidth and selected upper cutoff **rho about 0.665**; median paired fixed-vs-adaptive window-SNR proxy improvement **3.061 dB**, positive in **248/256** channels. These are *descriptive* across spatially correlated sensors, with no independent held-out validation.

## Full recomputation on waveforms (separate mode)

The original source manuscripts were calculated from a **noise-perturbed** matrix named `raw_sensor_data_Linear_Top.csv`, 256 channels x 1207 samples. That original file is **not in these uploaded packages**. To reproduce the original window-based SNR numbers, place the *same original data realization* in `data/raw_sensor_data_Linear_Top.csv`, and then run:

```matlab
addpath('matlab');
run_full_pipeline(fullfile('data','raw_sensor_data_Linear_Top.csv'), pwd, 50e6);
```

The other later file, `sensor_data_Linear_Top.csv`, despite having the same dimensions, is **numerically different**, particularly in the first 121 temporal samples. Its median pre-arrival standard deviation is very low (~2e-6), while the archived noisy-data tables imply a different noise realization. Feeding that file to the same window-SNR optimizer produces dramatically inflated estimated SNR values and **does not reproduce the manuscript**. Do **not** rename or silently substitute it. The full MATLAB script warns about very small reference-window power.

`run_full_pipeline.m` requires the **Signal Processing Toolbox** (`hilbert`, `butter`, `zp2sos`, `filtfilt`, `spectrogram`). Small differences from Python/SciPy are possible due to zero-phase-filter initialization/padding; the archived-table mode is the precise reference for the manuscript's joint analysis. The 50 MHz sampling frequency follows the **assumed default k-Wave CFL=0.3**, 0.1 mm grid, and c=1500 m/s; confirm against the original MATLAB simulation before interpreting frequencies as physical MHz.

## How the baseline and optimizer are defined

- Per-channel DC removal; Hann-windowed FFT; raw descriptors evaluated over **0.1–7.5 MHz**.
- Mean energy in an early **121-sample reference window**, versus a **121-sample signal-dominated window** around an envelope peak.
- Pooled fixed passband: **2.5th to 97.5th percentiles** of the positive median signal-minus-reference spectral power; observed archived range **0.146–2.515 MHz**.
- Fourth-order Butterworth **zero-phase** band-pass.
- Per-channel local search with initial normalized frequency increment **0.004 cycles/sample**, halving to **0.0005**, up to **30 iterations**; preserve correlation at least **0.90**, retained signal-window energy at least **0.60**, minimum bandwidth **0.015 cycles/sample**.
- A candidate must improve the **same window-estimated SNR proxy** by more than **0.05 dB**. The result is **not** a calibrated SNR against ground-truth noise-free data.

## Structure

```
run_all.m
matlab/run_archived_joint_analysis.m
matlab/run_full_pipeline.m
reference_outputs/                         # numerical results exported from BOTH earlier paper packages
tests/test_archived_joint.m
data/README.md                              # original noisy waveform not bundled
docs/analysis_provenance.md
```

## Before publishing on GitHub

1. Confirm the full author list and obtain permission to publish the original simulation data and any third-party phantom.
2. Decide on a software license (see `LICENSE_DECISION.txt`).
3. Run the MATLAB test in your version of MATLAB and archive the console output.
4. Publish the **final accepted paper citation** after acceptance; the manuscript is not yet a published journal article.

A reproducibility package can verify *post-hoc* relationships between two pre-existing outputs even if the source noise realization is unavailable; it **cannot** independently verify the original adaptive filter's measured performance without that original matrix.
