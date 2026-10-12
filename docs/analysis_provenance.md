# Analysis provenance

- Source #1: `ISAV2026_Submission_Package.zip`, containing `channel_results_with_MHz.csv` and `run_adaptive_bpf_linear_top.py`.
- Source #2: `ISAV2026_English_Spectral_STFT_Final_Package.zip`, containing `sensorwise_features_linear_top.csv` and `analyze_linear_top_fft_stft.py`.
- Archived per-sensor tables have matching sensor indices 1–256 and equal envelope peak positions after index-unit conversion. Recomputed joint associations use an exact join by sensor index, not an inferred ordering.
- The two cited source packages analyze a noisy matrix denoted `raw_sensor_data_Linear_Top.csv`; the later uploaded `sensor_data_Linear_Top.csv` does not numerically match those historical outputs, as confirmed by FFT feature differences and pre-arrival signal power. Therefore the present conference paper retains the *auditable original archival values*, rather than replacing them with values from another noise realization.
- Spearman associations describe variation along one 256-element aperture; they are not population inference or p-values from 256 independent experiments.
- All filtering gains are measured in an optimization window where the objective is the same proxy used for candidate selection; they are **not** out-of-sample recovery SNR, image PSNR, or SSIM.

## Reproducible numeric checks (archived tables)

- Median raw window-SNR proxy: 18.103049 dB
- Median fixed BPF proxy: 23.832402 dB
- Median adaptive BPF proxy: 27.437342 dB
- Median of per-sensor (adaptive minus fixed) paired gains: 3.061063 dB
- Positive paired gains: 248/256
- Spearman rho, raw spectral bandwidth vs selected upper cutoff: approximately 0.665
- Original spectral centroid median: approximately 0.960 MHz
- Original RMS spectral bandwidth median: approximately 0.736 MHz

The difference of marginal medians, 27.437342 - 23.832402 = 3.604940 dB, is NOT the paired gain median. The manuscript correctly reports both quantities separately.
