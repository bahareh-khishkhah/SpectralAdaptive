# Data requirements

The conference manuscript's filtering statistics were obtained from the original noise-perturbed dataset named `raw_sensor_data_Linear_Top.csv` (256 x 1207). It is not bundled in the two submitted paper ZIPs.

A different user-supplied file, `sensor_data_Linear_Top.csv` (also 256 x 1207), must **not** be silently substituted: its early-window amplitudes differ substantially and the SNR proxy is sensitive to this difference.

To reproduce the paper fully, place the original `raw_sensor_data_Linear_Top.csv` here. No additional per-channel values have been fabricated to compensate for the absent file.
