%% ISAV2026 merged paper - default: reproduce joint results from archived tables.
% This works without the original waveform CSV and without Signal Processing Toolbox.
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'matlab'));
summary=run_archived_joint_analysis(root);disp(summary);
% To rerun the full denoising pipeline on the SAME original noise realization:
%   run_full_pipeline(fullfile(root,'data','raw_sensor_data_Linear_Top.csv'),root,50e6);
