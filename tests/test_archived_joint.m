function test_archived_joint
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'matlab'));
s=run_archived_joint_analysis(root);
assert(abs(s.RawProxyMedianDB-18.103049)<.01);
assert(abs(s.FixedProxyMedianDB-23.832402)<.01);
assert(abs(s.AdaptiveProxyMedianDB-27.437342)<.01);
assert(abs(s.PairedGainMedianDB-3.061063)<.01);
assert(s.ImprovedChannels==248);
assert(abs(s.SpearmanBandwidthVsUpper-.665)<.003);
fprintf('Archived joint analysis tests passed.\n');
end
