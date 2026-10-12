function stats = run_archived_joint_analysis(projectRoot)
%RUN_ARCHIVED_JOINT_ANALYSIS Reproduce NEW joint results from BOTH original paper tables.
% The two archival tables are the source-of-truth for manuscript Fig. 4.
% No raw waveform is required for this mode.
% MATLAB R2020b+ recommended. Does not need Statistics Toolbox.
if nargin < 1 || isempty(projectRoot)
    projectRoot = fileparts(fileparts(mfilename('fullpath')));
end
inDir = fullfile(projectRoot, 'reference_outputs');
outDir = fullfile(projectRoot, 'results', 'archive_reproduction');
if ~isfolder(outDir), mkdir(outDir); end
A = readtable(fullfile(inDir, 'adaptive_channel_results.csv'));
F = readtable(fullfile(inDir, 'spectral_channel_features.csv'));
assert(height(A) == 256 && height(F)==256, 'Expected 256 channel records.');
assert(isequal(A.sensor(:), F.Sensor(:)), 'Sensor indices differ.');
D = table(A.sensor, F.ArrivalTime_us, F.SpectralCentroid_MHz, ...
    F.Bandwidth_MHz, A.adaptive_low_mhz, A.adaptive_high_mhz, ...
    A.raw_snr_db, A.fixed_snr_db, A.adaptive_snr_db, ...
    A.gain_vs_fixed_db, 'VariableNames', ...
    {'sensor','arrival_us','centroid_mhz','bandwidth_mhz', ...
    'low_cut_mhz','high_cut_mhz','raw_proxy_db', 'fixed_proxy_db', ...
    'adaptive_proxy_db','paired_gain_db'});
writetable(D,fullfile(outDir,'joint_analysis.csv'));
% Spearman calculated as Pearson correlation of tied ranks.
rho_bw_upper = spearman_no_toolbox(D.bandwidth_mhz, D.high_cut_mhz);
rho_bw_gain = spearman_no_toolbox(D.bandwidth_mhz,D.paired_gain_db);
[~,ord] = sort(D.bandwidth_mhz,'ascend');
qIdx = zeros(256,1);
for k=1:4, qIdx(ord((k-1)*64+(1:64)))=k; end
qTable = table((1:4)','VariableNames',{'Quartile'});
qTable.MedianRawBandwidthMHz = zeros(4,1);
qTable.MedianAdaptiveUpperMHz = zeros(4,1);
qTable.MedianPairedGainDB = zeros(4,1);
for k=1:4
  ii=(qIdx==k);
  qTable.MedianRawBandwidthMHz(k)=median(D.bandwidth_mhz(ii));
  qTable.MedianAdaptiveUpperMHz(k)=median(D.high_cut_mhz(ii));
  qTable.MedianPairedGainDB(k)=median(D.paired_gain_db(ii));
end
writetable(qTable,fullfile(outDir,'bandwidth_quartiles.csv'));
stats = table(median(D.raw_proxy_db),median(D.fixed_proxy_db), ...
    median(D.adaptive_proxy_db),median(D.paired_gain_db), ...
    sum(D.paired_gain_db>0),rho_bw_upper,rho_bw_gain, ...
    'VariableNames',{'RawProxyMedianDB','FixedProxyMedianDB', ...
    'AdaptiveProxyMedianDB','PairedGainMedianDB','ImprovedChannels', ...
    'SpearmanBandwidthVsUpper','SpearmanBandwidthVsGain'});
writetable(stats, fullfile(outDir,'summary_metrics.csv'));
figure('Color','w','Position',[80 60 1100 730]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;plot(D.sensor,D.centroid_mhz,'LineWidth',1);hold on;plot(D.sensor,D.bandwidth_mhz,'LineWidth',1);
xlabel('Sensor');ylabel('MHz');legend('Centroid','RMS bandwidth','Location','best');title('(a) Raw spectra');grid on;
nexttile;plot(D.sensor,D.high_cut_mhz,'LineWidth',1);hold on;plot(D.sensor,D.low_cut_mhz,'LineWidth',1);
xlabel('Sensor');ylabel('MHz');legend('Upper cutoff','Lower cutoff','Location','best');title('(b) Adaptive cutoffs');grid on;
nexttile;scatter(D.bandwidth_mhz,D.high_cut_mhz,15,'filled');xlabel('Raw RMS bandwidth (MHz)');ylabel('Adaptive high cutoff (MHz)');
title(sprintf('(c) Spearman rho = %.3f',rho_bw_upper));grid on;
nexttile;bar(qTable.Quartile,qTable.MedianAdaptiveUpperMHz);xlabel('Raw-bandwidth quartile');ylabel('Median upper cutoff (MHz)');
title('(d) Quartile analysis');grid on;
exportgraphics(gcf,fullfile(outDir,'Fig_joint_spectral_vs_adaptive.png'),'Resolution',180);
close(gcf);
fprintf('Archived-input joint analysis: rho=%.3f; paired median gain=%.3f dB; improved=%d/256.\n', ...
    rho_bw_upper,stats.PairedGainMedianDB,stats.ImprovedChannels);
end

function rho = spearman_no_toolbox(x,y)
 x=double(x(:));y=double(y(:));
 rx=rank_ties(x); ry=rank_ties(y);
 r=corrcoef(rx,ry);rho=r(1,2);
end
function ranks = rank_ties(x)
 [sorted,ord]=sort(x(:));N=numel(x);ranks=zeros(N,1);k=1;
 while k<=N
   last=k;
   while last<N && sorted(last+1)==sorted(k),last=last+1;end
   ranks(ord(k:last))=(k+last)/2;
   k=last+1;
 end
end
