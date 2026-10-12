function result = run_full_pipeline(csvPath, projectRoot, fsHz)
%RUN_FULL_PIPELINE Repeat FFT/STFT + feedback-guided BPF on a given noisy CSV.
% Requires MATLAB Signal Processing Toolbox (butter, filtfilt, hilbert, spectrogram).
% Runs channel-wise on a 256 x 1207 matrix. Frequency axis assumes fsHz.
% Important: only the ORIGINAL raw_sensor_data_Linear_Top.csv reproduces the
% numerical outcomes printed in the conference manuscript. The later
% sensor_data_Linear_Top.csv has different near-zero pre-arrival statistics.
%
% Examples:
% run_full_pipeline(fullfile('data','raw_sensor_data_Linear_Top.csv'));
% run_full_pipeline('my_test_signal.csv', [], 50e6);
if nargin<1 || isempty(csvPath), csvPath=fullfile('data','raw_sensor_data_Linear_Top.csv');end
if nargin<2 || isempty(projectRoot), projectRoot=fileparts(fileparts(mfilename('fullpath')));end
if nargin<3 || isempty(fsHz), fsHz=50e6;end
outDir=fullfile(projectRoot,'results','full_pipeline');
if ~isfolder(outDir),mkdir(outDir);end
if ~isfile(csvPath)
    error('Missing %s. See data/README.md; cannot reproduce archival outcomes with a different file.',csvPath);
end
X=readmatrix(csvPath);
if size(X,1)~=256 && size(X,2)==256,X=X.';end
assert(size(X,1)==256 && size(X,2)==1207,'Expected 256 x 1207 samples.');
assert(all(isfinite(X(:))),'Input contains non-finite values.');
X=X-mean(X,2);
N=size(X,2); nch=size(X,1);
initialStd=std(X(:,1:121),0,2);
fprintf('Median first-121-sample standard deviation: %.6g\n', median(initialStd));
if median(initialStd)<1e-4
    warning(['Very low pre-arrival power: SNR proxy can become huge and may not ' ...
             'correspond to the noisy reference dataset. Do not insert these values into the paper.']);
end
% Raw FFT features: do not conflate FFT descriptors and objective function.
Fs=fsHz; faxis=(0:floor(N/2))*Fs/N;
mask=(faxis>=0.1e6)&(faxis<=7.5e6);
fMHz=faxis(mask)/1e6; hannFull=hann(N,'periodic').';
% Python source used numpy.hanning(N), which is a symmetric Hann window.
hannFull=0.5-0.5*cos(2*pi*(0:N-1)/(N-1));
spectrum=abs(fft(X.*hannFull,[],2)).^2;
spectrum=spectrum(:,1:floor(N/2)+1); P=spectrum(:,mask);
centroid=(P*fMHz(:))./sum(P,2);
bw=sqrt(sum(P.*(fMHz-centroid).^2,2)./sum(P,2));
[~,ipeak]=max(P,[],2);dominant=fMHz(ipeak);dominant=dominant(:);
rmsVal=sqrt(mean(X.^2,2));
noiseEnd=max(32,round(0.1*N)); searchEnd=min(N,floor(0.8*N));
noiseRange=1:noiseEnd;
peakIdx=zeros(nch,1);sigStart=zeros(nch,1);sigEnd=zeros(nch,1);
for ch=1:nch
    env=abs(hilbert(X(ch,:)));
    [~,ii]=max(env((noiseEnd+1):searchEnd));
    peakIdx(ch)=noiseEnd+ii;
    sigStart(ch)=max(noiseEnd+1,peakIdx(ch)-60);
    sigEnd(ch)=min(N,peakIdx(ch)+60);
end
% From median pooled Hann periodograms, NFFT=2048, 2.5-97.5 percentiles.
nfft=2048; freqNorm=(0:nfft/2)/nfft;
sigPSD=zeros(nch,nfft/2+1);refPSD=zeros(nch,nfft/2+1);
for ch=1:nch
    sig=X(ch,sigStart(ch):sigEnd(ch)); ref=X(ch,noiseRange);
    ws=hann_symmetric(numel(sig));wr=hann_symmetric(numel(ref));
    as=fft((sig-mean(sig)).*ws,nfft); ar=fft((ref-mean(ref)).*wr,nfft);
    sigPSD(ch,:)=abs(as(1:nfft/2+1)).^2/(sum(ws.^2)+1e-15);
    refPSD(ch,:)=abs(ar(1:nfft/2+1)).^2/(sum(wr.^2)+1e-15);
end
medS=median(sigPSD,1);medN=median(refPSD,1);
excess=max(medS-medN,0);assert(sum(excess)>0,'Zero pooled excess spectrum');
cdf=cumsum(excess)/sum(excess);
lo=freqNorm(find(cdf>=0.025,1,'first'));
hi=freqNorm(find(cdf>=0.975,1,'first'));
fprintf('Common band: %.3f-%.3f MHz\n',lo*fsHz/1e6,hi*fsHz/1e6);
filteredFixed=zeros(size(X));filteredAdaptive=zeros(size(X));
rows=zeros(nch,12);
for ch=1:nch
    y=X(ch,:); si=sigStart(ch):sigEnd(ch);
    rawProxy=proxy_snr(y,noiseRange,si);
    yf=bandpass_zero_phase(y,lo,hi); fixedProxy=proxy_snr(yf,noiseRange,si);
    [ya,al,ah,cor,eta,nIt,adaptiveProxy]=search_band(y,noiseRange,si,lo,hi);
    filteredFixed(ch,:)=yf;filteredAdaptive(ch,:)=ya;
    rows(ch,:)=[ch peakIdx(ch) rawProxy fixedProxy adaptiveProxy ...
        adaptiveProxy-fixedProxy lo*fsHz/1e6 hi*fsHz/1e6 ...
        al*fsHz/1e6 ah*fsHz/1e6 cor eta];
    if mod(ch,32)==0, fprintf('Processed %d / %d channels\n',ch,nch);end
end
A=array2table(rows,'VariableNames', {'sensor','peak_sample_1based', ...
 'raw_snr_db','fixed_snr_db','adaptive_snr_db','gain_vs_fixed_db', ...
 'fixed_low_mhz','fixed_high_mhz','adaptive_low_mhz','adaptive_high_mhz', ...
 'adaptive_corr','adaptive_energy_retention'});
F=table((1:nch)', peakIdx/Fs*1e6, rmsVal,dominant,centroid,bw, ...
 'VariableNames',{'sensor','arrival_us','rms','dominant_mhz','centroid_mhz','bandwidth_mhz'});
result=innerjoin(A,F,'Keys','sensor');
writetable(A,fullfile(outDir,'adaptive_channels.csv'));
writetable(F,fullfile(outDir,'spectral_features.csv'));
writetable(result,fullfile(outDir,'joint_channels.csv'));
pooled=table(freqNorm(:)*Fs/1e6,medS(:),medN(:),'VariableNames',{'frequency_mhz','signal_psd','reference_psd'});
writetable(pooled,fullfile(outDir,'pooled_spectra.csv'));
save(fullfile(outDir,'traces.mat'),'X','filteredFixed','filteredAdaptive','Fs','-v7.3');
figure('Color','w');imagesc((0:N-1)/Fs*1e6,1:256,X);axis xy;colorbar;
xlabel('Time (microseconds)');ylabel('Sensor index');title('Top-array pressure traces');
exportgraphics(gcf,fullfile(outDir,'Fig1_sensor_time.png'),'Resolution',180);close(gcf);
figure('Color','w');plot(freqNorm*Fs/1e6,10*log10(medS+eps),'LineWidth',1.2);hold on;
plot(freqNorm*Fs/1e6,10*log10(medN+eps),'LineWidth',1.2);
xline(lo*Fs/1e6,'--');xline(hi*Fs/1e6,'--');xlim([0,7.5]);
legend('Signal-window median','Reference-window median','Fixed low','Fixed high');
xlabel('Frequency (MHz)');ylabel('Power (dB, uncalibrated)');title('Pooled window spectra');
exportgraphics(gcf,fullfile(outDir,'Fig3_pooled_spectra.png'),'Resolution',180);close(gcf);
figure('Color','w','Position',[50 50 780 650]);
for j=1:3
    ch=[32,128,224];k=ch(j);
    [s,f,t]=spectrogram(X(k,:),hann_symmetric(160),136,160,Fs);
    sAbs=abs(s);sAbs=sAbs/(max(sAbs(:))+eps);
    dB=20*log10(sAbs+1e-12);
    subplot(3,1,j);imagesc(t*1e6,f/1e6,dB);axis xy;ylim([0,3.5]);
    caxis([-40,0]);colorbar;ylabel('MHz');title(sprintf('Sensor %d',k));
end
xlabel('Time (microseconds)');exportgraphics(gcf,fullfile(outDir,'Fig2_STFT.png'),'Resolution',180);close(gcf);
% Generate merged plot from the freshly recomputed table.
plot_joint(result,outDir);
summary=table(median(A.raw_snr_db),median(A.fixed_snr_db), ...
  median(A.adaptive_snr_db),median(A.gain_vs_fixed_db), ...
  sum(A.gain_vs_fixed_db>0), ...
  'VariableNames', {'raw_proxy_median_db','fixed_proxy_median_db', ...
  'adaptive_proxy_median_db','paired_gain_median_db','positive_gain_channels'});
writetable(summary,fullfile(outDir,'summary.csv'));
fprintf('Paired median improvement: %.3f dB; %d channels positive.\n', ...
summary.paired_gain_median_db,summary.positive_gain_channels);
end
function w=hann_symmetric(n)
w=0.5-0.5*cos(2*pi*(0:n-1)/(n-1));
end
function y=bandpass_zero_phase(x,low,high)
% Analogous to Python scipy.signal.butter(4,[low high],fs=1,output='sos')
% plus sosfiltfilt; padding/initial-state conventions vary slightly in MATLAB.
[z,p,k]=butter(4,[2*low 2*high],'bandpass');
[sos,g]=zp2sos(z,p,k);
y=filtfilt(sos,g,x(:));y=y(:).';
end
function snr=proxy_snr(y,ni,si)
pNoise=mean(y(ni).^2)+1e-15; pTot=mean(y(si).^2)+1e-15;
snr=10*log10(max(pTot-pNoise,1e-15)/pNoise);
end
function [corrV,retV]=preservation(y,filtered,si)
a=y(si)-mean(y(si)); b=filtered(si)-mean(filtered(si));
corrV=(a*b')/(norm(a)*norm(b)+1e-15);
retV=sum(filtered(si).^2)/(sum(y(si).^2)+1e-15);
end
function [bestY,bestL,bestH,bestC,bestR,it,bestScore]=search_band(y,ni,si,low,high)
lowMin=max(.0005,low*.2);lowMax=min(.02,high*.45);
highMin=max(.025,high*.55);highMax=min(.15,high*2.5);
bestY=bandpass_zero_phase(y,low,high);
[bestC,bestR]=preservation(y,bestY,si);
bestScore=proxy_snr(bestY,ni,si); bestL=low;bestH=high;
step=.004;it=0;
while step>=.0005 && it<30
 it=it+1; improved=false;localScore=bestScore;localY=[];
 pairs=[bestL-step bestH;bestL+step bestH;bestL bestH-step;bestL bestH+step];
 for j=1:4
   L=pairs(j,1);H=pairs(j,2);
   if L<lowMin || L>lowMax || H<highMin || H>highMax || H-L<.015 || L<=0 || L>=H || H>=.5,continue;end
   yy=bandpass_zero_phase(y,L,H);
   [cc,rr]=preservation(y,yy,si);
   if cc<.9 || rr<.6,continue;end
   sc=proxy_snr(yy,ni,si);
   if sc>localScore,localY=yy;localScore=sc;newL=L;newH=H;newC=cc;newR=rr;end
 end
 if localScore>bestScore+.05
   bestY=localY;bestL=newL;bestH=newH;bestC=newC;bestR=newR;bestScore=localScore;improved=true;
 end
 if ~improved,step=step/2;end
end
end
function plot_joint(D,outDir)
figure('Color','w','Position',[30 30 900 640]);tiledlayout(2,2);
nexttile;plot(D.sensor,D.centroid_mhz);hold on;plot(D.sensor,D.bandwidth_mhz);legend('Centroid','Bandwidth');ylabel('MHz');title('Raw spectral features');
nexttile;plot(D.sensor,D.adaptive_high_mhz);hold on;plot(D.sensor,D.adaptive_low_mhz);legend('Upper','Lower');ylabel('MHz');title('Adaptive cutoffs');
nexttile;scatter(D.bandwidth_mhz,D.adaptive_high_mhz,12,'filled');xlabel('Bandwidth (MHz)');ylabel('Upper cutoff (MHz)');title('Spectral-bandwidth association');
nexttile;histogram(D.gain_vs_fixed_db,25);xlabel('Paired window-SNR proxy gain (dB)');ylabel('Sensor count');title('Feedback scores');
exportgraphics(gcf,fullfile(outDir,'Fig4_joint_features_and_cutoffs.png'),'Resolution',180);close(gcf);
end
