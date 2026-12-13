%% Acoustic characterization of Zeonor by scanning acoustic microscopy
% Representative measurement using the nominal 30 MHz transducer.
% Equation numbers refer to the revised manuscript.
% Requires MATLAB and Signal Processing Toolbox.
clear; clc; close all;

%% 1. Load the two raw A-scans
folder = fileparts(mfilename('fullpath'));
targetFile = fullfile(folder,'zeonor_30MHz.h5');
referenceFile = fullfile(folder,'glass_30MHz.h5');
S_tgt = double(h5read(targetFile,'/data'));
S_ref = double(h5read(referenceFile,'/data'));
S_tgt = S_tgt(:);
S_ref = S_ref(:);
fs = double(h5readatt(targetFile,'/','sampling_frequency_Hz'));
Nfft = 2048;
f_nom = 30;                         % nominal frequency (MHz)


% Acoustic properties of water and glass (SI units).
c_w = 1480;
rho_w = 998;
c_g = 5825;
rho_g = 2200;
alpha_w = 2.23e-14;                 % s^2/m
Z_w = rho_w*c_w;
Z_g = rho_g*c_g;
R_wg = (Z_g-Z_w)/(Z_g+Z_w);

%% 2. Remove DC offset and apply time gates
% Retain absolute sample positions to preserve target/reference phase.
t_tgt = (0:numel(S_tgt)-1)'/fs*1e6;
t_ref = (0:numel(S_ref)-1)'/fs*1e6;
S_tgt = detrend(S_tgt,0);
S_ref = detrend(S_ref,0);
idx_tgt = find(t_tgt >= targetGate_us(1) & t_tgt <= targetGate_us(2));
idx_ref = find(t_ref >= referenceGate_us(1) & t_ref <= referenceGate_us(2));
w_tgt = zeros(size(S_tgt));
w_ref = zeros(size(S_ref));
w_tgt(idx_tgt) = tukeywin(numel(idx_tgt),0.25);
w_ref(idx_ref) = tukeywin(numel(idx_ref),0.25);
S_tgt_gate = S_tgt.*w_tgt;
S_ref_gate = S_ref.*w_ref;

%% 3. FFT and normalized spectrum (Eqs. 2-4)
f = (0:Nfft/2)'*fs/Nfft;
T = fft(S_tgt_gate,Nfft);
R = fft(S_ref_gate,Nfft);
T = T(1:Nfft/2+1);
R = R(1:Nfft/2+1);
% Original numerical regularization: reference magnitude floor of -60 dB.
R_safe = R;
referenceFloor = max(abs(R))*10^(-60/20);
weak = abs(R_safe) < referenceFloor;
R_safe(weak) = referenceFloor.*exp(1i*angle(R_safe(weak)+eps));
H = T./R_safe;
band = f >= analysisBandMHz(1)*1e6 & f <= analysisBandMHz(2)*1e6;
f_band = f(band);
f_MHz = f_band/1e6;
H_band = H(band);
A_norm = abs(H_band);
df_MHz = median(diff(f_MHz));

% Original Savitzky-Golay smoothing settings.
ns = max(round(0.40/df_MHz),5);
if mod(ns,2)==0, ns = ns+1; end
A = smoothdata(A_norm,'sgolay',ns);

%% 4. Exponential approximation of the rear-interface contribution
% Estimate the initial fringe period from the measured amplitude spectrum.
prom = 0.03*(max(A)-min(A));
[~,max_initial] = findpeaks(A,f_MHz,'MinPeakDistance',1.5,'MinPeakProminence',prom);
[~,min_initial] = findpeaks(-A,f_MHz,'MinPeakDistance',1.5,'MinPeakProminence',prom);
spacing = [diff(max_initial(:));diff(min_initial(:))];
spacing = spacing(isfinite(spacing) & spacing>0);
if isempty(spacing), error('No interference period could be estimated.'); end
Delta_f_initial = median(spacing);   % MHz

% Moving average over one fringe followed by an exponential fit.
np = max(round(Delta_f_initial/df_MHz),5);
if mod(np,2)==0, np = np+1; end
A_seed = movmean(A,np,'Endpoints','shrink');
edge = 0.35*Delta_f_initial;
fitMask = f_MHz >= min(f_MHz)+edge & f_MHz <= max(f_MHz)-edge ...
          & A_seed>0 & isfinite(A_seed);
if nnz(fitMask)<20, error('Insufficient points for exponential fitting.'); end
p = polyfit(f_MHz(fitMask),log(A_seed(fitMask)),1);
A_d = exp(polyval(p,f_MHz));

%% 5. Corrected interference spectrum and periodicity (Eq. 7)
S_int = smoothdata(A-A_d,'sgolay',3);
positive = zeros(Nfft/2+1,1);
positive(band) = S_int.*tukeywin(numel(S_int),0.25);
fullSpectrum = [positive;flipud(positive(2:end-1))];
y = abs(real(ifft(fullSpectrum)));
t_ifft = (0:Nfft-1)'/fs;

% Find the dominant IFFT peak near the initial fringe period.
t_initial = 1/(Delta_f_initial*1e6);
searchIdx = find(t_ifft >= 0.55*t_initial & t_ifft <= 1.80*t_initial);
searchY = y(searchIdx);
[peakAmp,peakLoc] = findpeaks(searchY,'MinPeakProminence',0.04*max(searchY+eps));
if isempty(peakLoc)
    [~,j] = max(searchY);
else
    [~,j] = max(peakAmp);
    j = peakLoc(j);
end
peakIndex = searchIdx(j);

% Parabolic interpolation of the IFFT peak (no hidden helper function).
fractionalShift = 0;
if peakIndex>1 && peakIndex<numel(y)
    y1 = y(peakIndex-1); y2 = y(peakIndex); y3 = y(peakIndex+1);
    denom = y1-2*y2+y3;
    if abs(denom)>=eps, fractionalShift = 0.5*(y1-y3)/denom; end
end
t_p = (peakIndex-1+fractionalShift)/fs;
Delta_f = 1/t_p;                     % Hz, Eq. (7)
Delta_f_MHz = Delta_f/1e6;

%% 6. Corrected extrema and phase
prom_int = 0.03*(max(S_int)-min(S_int));
minDistance = 0.70*Delta_f_MHz;
[~,Fmax_MHz] = findpeaks(S_int,f_MHz,'MinPeakDistance',minDistance,'MinPeakProminence',prom_int);
[negativeMin,Fmin_MHz] = findpeaks(-S_int,f_MHz,'MinPeakDistance',minDistance,'MinPeakProminence',prom_int);
Fmax_MHz = Fmax_MHz(:);
Fmin_MHz = Fmin_MHz(:);
Imin = -negativeMin(:);

% Exclude extrema near the analysis-band boundaries, as in the original code.
f_lower = min(f_MHz)+0.35*Delta_f_MHz;
f_upper = max(f_MHz)-0.35*Delta_f_MHz;
keep = Fmax_MHz>=f_lower & Fmax_MHz<=f_upper;
Fmax_MHz = Fmax_MHz(keep);
keep = Fmin_MHz>=f_lower & Fmin_MHz<=f_upper;
Fmin_MHz = Fmin_MHz(keep);
Imin = Imin(keep);
if isempty(Fmin_MHz), error('No corrected minimum found.'); end

% Select the deepest corrected minimum.
[~,j] = min(Imin);
Fm_MHz = Fmin_MHz(j);
Fm = Fm_MHz*1e6;
phi = -unwrap(angle(H_band));       % original phase sign convention
phaseFit = polyfit(f_MHz,phi,1);
if phaseFit(1)<0, phi = -phi; end
phi = smoothdata(phi,'sgolay',ns); % no arbitrary phase offset subtraction
phi_m = interp1(f_MHz,phi,Fm_MHz,'linear');

%% 7. Thickness and longitudinal velocity (Eqs. 5, 6 and 8)
N = round(Fm/(Delta_f/2));           % Eq. (8)
d = (phi_m+N*pi)*c_w/(4*pi*Fm);      % Eq. (5), m
v_l = 1/(1/c_w-phi_m/(4*pi*Fm*d));   % Eq. (6), m/s

%% 8. Acoustic impedance (Eqs. 14, 15 and 17)
A_m = abs(interp1(f_MHz,S_int,Fm_MHz,'linear'));
k = A_m*exp(-2*alpha_w*d*Fm^2);       % Eq. (17)
R_ws = k*R_wg;
Z_s = Z_w*(1+R_ws)/(1-R_ws);         % Eq. (14), Rayl
m = 4*Z_w*Z_s*(Z_g-Z_s)*(Z_g+Z_w) / ...
    ((Z_w+Z_s)^2*(Z_g+Z_s)*(Z_g-Z_w)); % Eq. (15)

%% 9. Pair corrected maxima with their subsequent minima
% Pair frequencies come from S_int, amplitudes from the smoothed A_norm.
FM_pair = [];
Fm_pair = [];
for i = 1:numel(Fmax_MHz)
    j = find(Fmin_MHz>Fmax_MHz(i),1,'first');
    if isempty(j), continue; end
    if i<numel(Fmax_MHz) && Fmin_MHz(j)>=Fmax_MHz(i+1), continue; end
    FM_pair(end+1,1) = Fmax_MHz(i);
    Fm_pair(end+1,1) = Fmin_MHz(j);
end
SM = interp1(f_MHz,A,FM_pair,'linear');
Sm = interp1(f_MHz,A,Fm_pair,'linear');

%% 10. Frequency-normalized attenuation (Eq. 18)
% Solve the manuscript's rear-dominant equation for each pair.
% This reproduces the original positive-root averaging procedure;
alpha_s = nan(numel(FM_pair),1);     % Np/(m Hz)
upper = 50/8.686e4;                  % original numerical root-search bound
for i = 1:numel(FM_pair)
    FM_i = FM_pair(i)*1e6;
    Fm_i = Fm_pair(i)*1e6;
    equation = @(a) m*(exp(-2*d*(a*FM_i-alpha_w*FM_i^2)) + ...
                       exp(-2*d*(a*Fm_i-alpha_w*Fm_i^2))) - (SM(i)+Sm(i));
    if equation(0)*equation(upper)>0, continue; end
    a = fzero(equation,[0 upper]);
    if a>0, alpha_s(i) = a; end
end
alpha_pair = 8.686e4*alpha_s;         % dB/(MHz cm)
valid = isfinite(alpha_pair);
if ~any(valid), error('No positive attenuation solution.'); end
alpha = mean(alpha_pair(valid));     % average of positive pair solutions
alpha_nom = alpha*f_nom;             % dB/cm at nominal frequency

%% 11. Report the representative measurement and extrema pairs
fprintf('\nZeonor: nominal %.0f MHz\n',f_nom);
fprintf('F_m = %.6f MHz, phi_m = %.6f rad, N = %d\n',Fm_MHz,phi_m,N);
fprintf('Delta f = %.6f MHz\n',Delta_f_MHz);
fprintf('Thickness = %.6f um\nLongitudinal velocity = %.6f m/s\n',d*1e6,v_l);
fprintf('A_m = %.8f, k = %.8f, m = %.8f\n',A_m,k,m);
fprintf('Acoustic impedance = %.6f MRayl\n',Z_s/1e6);
fprintf('Frequency-normalized attenuation = %.6f dB/(MHz cm)\n',alpha);
fprintf('Attenuation at %.0f MHz = %.6f dB/cm\n',f_nom,alpha_nom);
fprintf('Positive solutions: %d of %d pairs\n\n',nnz(valid),numel(valid));
Results = table(FM_pair,Fm_pair,SM,Sm,alpha_s,alpha_pair, ...
    'VariableNames',{'Fmax_MHz','Fmin_MHz','Smax','Smin','Alpha_s_Np_m_Hz','Alpha_dB_MHz_cm'});
disp(Results);

%% 12. Main analysis figures
figure('Color','w','Name','Time-domain signals');
subplot(2,1,1); plot(t_tgt,S_tgt_gate); grid on;
xlim(targetGate_us); xlabel('Time (us)'); ylabel('RF amplitude'); title('Zeonor target');
subplot(2,1,2); plot(t_ref,S_ref_gate); grid on;
xlim(referenceGate_us); xlabel('Time (us)'); ylabel('RF amplitude'); title('Glass reference');

figure('Color','w','Name','Frequency-domain analysis');
subplot(2,2,1); plot(f/1e6,abs(T),f/1e6,abs(R)); grid on;
xlim(analysisBandMHz); xlabel('Frequency (MHz)'); ylabel('FFT magnitude');
legend('Target','Reference','Location','best');
subplot(2,2,2); plot(f_MHz,A,'k',f_MHz,A_d,'--'); grid on;
xlabel('Frequency (MHz)'); ylabel('Normalized amplitude');
legend('Normalized spectrum','Exponential approximation','Location','best');
subplot(2,2,3); plot(f_MHz,S_int,'k'); hold on; plot(Fm_MHz,interp1(f_MHz,S_int,Fm_MHz,'linear'),'ro'); grid on;
xlabel('Frequency (MHz)'); ylabel('Interference amplitude');
subplot(2,2,4); plot(real(H_band),imag(H_band)); grid on; axis equal;
xlabel('Real(H)'); ylabel('Imag(H)'); title('Normalized complex spectrum');
