
%% DSM Behavioral Performance Analysis
% 2nd-Order CIFF DSM + CIC Decimation
% SNDR and ENOB measurement

clearvars -except out;
close all;
clc;

%% 1. Specifications

fs = 10000;          % DSM sampling frequency (Hz)
OSR = 512;
fs_out = fs/OSR;     % 19.53125 Hz

fin = 3;             % Input frequency (Hz)
Ain = 0.707;         % Input amplitude (-3 dBFS)

R = 512;             % CIC decimation factor
M = 1;               % CIC differential delay
N = 3;               % CIC number of sections

%% 2. Extract Simulink Outputs

quantOut = double(out.simout.Data(:));
cicOut = double(out.dsmout.Data(:));
t = double(out.dsmout.Time(:));

%% 3. Remove Initial Transient

Nskip = 20;

assert(length(cicOut) > Nskip + 10, ...
    'Not enough CIC output samples.');

cicOut = cicOut(Nskip+1:end);
t = t(Nskip+1:end);

%% 4. Normalize CIC Gain

CIC_gain = (R*M)^N;

y = cicOut/CIC_gain;

% Remove DC offset
y = y - mean(y);

%% 5. Calculate SNDR (Sinusoidal Fitting)

% Fit fundamental sinusoid and DC offset
A = [sin(2*pi*fin*t), ...
     cos(2*pi*fin*t), ...
     ones(size(t))];

coeff = A\y;

% Reconstructed fundamental
signal = A(:,1:2)*coeff(1:2);

% Residual: noise + harmonic distortion
residual = y - A*coeff;

% Signal and residual power
Ps = mean(signal.^2);
Pnd = mean(residual.^2);

SNDR = 10*log10(Ps/Pnd);

% Effective number of bits
ENOB = (SNDR - 1.76)/6.02;

%% 6. Display Results

fprintf('\n========== DSM PERFORMANCE ==========\n');
fprintf('Sampling frequency : %.2f Hz\n', fs);
fprintf('OSR                : %d\n', OSR);
fprintf('Output sample rate : %.5f Hz\n', fs_out);
fprintf('Signal bandwidth   : %.5f Hz\n', fs/(2*OSR));
fprintf('Input frequency    : %.2f Hz\n', fin);
fprintf('Input amplitude    : %.3f\n', Ain);
fprintf('-------------------------------------\n');
fprintf('Signal RMS         : %.6e\n', sqrt(Ps));
fprintf('Residual RMS       : %.6e\n', sqrt(Pnd));
fprintf('SNDR               : %.2f dB\n', SNDR);
fprintf('ENOB               : %.2f bits\n', ENOB);
fprintf('=====================================\n');

%% 7. Time-Domain Plot

figure;

plot(t, y);
xlabel('Time (s)');
ylabel('Normalized CIC Output');
title('DSM + CIC Output');
grid on;

%% 8. Power Spectral Density

Nfft = length(y);

figure;

pwelch(y, hann(Nfft), 0, Nfft, fs_out, 'onesided');

xlim([0 fs_out/2]);
ylim([-160 20]);

xlabel('Frequency (Hz)');
ylabel('PSD (dB/Hz)');
title('CIC Output Power Spectral Density');
grid on;

%% 9. Residual Error Plot

figure;

plot(t, residual);
xlabel('Time (s)');
ylabel('Residual Error');
title('Noise + Distortion Residual');
grid on;
